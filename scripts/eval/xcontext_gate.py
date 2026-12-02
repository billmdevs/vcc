"""The leave-one-context-out gate every cross-context model must clear before it takes a slot.

Reads `build_xcontext_corpus.py`'s output and scores a predictor on held-out CONTEXTS with the
two quantities that hold the board's remaining headroom, in the scorer's own terms:

  mse_raw   sum_p ||s*dhat_p - d_p||^2 / sum_p ||d_p||^2, split-half disattenuated, minimised
            over one global scale s. 1.0 = predicting the control. This is the official
            `expr_mse_unbiased_capped_norm` with its jackknife correction done by half-splitting
            instead, so it is directly comparable to the board's raw mse.
  pds       1 - rank/(n-1) of the true match by cosine distance, panel target genes removed from
            the feature space, exactly as `pds_cosine` does it.

A screen may never be predicted by another screen of the same cell line OR the same lab: Orion
HCT116/HEK293T are one lab, one library and one platform, and the three Marson T-cell states are
one experiment. Leaving those paired inflates every number and is how earlier local proxies came
to mis-rank board changes.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd

from vcc26 import challenge

# the per-cell/pooled fusion weights the production heads ship with
PROD_WEIGHTS = {'replogle_k562_gwps': 1.0, 'viperturb_k562_filtered': 1.0, 'orion_hct116': 2.0,
                'orion_hek293t': 2.0, 'kolf2026': 0.5, 'tcell_rest': 1.0, 'tcell_stim8hr': 1.0,
                'tcell_stim48hr': 1.0}
ANCH_MSE = (0.98807, 0.03729)
ANCH_PDS = (0.50161, 0.95062)


def unit(v, axis=-1):
    n = np.linalg.norm(v, axis=axis, keepdims=True)
    return np.divide(v, np.maximum(n, 1e-12))


class Corpus:
    def __init__(self, root: Path):
        self.root = Path(root)
        self.meta = json.loads((self.root / 'corpus.json').read_text())
        self.targets = self.meta['targets']
        self.index = {t: i for i, t in enumerate(self.targets)}
        self.screens = self.meta['screens']
        self._tab = {}

    def rows(self, screen):
        if screen not in self._tab:
            df = pd.read_csv(self.root / f'{screen}.targets.csv')
            self._tab[screen] = {t: i for i, t in enumerate(df.target.astype(str))}
        return self._tab[screen]

    def mask(self, screen):
        return np.load(self.root / f'{screen}.mask.npy')

    def halves(self, screen, targets, genes):
        """(A, B) for the given targets, as float64, restricted to `genes`."""
        r = self.rows(screen)
        idx = np.array([r[t] for t in targets])
        order = np.argsort(idx)
        out = []
        for h in (0, 1):
            m = np.load(self.root / f'{screen}.h{h}.npy', mmap_mode='r')
            block = np.asarray(m[idx[order]][:, genes], dtype=np.float32)
            inv = np.empty_like(order)
            inv[order] = np.arange(len(order))
            out.append(block[inv])
        return out[0], out[1]

    def allowed_sources(self, dest):
        d = self.screens[dest]
        return [s for s, v in self.screens.items()
                if s != dest and v['family'] != d['family'] and v['lab'] != d['lab']]


def best_scale(pred, A, B):
    """The single scale minimising the disattenuated error. It is fitted on the TRUTH: an oracle, diagnostic only."""
    cross = float(np.einsum('ij,ij->i', pred, (A + B) / 2).sum())
    own = float(np.einsum('ij,ij->i', pred, pred).sum())
    return cross / own if own > 0 else 0.0


def mse_at(pred, A, B, s=1.0):
    """Disattenuated sum_p ||s*pred - truth||^2 / sum_p ||truth||^2 at a GIVEN scale s (10-21 repair).

    Arms compared at one shared s (1.0 = the prediction as emitted, or the reference arm's fitted scale applied to
    every arm) pay for their magnitude; `mse_raw` refits s per arm and so hides any magnitude change."""
    den = float(np.einsum('ij,ij->i', A, B).sum())
    if den <= 0:
        return float('nan')
    cross = float(np.einsum('ij,ij->i', pred, (A + B) / 2).sum())
    own = float(np.einsum('ij,ij->i', pred, pred).sum())
    return (own * s * s - 2 * s * cross + den) / den


def mse_raw(pred, A, B):
    """Disattenuated sum_p ||s*pred - truth||^2 / sum_p ||truth||^2 at the best single scale s.

    ORACLE: s is refitted to the truth for every arm, so magnitude differences between arms are invisible. Kept as a
    diagnostic; decisions use `mse_at` with one shared scale (10-21 repair)."""
    den = float(np.einsum('ij,ij->i', A, B).sum())
    if den <= 0:
        return float('nan')
    cross = float(np.einsum('ij,ij->i', pred, (A + B) / 2).sum())
    own = float(np.einsum('ij,ij->i', pred, pred).sum())
    if own <= 0:
        return 1.0
    s = cross / own
    return (own * s * s - 2 * s * cross + den) / den


def pds_of(pred, A, B):
    P, T = unit(pred), unit((A + B) / 2)
    C = P @ T.T
    n = len(P)
    out = []
    for i in range(n):
        d = 1 - C[i]
        r = np.sum(d < d[i]) + 0.5 * (np.sum(d == d[i]) - 1)
        out.append(1 - r / (n - 1))
    return float(np.mean(out))


def fuse(corpus, dest, targets, genes, weights=None, center=True):
    """Weighted mean of unit source directions, each source centred on its own mean response."""
    srcs = corpus.allowed_sources(dest)
    acc = np.zeros((len(targets), len(genes)))
    cov = np.zeros(len(targets))
    used = []
    for s in srcs:
        w = 1.0 if weights is None else float(weights.get(s, 0.0))
        if w <= 0:
            continue
        r = corpus.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 10:
            continue
        sm = corpus.mask(s)[genes]
        A, B = corpus.halves(s, mine, genes)
        M = (A + B) / 2
        if center:
            M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        M[:, ~sm] = 0.0
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is None:
                continue
            acc[i] += w * unit(M[j])
            cov[i] += w
        used.append(s)
    nz = cov > 0
    acc[nz] /= cov[nz, None]
    return acc, nz, used


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--targets', choices=['panel', 'shared', 'responsive'], default='panel')
    p.add_argument('--max-targets', type=int, default=400)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    c = Corpus(a.corpus)
    panel = [t for t in challenge.panel() if t in c.index]

    rows = []
    for dest in c.screens:
        r = c.rows(dest)
        if a.targets == 'panel':
            tg = [t for t in panel if t in r]
        elif a.targets == 'responsive':
            # Arc picked targets that RESPOND in its own six lines, so a held-out context must be
            # judged on its own responders too; on the challenge panel every source context is
            # near-inert (median n_real 1-4) and raw mse reads ~1.0 for every arm. Selecting on
            # <A,B> biases the absolute level, so this gate RANKS arms -- all arms see the same
            # targets -- and its mse is not board-comparable.
            allt = [t for t in c.targets if t in r]
            g0 = np.flatnonzero(c.mask(dest))
            step = 4000
            en = []
            for i in range(0, len(allt), step):
                blk = allt[i:i + step]
                Aa, Bb = c.halves(dest, blk, g0)
                en.append(np.einsum('ij,ij->i', Aa, Bb))
            en = np.concatenate(en)
            tg = [allt[i] for i in np.argsort(-en)[:a.max_targets]]
        else:
            tg = [t for t in c.targets if t in r][:a.max_targets]
        if len(tg) < 25:
            print(f'{dest:26s} only {len(tg)} evaluable targets, skipped', flush=True)
            continue
        tg = tg[:a.max_targets]
        genes = np.flatnonzero(c.mask(dest))
        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        keep = e > 0
        prod_plus = {s_: PROD_WEIGHTS.get(s_, 1.0) for s_ in c.screens}
        prod_only = {s_: PROD_WEIGHTS.get(s_, 0.0) for s_ in c.screens}
        for label, w, ctr in (('flat_centred', None, True), ('prod_centred', prod_only, True),
                              ('prodplus_centred', prod_plus, True),
                              ('flat_uncentred', None, False)):
            pred, cov, used = fuse(c, dest, tg, genes, weights=w, center=ctr)
            ok = keep & cov
            if ok.sum() < 25:
                continue
            # pds feature space drops every panel target gene, as the scorer does
            names = challenge.axis()[genes]
            feat = np.array([i for i, g in enumerate(names) if g not in set(challenge.panel())])
            m = mse_raw(pred[ok], A[ok], B[ok])
            d = pds_of(pred[ok][:, feat], A[ok][:, feat], B[ok][:, feat])
            rows.append({'dest': dest, 'family': c.screens[dest]['family'], 'arm': label,
                         'n': int(ok.sum()), 'n_sources': len(used), 'mse_raw': m, 'pds_raw': d,
                         'mse_scaled': (ANCH_MSE[0] - m) / (ANCH_MSE[0] - ANCH_MSE[1]),
                         'pds_scaled': (d - ANCH_PDS[0]) / (ANCH_PDS[1] - ANCH_PDS[0])})
            print(f'{dest:26s} {label:16s} n={ok.sum():4d} src={len(used):2d} '
                  f'mse_raw {m:7.4f} ({rows[-1]["mse_scaled"]:+.4f})  '
                  f'pds {d:6.4f} ({rows[-1]["pds_scaled"]:+.4f})', flush=True)

    df = pd.DataFrame(rows)
    print('\n=== mean over held-out contexts ===')
    print(df.groupby('arm')[['mse_raw', 'mse_scaled', 'pds_raw', 'pds_scaled']].mean().round(4).to_string())
    out = a.out or (a.corpus / f'gate_{a.targets}.csv')
    df.to_csv(out, index=False)
    print('\nwrote', out)


if __name__ == '__main__':
    main()
