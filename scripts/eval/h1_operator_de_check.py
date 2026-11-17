"""G3 pre-flight: does the transfer operator's DE gain survive ON TOP OF the production head?

`xcontext_operator_de.py` measured the operator against a flat source fusion. The production
per-cell head is not that: it is 0.5 incumbent + 0.5 fusion, with se_shrink 2, control-PCA
smoothing and L1-optimal sizes. A gain over a weaker baseline need not survive over a stronger
one, so this re-measures on the one fixture where the production head exists (H1, 400-cell
reference, median n_real 258) with the official `compute_de` table.

Arms, all at matched blend weights so the comparison is the OPERATOR, not the blend:
  base        production call_lfc
  plain_a     production blended with the plain centred source fusion   (this is G2's direction)
  oper_a      production blended with the operator-transferred fusion   (this is G3)
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np
import polars as pl

from vcc26 import challenge
from xcontext_gate import Corpus, unit
from xcontext_rank_ceiling import randomized_rsv, responsive
from xcontext_transfer_operator import fit_ridge

HEAD = Path.home() / 'vcc-data/campaign/20261006/cellse_h1/se2_cpca.npz'
REAL = Path.home() / ('vcc-data/campaign/20261006/cclamp_h1/arms/'
                      'x20_a12-49935e9f5d77/score/de_real.parquet')
DEST = 'vcc2025_h1_full'
ANCH_FID = (0.51259, 0.80912)
ANCH_REACH = (0.07875, 0.96620)
MIX = (0.0, 0.25, 0.5, 0.75, 0.9)


def kstar(match, in_den, p0=0.9):
    nd, nm = np.cumsum(in_den), np.cumsum(match)
    with np.errstate(invalid='ignore'):
        pur = np.where(nd > 0, nm / np.maximum(nd, 1), np.nan)
    hit = np.flatnonzero((nd > 0) & (pur >= p0))
    return int(nd[hit[-1]]) if len(hit) else 0


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=Path.home() / 'vcc-data/corpus_xctx')
    p.add_argument('--k', type=int, default=128)
    p.add_argument('--lam', type=float, default=0.1)
    p.add_argument('--n-fit', type=int, default=2000)
    p.add_argument('--n-dict-rows', type=int, default=8000)
    p.add_argument('--min-shared', type=int, default=250)
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()

    f = np.load(HEAD)
    targets, hgenes = f['targets'].astype(str), f['genes'].astype(str)
    call = f['call_lfc'].astype(np.float64)
    hpos = {g: i for i, g in enumerate(hgenes)}

    genes = np.flatnonzero(c.mask(DEST))
    srcs = c.allowed_sources(DEST)
    print(f'{len(srcs)} allowed sources for {DEST}: {srcs}', flush=True)

    per = max(1, a.n_dict_rows // len(srcs))
    stack = []
    for s in srcs:
        st = responsive(c, s, genes, per)
        if len(st) < 20:
            continue
        A, B = c.halves(s, st, genes)
        M = (A + B) / 2
        M[:, ~c.mask(s)[genes]] = 0.0
        stack.append(unit(M).astype(np.float32))
    U = randomized_rsv(np.concatenate(stack), a.k)
    del stack

    ops = {}
    for s in srcs:
        Ts = []
        for other in c.screens:
            if other in (s, DEST):
                continue
            if c.screens[other]['family'] in (c.screens[DEST]['family'], c.screens[s]['family']):
                continue
            if c.screens[other]['lab'] in (c.screens[DEST]['lab'], c.screens[s]['lab']):
                continue
            shared = set(c.rows(s)) & set(c.rows(other))
            if len(shared) < a.min_shared:
                continue
            ordo = [t for t in responsive(c, other, genes, len(c.rows(other)))
                    if t in shared][:a.n_fit]
            if len(ordo) < a.min_shared:
                continue
            Aa, Bb = c.halves(s, ordo, genes)
            X = ((Aa + Bb) / 2) @ U.T
            Aa, Bb = c.halves(other, ordo, genes)
            Y = ((Aa + Bb) / 2) @ U.T
            Ts.append(fit_ridge(X, Y, a.lam * float(np.trace(X.T @ X)) / a.k))
        if Ts:
            ops[s] = np.mean(Ts, axis=0)
            print(f'  operator for {s:26s} from {len(Ts)} destinations', flush=True)

    # --- the two fusions, on the production head's gene axis
    cols = np.array([hpos.get(g, -1) for g in axis[genes]])
    ok_col = cols >= 0
    plain = np.zeros((len(targets), len(hgenes)))
    oper = np.zeros((len(targets), len(hgenes)))
    cov = np.zeros(len(targets))
    for s in srcs:
        T = ops.get(s)
        if T is None:
            continue
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 10:
            continue
        Aa, Bb = c.halves(s, mine, genes)
        raw = (Aa + Bb) / 2
        sm = c.mask(s)[genes]
        raw[:, ~sm] = 0.0
        raw[:, sm] -= raw[:, sm].mean(axis=0, keepdims=True)
        tr = ((raw @ U.T) @ T.T) @ U
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is None:
                continue
            plain[i, cols[ok_col]] += unit(raw[j])[ok_col]
            oper[i, cols[ok_col]] += unit(tr[j])[ok_col]
            cov[i] += 1
    keep = cov > 0
    plain[keep] /= cov[keep, None]
    oper[keep] /= cov[keep, None]

    df = pl.read_parquet(REAL, columns=['target', 'feature', 'log2_fold_change', 'p_adj'])
    rows = {t[0] if isinstance(t, tuple) else t: s
            for t, s in df.partition_by('target', as_dict=True).items()}

    def score(P):
        accs, reaches = [], []
        for ti, t in enumerate(targets):
            sub = rows.get(t)
            if sub is None or not keep[ti]:
                continue
            feat = sub['feature'].to_numpy()
            rl = sub['log2_fold_change'].to_numpy().astype(np.float64)
            padj = sub['p_adj'].to_numpy().astype(np.float64)
            gi = np.array([hpos.get(g, -1) for g in feat])
            m = (gi >= 0) & (feat != t) & (padj < 0.05)
            gi, rl = gi[m], rl[m]
            if len(gi) < 10:
                continue
            v = P[ti, gi]
            den = np.isfinite(rl) & (rl != 0)
            accs.append(float(np.mean(np.sign(v[den]) == np.sign(rl[den]))))
            o = np.argsort(-np.abs(v))
            mt = den[o] & (np.sign(v[o]) != 0) & (np.sign(v[o]) == np.sign(rl[o]))
            reaches.append(kstar(mt.astype(float), den[o].astype(float)) / len(rl))
        return float(np.mean(accs)), float(np.mean(reaches)), len(accs)

    # the arm that `xcontext_operator_de.py` actually validated: the FUSION is the 50/50 of the
    # plain and operator-transferred directions, and THAT is what the production head blends with
    both = unit(plain) + unit(oper)
    out = {}
    print(f'\n{"arm":>14s} {"sign":>8s} {"fid_sc":>8s} {"reach":>8s} {"reach_sc":>9s} {"n":>5s}')
    for label, F in (('plain', plain), ('oper', oper), ('both', both)):
        for mix in MIX:
            nI = np.linalg.norm(call, axis=1, keepdims=True)
            nF = np.linalg.norm(F, axis=1, keepdims=True)
            P = ((1 - mix) * call / np.maximum(nI, 1e-12) + mix * F / np.maximum(nF, 1e-12))
            P = P / np.maximum(np.linalg.norm(P, axis=1, keepdims=True), 1e-12) * nI
            s, r, n = score(P)
            key = 'base' if mix == 0 else f'{label}_{mix:g}'
            if key in out:
                continue
            out[key] = {'sign': s, 'reach': r, 'n': n}
            print(f'{key:>14s} {s:8.4f} {(s - ANCH_FID[0]) / (ANCH_FID[1] - ANCH_FID[0]):8.4f} '
                  f'{r:8.4f} {(r - ANCH_REACH[0]) / (ANCH_REACH[1] - ANCH_REACH[0]):9.4f} {n:5d}')
    root = Path.home() / 'vcc-data/campaign/20261011'
    (root / 'h1_operator_de_check.json').write_text(json.dumps(out, indent=1))
    print('\nwrote', root / 'h1_operator_de_check.json')


if __name__ == '__main__':
    main()
