"""Track B, step 7: put the transfer operator where its cost does not apply -- the DE channel.

Steps 5 and 6 showed the destination-agnostic operator raises per-target directional accuracy
(mse raw 0.907 -> 0.851) but loses pds in 15/15 contexts, and that the gain is entirely in the
DIRECTION, not the amplitude -- so there is no pds-free version of it in the pooled channel.

pds is the only member that scores discrimination. fid, reach, jac and nmae are per-target and
do not care at all whether two targets look alike. If the operator's directional gain survives
into DE sign accuracy, it is pure profit on four of the six members.

Sign is preserved exactly between the two spaces -- sign(log1p(TS q) - log1p(TS p)) =
sign(log2(q/p)) -- so the pooled corpus answers the sign question directly, against the
official `compute_de` tables.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse

import numpy as np
import polars as pl

from vcc26 import challenge
from xcontext_gate import Corpus, unit
from xcontext_rank_ceiling import randomized_rsv, responsive
from xcontext_transfer_operator import fit_ridge

SIG = DATA_ROOT / 'signatures'
DEST_TABLE = {'orion_hct116': 'xatlas_hct116', 'orion_hek293t': 'xatlas_hek293t',
              'replogle_k562_gwps': 'replogle_k562_gwps', 'vcc2025_h1_full': 'vcc2025_h1',
              'replogle_rpe1': 'replogle_rpe1', 'replogle_k562_essential': 'replogle_k562_essential'}
ANCH_FID = (0.51259, 0.80912)
ANCH_REACH = (0.07875, 0.96620)


def kstar(match, in_den, p0=0.9):
    nd, nm = np.cumsum(in_den), np.cumsum(match)
    with np.errstate(invalid='ignore'):
        pur = np.where(nd > 0, nm / np.maximum(nd, 1), np.nan)
    hit = np.flatnonzero((nd > 0) & (pur >= p0))
    return int(nd[hit[-1]]) if len(hit) else 0


def ref_sig(tag, min_sig=50):
    df = (pl.scan_parquet(SIG / f'{tag}.de.parquet')
          .filter(pl.col('sig') & pl.col('log2_fold_change').is_finite()
                  & (pl.col('log2_fold_change') != 0))
          .select('target', 'gene', 'log2_fold_change').collect())
    out = {}
    for t, sub in df.partition_by('target', as_dict=True).items():
        name = t[0] if isinstance(t, tuple) else t
        g = np.array(sub['gene'].to_list())
        keep = g != name
        if keep.sum() < min_sig:
            continue
        out[name] = (g[keep], sub['log2_fold_change'].to_numpy()[keep].astype(np.float64))
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--k', type=int, default=128)
    p.add_argument('--lam', type=float, default=0.1)
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--n-fit', type=int, default=2000)
    p.add_argument('--n-dict-rows', type=int, default=8000)
    p.add_argument('--min-shared', type=int, default=250)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()
    rows = []

    for dest, tag in DEST_TABLE.items():
        if dest not in c.screens:
            continue
        if not (SIG / f'{tag}.de.parquet').exists():
            continue
        ref = ref_sig(tag)
        genes = np.flatnonzero(c.mask(dest))
        gpos = {g: i for i, g in enumerate(axis[genes])}
        order = responsive(c, dest, genes, len(c.rows(dest)))
        tg = [t for t in order if t in ref][:a.n_eval]
        if len(tg) < 30:
            print(f'{dest:26s} only {len(tg)} targets with a reference gate, skipped', flush=True)
            continue

        srcs = c.allowed_sources(dest)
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
                if other in (s, dest):
                    continue
                if c.screens[other]['family'] in (c.screens[dest]['family'], c.screens[s]['family']):
                    continue
                if c.screens[other]['lab'] in (c.screens[dest]['lab'], c.screens[s]['lab']):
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

        ident = np.zeros((len(tg), len(genes)))
        oper = np.zeros((len(tg), len(genes)))
        cov = np.zeros(len(tg))
        for s in srcs:
            T = ops.get(s)
            if T is None:
                continue
            r = c.rows(s)
            mine = [t for t in tg if t in r]
            if len(mine) < 10:
                continue
            Aa, Bb = c.halves(s, mine, genes)
            raw = (Aa + Bb) / 2
            sm = c.mask(s)[genes]
            raw[:, ~sm] = 0.0
            raw[:, sm] -= raw[:, sm].mean(axis=0, keepdims=True)     # centred, as production
            tr = ((raw @ U.T) @ T.T) @ U
            pos = {t: i for i, t in enumerate(mine)}
            for i, t in enumerate(tg):
                j = pos.get(t)
                if j is None:
                    continue
                ident[i] += unit(raw[j]); oper[i] += unit(tr[j]); cov[i] += 1
        keep = cov > 0
        ident[keep] /= cov[keep, None]
        oper[keep] /= cov[keep, None]

        row = {'dest': dest, 'n': int(keep.sum())}
        for label, P in (('identity', ident), ('operator', oper),
                         ('half', unit(ident) + unit(oper))):
            accs, reaches = [], []
            for i, t in enumerate(tg):
                if not keep[i]:
                    continue
                gnames, lr = ref[t]
                gi = np.array([gpos.get(g, -1) for g in gnames])
                m = gi >= 0
                if m.sum() < 10:
                    continue
                v, l = P[i, gi[m]], lr[m]
                den = np.isfinite(l) & (l != 0)
                accs.append(float(np.mean(np.sign(v[den]) == np.sign(l[den]))))
                o = np.argsort(-np.abs(v))
                mt = den[o] & (np.sign(v[o]) != 0) & (np.sign(v[o]) == np.sign(l[o]))
                reaches.append(kstar(mt.astype(float), den[o].astype(float)) / len(l))
            row[f'{label}_sign'] = float(np.mean(accs))
            row[f'{label}_reach'] = float(np.mean(reaches))
        rows.append(row)
        print(f'{dest:26s} n={row["n"]:4d} | ' + '  '.join(
            f'{l} sign {row[f"{l}_sign"]:.4f} reach {row[f"{l}_reach"]:.4f}'
            for l in ('identity', 'operator', 'half')), flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    print('\n=== mean over destinations with an official DE table ===')
    for l in ('identity', 'operator', 'half'):
        s, r = df[f'{l}_sign'].mean(), df[f'{l}_reach'].mean()
        print(f'{l:>10s} sign {s:.4f} (fid scaled {(s - ANCH_FID[0]) / (ANCH_FID[1] - ANCH_FID[0]):+.4f})'
              f'   reach {r:.4f} (scaled {(r - ANCH_REACH[0]) / (ANCH_REACH[1] - ANCH_REACH[0]):+.4f})')
    out = a.out or (a.corpus / 'operator_de.csv')
    df.to_csv(out, index=False)
    print('wrote', out)


if __name__ == '__main__':
    main()
