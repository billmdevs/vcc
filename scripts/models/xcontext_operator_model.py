"""Track B, step 4: a REALIZABLE context-transfer model, scored leave-one-context-out.

`xcontext_transfer_operator.py` showed that a learned linear operator beats the identity the
pipeline assumes in 40/40 non-sibling pairs (mean disattenuated cosine 0.276 vs 0.056). But it
fit T on the destination's own targets, which we never have for A/B/C or D/E/F.

Here nothing from the held-out context's perturbations is used. For each source s we average the
operators T(s -> c') fitted on OTHER destinations c' -- never the held-out context, never its
family, never its lab -- and apply that destination-agnostic operator to the held-out context.
If it still beats the identity, the win is real and shippable; if it does not, the gain was
destination-specific and the model needs the context's control cells to condition on.

Scored with the board's own pooled members through `xcontext_gate`, so the numbers are directly
comparable to the flat-fusion baseline there.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np

from vcc26 import challenge
from xcontext_gate import ANCH_MSE, ANCH_PDS, Corpus, mse_raw, pds_of, unit
from xcontext_rank_ceiling import randomized_rsv, responsive
from xcontext_transfer_operator import fit_ridge


def project(c, screen, targets, genes, U):
    A, B = c.halves(screen, targets, genes)
    M = (A + B) / 2
    M[:, ~c.mask(screen)[genes]] = 0.0
    return M @ U.T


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
    panel = set(challenge.panel())
    rows = []

    for dest in c.screens:
        genes = np.flatnonzero(c.mask(dest))
        tg = responsive(c, dest, genes, a.n_eval)
        if len(tg) < 50:
            continue
        srcs = c.allowed_sources(dest)
        if len(srcs) < 3:
            continue

        # --- basis from screens outside the held-out family/lab only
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

        # --- destination-agnostic operator per source, fitted only on OTHER destinations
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
                shared = sorted(set(c.rows(s)) & set(c.rows(other)))
                if len(shared) < a.min_shared:
                    continue
                order = [t for t in responsive(c, other, genes, len(c.rows(other)))
                         if t in set(shared)][:a.n_fit]
                if len(order) < a.min_shared:
                    continue
                X = project(c, s, order, genes, U)
                Y = project(c, other, order, genes, U)
                scale = a.lam * float(np.trace(X.T @ X)) / a.k
                Ts.append(fit_ridge(X, Y, scale))
            if Ts:
                ops[s] = np.mean(Ts, axis=0)

        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        names = challenge.axis()[genes]
        feat = np.array([i for i, g in enumerate(names) if g not in panel])

        ident = np.zeros((len(tg), len(genes)))
        oper = np.zeros((len(tg), len(genes)))
        cov_i = np.zeros(len(tg))
        cov_o = np.zeros(len(tg))
        for s in srcs:
            r = c.rows(s)
            mine = [t for t in tg if t in r]
            if len(mine) < 10:
                continue
            Aa, Bb = c.halves(s, mine, genes)
            raw = (Aa + Bb) / 2
            raw[:, ~c.mask(s)[genes]] = 0.0
            X = raw @ U.T
            pos = {t: i for i, t in enumerate(mine)}
            T = ops.get(s)
            tr = (X @ T.T) @ U if T is not None else None
            for i, t in enumerate(tg):
                j = pos.get(t)
                if j is None:
                    continue
                ident[i] += unit(raw[j]); cov_i[i] += 1
                if tr is not None:
                    oper[i] += unit(tr[j]); cov_o[i] += 1
        ok = (e > 0) & (cov_i > 0) & (cov_o > 0)
        if ok.sum() < 25:
            print(f'{dest:26s} skipped (ok={ok.sum()})', flush=True)
            continue
        ident[cov_i > 0] /= cov_i[cov_i > 0, None]
        oper[cov_o > 0] /= cov_o[cov_o > 0, None]

        row = {'dest': dest, 'family': c.screens[dest]['family'], 'n': int(ok.sum()),
               'n_ops': len(ops)}
        for label, P in (('identity_fusion', ident), ('operator_fusion', oper),
                         ('half_half', unit(ident) + unit(oper))):
            m = mse_raw(P[ok], A[ok], B[ok])
            d = pds_of(P[ok][:, feat], A[ok][:, feat], B[ok][:, feat])
            row[f'{label}_mse'] = m
            row[f'{label}_pds'] = d
            row[f'{label}_mse_scaled'] = (ANCH_MSE[0] - m) / (ANCH_MSE[0] - ANCH_MSE[1])
            row[f'{label}_pds_scaled'] = (d - ANCH_PDS[0]) / (ANCH_PDS[1] - ANCH_PDS[0])
        rows.append(row)
        print(f'{dest:26s} n={row["n"]:4d} ops={len(ops):2d} | '
              f'ident mse {row["identity_fusion_mse"]:.4f} pds {row["identity_fusion_pds"]:.4f} | '
              f'oper mse {row["operator_fusion_mse"]:.4f} pds {row["operator_fusion_pds"]:.4f} | '
              f'half mse {row["half_half_mse"]:.4f} pds {row["half_half_pds"]:.4f}', flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    print('\n=== mean over held-out contexts ===')
    cols = [f'{l}_{m}' for l in ('identity_fusion', 'operator_fusion', 'half_half')
            for m in ('mse', 'pds', 'mse_scaled', 'pds_scaled')]
    print(df[cols].mean().round(4).to_string())
    print(f'\noperator beats identity on mse in '
          f'{int((df.operator_fusion_mse < df.identity_fusion_mse).sum())}/{len(df)}, '
          f'on pds in {int((df.operator_fusion_pds > df.identity_fusion_pds).sum())}/{len(df)}')
    out = a.out or (a.corpus / 'operator_model.csv')
    df.to_csv(out, index=False)
    print('wrote', out)


if __name__ == '__main__':
    main()
