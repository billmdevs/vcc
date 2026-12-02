"""Track B, step 6: split the transfer operator's gain into DIRECTION and AMPLITUDE.

Step 5 measured the destination-agnostic operator over 15 held-out contexts: mse raw 0.900 ->
0.834 (+0.070 scaled) but pds 0.841 -> 0.682 (-0.354 scaled), so it is net negative. The pds
loss is structural -- one shared linear map pulls every target toward the same transferable
directions and pds is a discrimination score.

But pds is EXACTLY invariant to a positive per-target rescale: it compares cosines, and scaling
a row cancels. So any part of the operator's mse gain that is really "which targets respond
strongly in this context" is free. These arms separate the two:

  amp_only   identity directions, operator per-target norms   -> pds identical to identity
  dir_only   operator directions, identity per-target norms
  decorr_w   operator, with the shared across-target component it induces shrunk back

If amp_only carries most of the gain, the shippable change is a per-target amplitude model and
it costs nothing on pds.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse

import numpy as np

from vcc26 import challenge
from xcontext_gate import ANCH_MSE, ANCH_PDS, Corpus, mse_raw, pds_of, unit
from xcontext_rank_ceiling import randomized_rsv, responsive
from xcontext_transfer_operator import fit_ridge


def recombine(direction, amplitude):
    """Rows of `direction`, rescaled to the row norms of `amplitude`."""
    return unit(direction) * np.linalg.norm(amplitude, axis=1, keepdims=True)


def decorrelate(P, gamma):
    """Shrink the shared across-target component: u_i <- u_i - gamma * mean_j u_j, norms kept."""
    U = unit(P)
    mu = U.mean(axis=0, keepdims=True)
    V = U - gamma * mu
    return unit(V) * np.linalg.norm(P, axis=1, keepdims=True)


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
                order = [t for t in responsive(c, other, genes, len(c.rows(other)))
                         if t in shared][:a.n_fit]
                if len(order) < a.min_shared:
                    continue
                Aa, Bb = c.halves(s, order, genes)
                X = ((Aa + Bb) / 2) @ U.T
                Aa, Bb = c.halves(other, order, genes)
                Y = ((Aa + Bb) / 2) @ U.T
                Ts.append(fit_ridge(X, Y, a.lam * float(np.trace(X.T @ X)) / a.k))
            if Ts:
                ops[s] = np.mean(Ts, axis=0)

        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        names = challenge.axis()[genes]
        feat = np.array([i for i, g in enumerate(names) if g not in panel])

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
            raw[:, ~c.mask(s)[genes]] = 0.0
            tr = ((raw @ U.T) @ T.T) @ U
            pos = {t: i for i, t in enumerate(mine)}
            for i, t in enumerate(tg):
                j = pos.get(t)
                if j is None:
                    continue
                # each source contributes a unit direction scaled by its own transferred norm,
                # so the fused amplitude is the sources' consensus on how big the response is
                ident[i] += unit(raw[j]) * np.linalg.norm(raw[j])
                oper[i] += unit(tr[j]) * np.linalg.norm(tr[j])
                cov[i] += 1
        ok = (e > 0) & (cov > 0)
        if ok.sum() < 25:
            continue
        ident[cov > 0] /= cov[cov > 0, None]
        oper[cov > 0] /= cov[cov > 0, None]

        arms = {'identity': ident, 'operator': oper,
                'amp_only': recombine(ident, oper), 'dir_only': recombine(oper, ident),
                'half': unit(ident) + unit(oper)}
        for g in (0.25, 0.5, 0.75):
            arms[f'decorr{g}'] = decorrelate(oper, g)
        row = {'dest': dest, 'family': c.screens[dest]['family'], 'n': int(ok.sum())}
        for label, P in arms.items():
            m = mse_raw(P[ok], A[ok], B[ok])
            d = pds_of(P[ok][:, feat], A[ok][:, feat], B[ok][:, feat])
            row[f'{label}_mse'] = m
            row[f'{label}_pds'] = d
            row[f'{label}_sum'] = ((ANCH_MSE[0] - m) / (ANCH_MSE[0] - ANCH_MSE[1])
                                   + (d - ANCH_PDS[0]) / (ANCH_PDS[1] - ANCH_PDS[0]))
        rows.append(row)
        print(f'{dest:26s} ' + ' | '.join(
            f'{l} {row[f"{l}_mse"]:.4f}/{row[f"{l}_pds"]:.4f}'
            for l in ('identity', 'operator', 'amp_only', 'dir_only')), flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    labels = ['identity', 'operator', 'amp_only', 'dir_only', 'half', 'decorr0.25', 'decorr0.5', 'decorr0.75']
    print('\n=== mean over held-out contexts ===')
    print(f'{"arm":>12s} {"mse_raw":>9s} {"pds_raw":>9s} {"mse_sc":>8s} {"pds_sc":>8s} {"sum_sc":>8s} {"win_mse":>8s}')
    for l in labels:
        m, d = df[f'{l}_mse'].mean(), df[f'{l}_pds'].mean()
        ms = (ANCH_MSE[0] - m) / (ANCH_MSE[0] - ANCH_MSE[1])
        ds = (d - ANCH_PDS[0]) / (ANCH_PDS[1] - ANCH_PDS[0])
        w = int((df[f'{l}_mse'] < df['identity_mse']).sum())
        print(f'{l:>12s} {m:9.4f} {d:9.4f} {ms:8.4f} {ds:8.4f} {ms + ds:8.4f} {w:5d}/{len(df)}')
    out = a.out or (a.corpus / 'operator_decompose.csv')
    df.to_csv(out, index=False)
    print('wrote', out)


if __name__ == '__main__':
    main()
