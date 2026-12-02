"""Track B, step 5: condition the transfer on how active each program is in the destination.

Step 3 found a context's own control cells span 0.60 of its true response energy. Step 4 found a
learned transfer operator beats the identity in 40/40 pairs but a destination-AGNOSTIC average
of those operators does not -- the gain is destination-specific. Put together, those say the
operator is mostly a per-context re-weighting of programs, and the diagonal arm of step 4
(0.116 vs the identity's 0.056) says a diagonal captures a real part of it.

The hypothesis here is the minimal realizable form of that, with ONE global parameter:

    a perturbation moves a cell along the axes that cell already varies along, in proportion to
    how much it varies along them,

    dhat(c, t) = U^T [ (sigma_c / sigma_s)^eta  *  U d(s, t) ]

where sigma_x[k] is the spread of program k across context x's CONTROL cells. Everything it
needs for an unseen context is 18,400 control cells, which is exactly what A/B/C and D/E/F ship.
eta = 0 is the identity the current pipeline assumes.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse

import numpy as np
import scipy.sparse as sp

from vcc26 import challenge
from vcc26.atlas import ATLAS
from xcontext_gate import ANCH_MSE, ANCH_PDS, Corpus, mse_raw, pds_of, unit
from xcontext_rank_ceiling import randomized_rsv, responsive

ETAS = (0.0, 0.25, 0.5, 0.75, 1.0, 1.5)


def control_cells(screen, genes, max_cells=20000, seed=0):
    path = ATLAS / screen / 'controls.npz'
    if not path.exists():
        return None
    z = np.load(path)
    x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
    if x.shape[0] < 500:
        return None
    tot = np.asarray(x.sum(axis=1)).ravel()
    x = x[tot > 0]
    tot = tot[tot > 0]
    if x.shape[0] > max_cells:
        pick = np.random.default_rng(seed).choice(x.shape[0], max_cells, replace=False)
        x, tot = x[pick], tot[pick]
    y = (sp.diags(5e4 / tot) @ x[:, genes]).toarray().astype(np.float32)
    np.log1p(y, out=y)
    y -= y.mean(axis=0, keepdims=True)
    return y


def activity(screen, genes, U, cache):
    """sigma[k]: spread of program k across the screen's control cells, mean-normalised."""
    if screen in cache:
        return cache[screen]
    y = control_cells(screen, genes)
    if y is None:
        cache[screen] = None
        return None
    s = (y @ U.T).std(axis=0).astype(np.float64)
    cache[screen] = s / max(s.mean(), 1e-12)
    return cache[screen]


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--k', type=int, default=128)
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--n-dict-rows', type=int, default=8000)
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
        per = max(1, a.n_dict_rows // max(len(srcs), 1))
        stack = []
        for s in srcs:
            st = responsive(c, s, genes, per)
            if len(st) < 20:
                continue
            A, B = c.halves(s, st, genes)
            M = (A + B) / 2
            M[:, ~c.mask(s)[genes]] = 0.0
            stack.append(unit(M).astype(np.float32))
        if not stack:
            continue
        U = randomized_rsv(np.concatenate(stack), a.k)
        del stack

        cache = {}
        sig_d = activity(dest, genes, U, cache)
        if sig_d is None:
            print(f'{dest:26s} no control cells, skipped', flush=True)
            continue

        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        names = challenge.axis()[genes]
        feat = np.array([i for i, g in enumerate(names) if g not in panel])

        acc = {eta: np.zeros((len(tg), len(genes))) for eta in ETAS}
        cov = np.zeros(len(tg))
        for s in srcs:
            sig_s = activity(s, genes, U, cache)
            if sig_s is None:
                continue
            r = c.rows(s)
            mine = [t for t in tg if t in r]
            if len(mine) < 10:
                continue
            Aa, Bb = c.halves(s, mine, genes)
            raw = (Aa + Bb) / 2
            raw[:, ~c.mask(s)[genes]] = 0.0
            X = raw @ U.T
            ratio = sig_d / np.maximum(sig_s, 1e-9)
            pos = {t: i for i, t in enumerate(mine)}
            for eta in ETAS:
                # eta = 0 reproduces the projected source direction exactly
                scaled = (X * (ratio ** eta)) @ U
                for i, t in enumerate(tg):
                    j = pos.get(t)
                    if j is not None:
                        acc[eta][i] += unit(scaled[j])
            for i, t in enumerate(tg):
                if t in pos:
                    cov[i] += 1
        ok = (e > 0) & (cov > 0)
        if ok.sum() < 25:
            continue
        row = {'dest': dest, 'family': c.screens[dest]['family'], 'n': int(ok.sum())}
        for eta in ETAS:
            P = acc[eta]
            P[cov > 0] /= cov[cov > 0, None]
            m = mse_raw(P[ok], A[ok], B[ok])
            d = pds_of(P[ok][:, feat], A[ok][:, feat], B[ok][:, feat])
            row[f'mse_{eta}'] = m
            row[f'pds_{eta}'] = d
            row[f'mse_sc_{eta}'] = (ANCH_MSE[0] - m) / (ANCH_MSE[0] - ANCH_MSE[1])
            row[f'pds_sc_{eta}'] = (d - ANCH_PDS[0]) / (ANCH_PDS[1] - ANCH_PDS[0])
        rows.append(row)
        print(f'{dest:26s} n={row["n"]:4d} | ' + '  '.join(
            f'eta{eta:g}: mse {row[f"mse_{eta}"]:.4f} pds {row[f"pds_{eta}"]:.4f}'
            for eta in ETAS), flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    print('\n=== mean over held-out contexts ===')
    print(f'{"eta":>6s} {"mse_raw":>9s} {"pds_raw":>9s} {"mse_sc":>8s} {"pds_sc":>8s}')
    for eta in ETAS:
        print(f'{eta:6g} {df[f"mse_{eta}"].mean():9.4f} {df[f"pds_{eta}"].mean():9.4f} '
              f'{df[f"mse_sc_{eta}"].mean():8.4f} {df[f"pds_sc_{eta}"].mean():8.4f}')
    for eta in ETAS[1:]:
        wm = int((df[f'mse_{eta}'] < df['mse_0.0']).sum())
        wp = int((df[f'pds_{eta}'] > df['pds_0.0']).sum())
        print(f'  eta {eta:g} beats eta 0 on mse {wm}/{len(df)}, on pds {wp}/{len(df)}')
    out = a.out or (a.corpus / 'program_activity.csv')
    df.to_csv(out, index=False)
    print('wrote', out)


if __name__ == '__main__':
    main()
