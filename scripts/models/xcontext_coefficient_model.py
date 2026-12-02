"""The C-model, step 1: predict the destination's response as COEFFICIENTS in its own
control-PC basis, from per-axis source evidence.

`xcontext_rank_ceiling.py` found a context's control cells span 0.60 of its true response energy
at K=64 -- more than every other screen's responses combined -- while we realise about 0.19.
`xcontext_ctrlpca_sweep.py` found that projecting an EXISTING prediction into that span adds
nothing, which is expected: a projection cannot add information. The coefficients have to be
predicted.

The alignment problem that usually kills this is sidestepped by never aligning PCs across
contexts. Each destination gets its own basis V_c, and one shared model is applied PER AXIS:

    a_k(c, t) = f( {<v_k(c), e_s(t)>}_s , coverage, sigma_k(c), rank k, ||e_s(t)|| )

so the model is permutation-equivariant over axes by construction and transfers to a context
whose basis it has never seen. Everything it needs for an unseen context is control cells.

Trained and scored leave-one-CONTEXT-out, same family and lab excluded, against the board's own
pooled members. The baseline is the plain projection of the flat fusion into the same basis,
which is what the current pipeline effectively does.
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
from xcontext_program_activity import control_cells
from xcontext_rank_ceiling import randomized_rsv, responsive


def basis_of(screen, genes, k, seed=0):
    """Top-k control-cell PCs of `screen`, plus each axis's spread across those cells."""
    y = control_cells(screen, genes, seed=seed)
    if y is None:
        return None, None
    V = randomized_rsv(y, min(k, y.shape[0] - 1, y.shape[1] - 1), seed=seed)
    sigma = (y @ V.T).std(axis=0).astype(np.float64)
    return V, sigma


def features(c, screen, targets, genes, V, sigma, sources):
    """(rows, n_feat) per (target, axis), plus the per-source projections for the baseline."""
    K = len(V)
    n = len(targets)
    proj = np.zeros((len(sources), n, K))
    cov = np.zeros((len(sources), n))
    norm = np.zeros((len(sources), n))
    for si, s in enumerate(sources):
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 5:
            continue
        Aa, Bb = c.halves(s, mine, genes)
        M = (Aa + Bb) / 2
        sm = c.mask(s)[genes]
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        nrm = np.linalg.norm(M, axis=1)
        P = unit(M) @ V.T
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is None:
                continue
            proj[si, i] = P[j]
            cov[si, i] = 1.0
            norm[si, i] = nrm[j]
    ncov = cov.sum(axis=0)
    mean = proj.sum(axis=0) / np.maximum(ncov[:, None], 1)
    sq = (proj ** 2).sum(axis=0) / np.maximum(ncov[:, None], 1)
    sd = np.sqrt(np.maximum(sq - mean ** 2, 0))
    agree = np.sign(proj).sum(axis=0) / np.maximum(ncov[:, None], 1)
    rank = np.tile(np.arange(K) / K, (n, 1))
    sg = np.tile(sigma / max(sigma.mean(), 1e-12), (n, 1))
    cols = [proj[si] for si in range(len(sources))]
    cols += [np.tile(cov[si][:, None], (1, K)) for si in range(len(sources))]
    cols += [mean, sd, agree, rank, sg, np.log1p(sg),
             np.tile(ncov[:, None], (1, K)),
             np.tile(np.log1p(norm.sum(axis=0))[:, None], (1, K))]
    X = np.stack(cols, axis=-1).reshape(n * K, -1)
    return X.astype(np.float32), mean


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--k', type=int, default=64)
    p.add_argument('--n-train', type=int, default=1500)
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--alpha', type=float, default=1.0)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    c = Corpus(a.corpus)
    panel = set(challenge.panel())
    # only contexts with control cells can host a basis
    hosts = [s for s in c.screens if (DATA_ROOT / f'atlas/{s}/controls.npz').exists()]
    rows = []

    for dest in hosts:
        genes = np.flatnonzero(c.mask(dest))
        V, sigma = basis_of(dest, genes, a.k)
        if V is None:
            continue
        srcs = c.allowed_sources(dest)
        if len(srcs) < 3:
            continue
        tg = responsive(c, dest, genes, a.n_eval)
        if len(tg) < 50:
            continue

        # --- training rows from every OTHER host context, in ITS own basis
        XS, YS = [], []
        for tr in hosts:
            if tr == dest:
                continue
            if c.screens[tr]['family'] == c.screens[dest]['family']:
                continue
            if c.screens[tr]['lab'] == c.screens[dest]['lab']:
                continue
            tr_srcs = [s for s in srcs if s != tr
                       and c.screens[s]['family'] != c.screens[tr]['family']
                       and c.screens[s]['lab'] != c.screens[tr]['lab']]
            if len(tr_srcs) < 3:
                continue
            tgenes = np.flatnonzero(c.mask(tr))
            Vt, sgt = basis_of(tr, tgenes, a.k)
            if Vt is None:
                continue
            tt = responsive(c, tr, tgenes, a.n_train)
            X, _ = features(c, tr, tt, tgenes, Vt, sgt, srcs)
            Aa, Bb = c.halves(tr, tt, tgenes)
            # fit on half A only; the destination is scored on both halves, and a model fitted on
            # a noisy half cannot inherit that half's noise into another context
            Y = (unit(Aa) @ Vt.T).reshape(-1)
            XS.append(X)
            YS.append(Y.astype(np.float32))
        if not XS:
            continue
        X = np.concatenate(XS)
        Y = np.concatenate(YS)
        G = X.T @ X + a.alpha * len(X) * np.eye(X.shape[1], dtype=np.float32)
        w = np.linalg.solve(G, X.T @ Y)

        # --- score on the held-out context
        Xd, plain_proj = features(c, dest, tg, genes, V, sigma, srcs)
        ahat = (Xd @ w).reshape(len(tg), a.k)
        pred_model = ahat @ V
        pred_proj = plain_proj @ V
        flat = np.zeros((len(tg), len(genes)))
        cov = np.zeros(len(tg))
        for s in srcs:
            r = c.rows(s)
            mine = [t for t in tg if t in r]
            if len(mine) < 5:
                continue
            Aa, Bb = c.halves(s, mine, genes)
            M = (Aa + Bb) / 2
            sm = c.mask(s)[genes]
            M[:, ~sm] = 0.0
            M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
            pos = {t: i for i, t in enumerate(mine)}
            for i, t in enumerate(tg):
                j = pos.get(t)
                if j is not None:
                    flat[i] += unit(M[j]); cov[i] += 1
        flat[cov > 0] /= cov[cov > 0, None]

        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        ok = (e > 0) & (cov > 0)
        names = challenge.axis()[genes]
        feat = np.array([i for i, g in enumerate(names) if g not in panel])
        row = {'dest': dest, 'n': int(ok.sum()), 'n_train_rows': int(len(X))}
        for label, P in (('flat_fusion', flat), ('projected', pred_proj), ('c_model', pred_model),
                         ('flat_plus_model', unit(flat) + unit(pred_model))):
            m = mse_raw(P[ok], A[ok], B[ok])
            d = pds_of(P[ok][:, feat], A[ok][:, feat], B[ok][:, feat])
            row[f'{label}_mse'] = m
            row[f'{label}_pds'] = d
        rows.append(row)
        print(f'{dest:26s} n={row["n"]:4d} | ' + ' | '.join(
            f'{l} {row[f"{l}_mse"]:.4f}/{row[f"{l}_pds"]:.4f}'
            for l in ('flat_fusion', 'projected', 'c_model', 'flat_plus_model')), flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    print('\n=== mean over held-out contexts ===')
    print(f'{"arm":>18s} {"mse_raw":>9s} {"pds_raw":>9s} {"mse_sc":>8s} {"pds_sc":>8s} {"sum":>8s}')
    for l in ('flat_fusion', 'projected', 'c_model', 'flat_plus_model'):
        m, d = df[f'{l}_mse'].mean(), df[f'{l}_pds'].mean()
        ms = (ANCH_MSE[0] - m) / (ANCH_MSE[0] - ANCH_MSE[1])
        ds = (d - ANCH_PDS[0]) / (ANCH_PDS[1] - ANCH_PDS[0])
        print(f'{l:>18s} {m:9.4f} {d:9.4f} {ms:8.4f} {ds:8.4f} {ms + ds:8.4f}')
    out = a.out or (a.corpus / 'coefficient_model.csv')
    df.to_csv(out, index=False)
    print('wrote', out)


if __name__ == '__main__':
    main()
