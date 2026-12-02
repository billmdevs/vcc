"""Track B, step 2: is there a LEARNABLE context-to-context transfer operator at all?

The whole hand-built pipeline assumes the identity: a target's response in a source line is,
up to a scale, its response in the destination. A trained model is only worth building if some
operator T beats that identity -- i.e. if the way responses change between two cell contexts is
systematic rather than idiosyncratic.

This measures the UPPER BOUND on that idea. For a non-sibling pair (s -> c) it fits T on c's own
training targets and tests on c's held-out targets. In the real task we never see any of c's
responses, so a realizable model can only do worse. If even this upper bound does not beat the
identity, context transfer is not learnable from these screens and Track B should stop here.

Everything happens in a K-dimensional program basis built from THIRD-PARTY screens (neither s
nor c), so the basis itself leaks nothing. Scoring is split-half disattenuated against held-out
targets, which share no rows with the fit.
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np

from xcontext_gate import Corpus, unit
from xcontext_rank_ceiling import randomized_rsv, responsive


def fit_ridge(X, Y, lam):
    """argmin ||X T^T - Y||^2 + lam ||T||^2, X (n,K) Y (n,K) -> T (K,K)."""
    K = X.shape[1]
    G = X.T @ X + lam * np.eye(K)
    return np.linalg.solve(G, X.T @ Y).T


def cos_dis(pred, A, B):
    """Mean disattenuated cosine: <pred, (A+B)/2> / (||pred|| sqrt(<A,B>))."""
    e = np.einsum('ij,ij->i', A, B)
    ok = e > 0
    num = np.einsum('ij,ij->i', pred[ok], (A[ok] + B[ok]) / 2)
    den = np.linalg.norm(pred[ok], axis=1) * np.sqrt(e[ok])
    good = den > 0
    return float(np.mean(num[good] / den[good]))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--k', type=int, default=128)
    p.add_argument('--min-shared', type=int, default=400)
    p.add_argument('--n-dict-rows', type=int, default=8000)
    p.add_argument('--max-pairs', type=int, default=40)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    c = Corpus(a.corpus)
    rng = np.random.default_rng(0)
    rows = []

    pairs = []
    for dest in c.screens:
        for src in c.allowed_sources(dest):
            shared = set(c.rows(dest)) & set(c.rows(src))
            if len(shared) >= a.min_shared:
                pairs.append((dest, src, len(shared)))
    pairs.sort(key=lambda x: -x[2])
    pairs = pairs[:a.max_pairs]
    print(f'{len(pairs)} non-sibling pairs with >= {a.min_shared} shared targets\n', flush=True)

    basis_cache = {}
    for dest, src, nsh in pairs:
        genes = np.flatnonzero(c.mask(dest) & c.mask(src))
        if len(genes) < 5000:
            continue
        third = [s for s in c.allowed_sources(dest)
                 if s != src and c.screens[s]['family'] != c.screens[src]['family']
                 and c.screens[s]['lab'] != c.screens[src]['lab']]
        if len(third) < 3:
            continue
        key = (frozenset(third), len(genes))
        if key not in basis_cache:
            per = max(1, a.n_dict_rows // len(third))
            stack = []
            for s in third:
                st = responsive(c, s, genes, per)
                if len(st) < 20:
                    continue
                Sa, Sb = c.halves(s, st, genes)
                M = (Sa + Sb) / 2
                M[:, ~c.mask(s)[genes]] = 0.0
                stack.append(unit(M).astype(np.float32))
            basis_cache[key] = randomized_rsv(np.concatenate(stack), a.k)
        U = basis_cache[key]

        shared = sorted(set(c.rows(dest)) & set(c.rows(src)))
        # restrict to targets that actually respond in the destination, which is the regime the
        # challenge panel is in; a target with no response carries no transfer information
        en_order = responsive(c, dest, genes, len(shared))
        shared = [t for t in en_order if t in set(shared)][:3000]
        if len(shared) < a.min_shared:
            continue
        perm = rng.permutation(len(shared))
        ntr = int(0.7 * len(shared))
        tr = [shared[i] for i in perm[:ntr]]
        te = [shared[i] for i in perm[ntr:]]

        Sa, Sb = c.halves(src, tr, genes)
        Xtr = ((Sa + Sb) / 2) @ U.T
        Ya, Yb = c.halves(dest, tr, genes)
        Ytr = ((Ya + Yb) / 2) @ U.T
        Sa, Sb = c.halves(src, te, genes)
        Xte = ((Sa + Sb) / 2) @ U.T
        Ate, Bte = c.halves(dest, te, genes)

        # identity baseline: the source's own direction, in full gene space
        ident_full = (Sa + Sb) / 2
        proj_full = Xte @ U
        res = {'dest': dest, 'src': src, 'n_shared': len(shared), 'n_test': len(te),
               'k': a.k, 'identity': cos_dis(ident_full, Ate, Bte),
               'identity_projected': cos_dis(proj_full, Ate, Bte)}

        # scalar: the single best global rescale (cosine is scale free, so this must tie)
        # diagonal: one gain per program -- the "programs re-weight between contexts" hypothesis
        num = (Xtr * Ytr).sum(axis=0)
        den = (Xtr * Xtr).sum(axis=0)
        d = np.divide(num, den, out=np.ones_like(num), where=den > 1e-12)
        res['diagonal'] = cos_dis((Xte * d) @ U, Ate, Bte)

        for lam in (1e-2, 1e-1, 1.0, 10.0):
            scale = lam * float(np.trace(Xtr.T @ Xtr)) / a.k
            T = fit_ridge(Xtr, Ytr, scale)
            res[f'ridge_{lam:g}'] = cos_dis((Xte @ T.T) @ U, Ate, Bte)
        rows.append(res)
        print(f'{src:24s} -> {dest:24s} n={len(te):4d}  ident {res["identity"]:.4f} '
              f'proj {res["identity_projected"]:.4f}  diag {res["diagonal"]:.4f}  '
              + '  '.join(f'ridge{l:g} {res[f"ridge_{l:g}"]:.4f}' for l in (1e-2, 1e-1, 1.0, 10.0)),
              flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    print('\n=== mean over pairs (disattenuated cosine with the held-out targets) ===')
    cols = ['identity', 'identity_projected', 'diagonal'] + [f'ridge_{l:g}' for l in (1e-2, 1e-1, 1.0, 10.0)]
    print(df[cols].mean().round(4).to_string())
    print('\nbeats identity (per pair):')
    for col in cols[1:]:
        print(f'  {col:20s} {int((df[col] > df.identity).sum())}/{len(df)}')
    out = a.out or (a.corpus / 'transfer_operator.csv')
    df.to_csv(out, index=False)
    print('\nwrote', out)


if __name__ == '__main__':
    main()
