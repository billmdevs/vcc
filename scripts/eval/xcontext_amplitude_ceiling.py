"""How much mse is sitting in PER-TARGET AMPLITUDE, the one lever that cannot cost pds?

pds compares cosines, so multiplying a target's predicted response by a positive scalar leaves it
exactly unchanged. Any mse available from "which targets respond strongly in this context" is
therefore free. cqawesome's one public hint is exactly this -- "calibration and probing of the
cell line perturbation response depth ... whether they are a strong responder or weak responder".

Estimator, identical for every arm so they are comparable, and unbiased as long as the prediction
does not depend on half B:

    mse_hat = ( sum ||p||^2 - 2 sum <p, B> + sum <A, B> ) / sum <A, B>

Any free global scale is fitted on half A and scored on half B, so the oracle arm -- which takes
its per-target amplitude from half A -- is honestly scored rather than reading its own answer.
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse

import numpy as np

from xcontext_gate import ANCH_MSE, Corpus, unit
from xcontext_rank_ceiling import responsive

BETAS = (0.0, 0.25, 0.5, 0.75, 1.0)


def mse_hat(pred, A, B):
    den = float(np.einsum('ij,ij->i', A, B).sum())
    own = float(np.einsum('ij,ij->i', pred, pred).sum())
    cross = float(np.einsum('ij,ij->i', pred, B).sum())
    return (own - 2 * cross + den) / den


def best_scale(pred, A):
    """Global scale that minimises the squared error against half A."""
    own = float(np.einsum('ij,ij->i', pred, pred).sum())
    return float(np.einsum('ij,ij->i', pred, A).sum()) / max(own, 1e-12)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--n-eval', type=int, default=300)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    c = Corpus(a.corpus)
    rows = []

    for dest in c.screens:
        genes = np.flatnonzero(c.mask(dest))
        tg = responsive(c, dest, genes, a.n_eval)
        if len(tg) < 50:
            continue
        srcs = c.allowed_sources(dest)
        if len(srcs) < 3:
            continue
        fused = np.zeros((len(tg), len(genes)))
        cov = np.zeros(len(tg))
        agree = np.zeros(len(tg))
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
                    fused[i] += unit(M[j]); cov[i] += 1
        keep = cov > 0
        fused[keep] /= cov[keep, None]
        A, B = c.halves(dest, tg, genes)
        e = np.einsum('ij,ij->i', A, B)
        ok = keep & (e > 0)
        if ok.sum() < 25:
            continue
        A, B, fused = A[ok], B[ok], fused[ok]
        direction = unit(fused)
        fnorm = np.linalg.norm(fused, axis=1)

        row = {'dest': dest, 'n': int(ok.sum())}
        for b in BETAS:
            amp = fnorm ** b if b else np.ones_like(fnorm)
            P = direction * amp[:, None]
            P = P * best_scale(P, A)
            row[f'beta{b:g}'] = mse_hat(P, A, B)
        # oracle: the per-target amplitude read off half A, directions untouched
        oamp = np.maximum(np.einsum('ij,ij->i', A, direction), 0.0)
        P = direction * oamp[:, None]
        row['oracle_amp'] = mse_hat(P * best_scale(P, A), A, B)
        # how well does the production amplitude rank the oracle's?
        from scipy.stats import spearmanr
        row['spearman_beta0.5_vs_oracle'] = float(spearmanr(fnorm ** 0.5, oamp).statistic)
        rows.append(row)
        print(f'{dest:26s} n={row["n"]:4d} ' +
              '  '.join(f'b{b:g} {row[f"beta{b:g}"]:.4f}' for b in BETAS) +
              f'  ORACLE {row["oracle_amp"]:.4f}  rho {row["spearman_beta0.5_vs_oracle"]:+.3f}', flush=True)

    import pandas as pd
    df = pd.DataFrame(rows)
    print('\n=== mean over held-out contexts (mse_hat, lower better) ===')
    print(f'{"arm":>14s} {"mse_hat":>9s} {"scaled":>9s} {"vs best beta":>13s}')
    cols = [f'beta{b:g}' for b in BETAS] + ['oracle_amp']
    means = {k: df[k].mean() for k in cols}
    bestb = min((f'beta{b:g}' for b in BETAS), key=lambda k: means[k])
    for k in cols:
        sc = (ANCH_MSE[0] - means[k]) / (ANCH_MSE[0] - ANCH_MSE[1])
        d = (means[bestb] - means[k]) / (ANCH_MSE[0] - ANCH_MSE[1])
        print(f'{k:>14s} {means[k]:9.4f} {sc:9.4f} {d:+13.4f}')
    print(f'\nbest fixed beta = {bestb} (production ships beta 0.5)')
    print(f'mean Spearman(production amplitude, oracle amplitude) = '
          f'{df["spearman_beta0.5_vs_oracle"].mean():+.3f}')
    out = a.out or (a.corpus / 'amplitude_ceiling.csv')
    df.to_csv(out, index=False)
    print('wrote', out)


if __name__ == '__main__':
    main()
