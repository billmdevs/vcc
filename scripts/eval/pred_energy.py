"""How big is the response we actually submit, against how big real responses are?

`expr_mse_unbiased_capped_norm` is `E||dhat - d||^2 / E||d||^2` with 1.0 = predicting the
control, so under a global scale it is `1 + a^2 K - 2 a J` with `K = E||dhat||^2 / E||d||^2`.
K is therefore measurable WITHOUT truth: our own predicted response energy, divided by the
response energy real screens show. That fixes how far off the shipped scale is, which is the
one thing a global rescale can fix and the campaign has never measured on the real contexts.

Everything is in the metric's own space -- summed counts, normalized to TS=5e4, log1p -- with
each perturbation's own gene dropped, exactly as the metric drops it.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse, csv

import anndata as ad
import numpy as np
import scipy.sparse as sp

TS = 5e4
DATA = DATA_ROOT


def bulk(counts):
    total = counts.sum(axis=-1, keepdims=True)
    return np.log1p(TS * counts / np.maximum(total, 1e-9))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--effects', default=str(DATA / 'submissions/20260912_deseq_confident/effects'))
    p.add_argument('--alphas', default='0.1,0.2,0.3,0.4,0.5,0.7,0.9,1.0')
    a = p.parse_args()
    alphas = [float(x) for x in a.alphas.split(',')]
    print(f'{"ctx":4s} {"targets":>7s} {"alpha":>6s} {"E||dhat||^2":>12s}   K at D=6 / D=11 / D=14')
    for ctx in 'ABC':
        h = ad.read_h5ad(DATA / f'challenge2026/context_{ctx}.h5ad')
        X = sp.csr_matrix(h.X)
        pooled = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
        proportions = pooled / pooled.sum()
        b_ctrl = bulk(pooled)
        with np.load(Path(a.effects) / f'{ctx}.npz', allow_pickle=True) as f:
            targets = f['targets'].astype(str)
            genes = f['genes'].astype(str)
            lfc = f['lfc'].astype(np.float64)
        index = {g: j for j, g in enumerate(genes)}
        own = np.array([index.get(t, -1) for t in targets])
        for alpha in alphas:
            q = proportions[None, :] * np.exp2(np.clip(lfc * alpha, -8, 8))
            q = q / q.sum(axis=1, keepdims=True)
            d = bulk(q * 1.0) - b_ctrl[None, :]
            have = own >= 0
            d[np.arange(len(own))[have], own[have]] = 0.0
            e = float((d ** 2).sum(axis=1).mean())
            print(f'{ctx:4s} {len(targets):7d} {alpha:6.2f} {e:12.4f}   '
                  f'{e/6:6.2f} / {e/11:6.2f} / {e/14:6.2f}')
        print()
