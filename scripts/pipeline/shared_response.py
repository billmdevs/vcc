"""How much of a context's true response energy is the SHARED response?

`expr_mse_unbiased_capped_norm` is `E||delta_hat - delta||^2 / E||delta||^2` with both sides
noise-corrected, and the catalog states its fixed point plainly: 1.0 = predicting the control.
Submitting the context's mean response for every perturbation therefore reads `1 - f` with

    f = ||mean_p delta_p||^2 / E_p ||delta_p||^2

so f is the single number that says whether the member is reachable without per-perturbation
accuracy. Everything is estimated across the atlas's independent split halves, so sampling
noise cancels in expectation instead of inflating the denominator: <x_a, x_b> is unbiased for
||x_true||^2 while ||x_a||^2 is not. The perturbation's own gene is dropped, as the metric does
-- it is the largest mover in most perturbations and is pure per-perturbation signal, so keeping
it would deflate f exactly where the answer matters.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse, csv, json

import numpy as np
import scipy.sparse as sp

ATLAS = DATA_ROOT / 'atlas'
TS = 5e4


def bulk(counts):
    """cell-eval2's pseudobulk: summed counts -> normalize to TS -> log1p."""
    total = counts.sum(axis=-1, keepdims=True)
    return np.log1p(TS * counts / np.maximum(total, 1e-9))


def load(name, genes, min_cells=25):
    root = ATLAS / name
    sums = np.load(root / 'sums.npy', mmap_mode='r')
    rows = list(csv.DictReader((root / 'targets.csv').open()))
    controls = sp.load_npz(root / 'controls.npz')
    keep = [i for i, r in enumerate(rows)
            if float(r.get('cells_a', 0)) >= min_cells and float(r.get('cells_b', 0)) >= min_cells]
    targets = [rows[i]['target'] for i in keep]
    index = {g: j for j, g in enumerate(genes)}
    own = np.array([index.get(t, -1) for t in targets])
    # control split halves: independent cells, so their noise does not correlate across halves
    n = controls.shape[0]
    rng = np.random.default_rng(0)
    order = rng.permutation(n)
    ca = np.asarray(controls[order[: n // 2]].sum(axis=0)).ravel()
    cb = np.asarray(controls[order[n // 2:]].sum(axis=0)).ravel()
    return np.asarray(sums[0][keep], dtype=np.float64), np.asarray(sums[1][keep], dtype=np.float64), ca, cb, targets, own


def analyse(name, genes, min_cells=25):
    sa, sb, ca, cb, targets, own = load(name, genes, min_cells)
    da = bulk(sa) - bulk(ca)[None, :]
    db = bulk(sb) - bulk(cb)[None, :]
    # drop each perturbation's own gene from both halves, exactly as the metric does
    have = own >= 0
    ra, rb = np.arange(len(own))[have], own[have]
    da[ra, rb] = 0.0
    db[ra, rb] = 0.0
    # unbiased true energies via the cross term between independent halves
    per = np.einsum('pg,pg->p', da, db)
    S = per.mean()
    mean_a, mean_b = da.mean(axis=0), db.mean(axis=0)
    M = float(mean_a @ mean_b)
    f = M / S
    # cosine of the shared response with each perturbation's true response
    return {'screen': name, 'targets': len(targets), 'own_dropped': int(have.sum()),
            'E_true_energy': float(S), 'shared_energy': M, 'f': float(f),
            'raw_mse_if_shared_predicted': float(1 - f),
            'frac_perts_positive_cross': float((per > 0).mean()),
            'mean_a': mean_a, 'mean_b': mean_b}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('screens', nargs='+')
    p.add_argument('--min-cells', type=int, default=25)
    a = p.parse_args()
    genes = [r[0] for r in csv.reader(open(DATA_ROOT / 'challenge2026/gene_names.csv'))]
    if genes and genes[0].lower() in ('gene', 'gene_name', 'gene_names'):
        genes = genes[1:]
    print(f'{len(genes)} genes on the scored axis')
    out = []
    for s in a.screens:
        r = analyse(s, genes, a.min_cells)
        out.append(r)
        print(f"\n{r['screen']}: {r['targets']} targets (own gene dropped for {r['own_dropped']})")
        print(f"  E||delta_p||^2 (true)     {r['E_true_energy']:12.4f}")
        print(f"  ||shared||^2   (true)     {r['shared_energy']:12.4f}")
        print(f"  f = shared / total        {r['f']:12.4f}")
        print(f"  => raw mse if we predicted the shared response exactly: {r['raw_mse_if_shared_predicted']:.4f}")
    if len(out) > 1:
        print('\n=== does the shared response TRANSFER across contexts? (cosine of mean_a vs mean_b) ===')
        print(f'{"":26s}' + ' '.join(f'{r["screen"][:14]:>15s}' for r in out))
        for i, x in enumerate(out):
            cells = []
            for j, y in enumerate(out):
                u, v = x['mean_a'], y['mean_b']
                cells.append(f'{float(u @ v / (np.linalg.norm(u) * np.linalg.norm(v))):15.4f}')
            print(f'{x["screen"][:26]:26s}' + ' '.join(cells))
