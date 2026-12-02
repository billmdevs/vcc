"""Score a State prediction on held-out Jurkat against the pinned transfer baseline.

The comparison only means something if it is the same comparison. Our transfer scores a
noise-corrected cosine of 0.2844 on the 54 held-out Jurkat perturbations our atlas can
measure, against split-half truth from `nadig_jurkat` with each target's own gene zeroed.
This reproduces that measurement exactly, substituting State's predicted cells for the
transfer's predicted effect, so the two numbers differ only in the predictor.

Two conversions are load-bearing and easy to get silently wrong:

* State's outputs live in the training data's space -- `normalize_total` then `log1p`, which
  the subset files carry (expm1 row sums cluster at 13,200-14,200, CV 0.027-0.066). A
  pseudobulk profile is not the mean of log values, so cells are expm1'd back to a linear
  composition, summed, renormalised, and only then put on the metric's log1p(TS*p) scale.
* State predicts on the subsets' 18,080-gene axis while the atlas is on the challenge's
  18,533. The 18,077 shared genes are used, and the rest are dropped from both sides rather
  than filled, so neither side is credited for genes the other cannot express.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26.atlas import CONTROL, Screen, profile

DATA = DATA_ROOT
BASELINE = 0.2844  # transfer, same targets, same truth; see the journal


def pseudobulk(x, rows):
    """Linear-space composition of a set of log1p-normalised cells."""
    block = x[rows]
    dense = np.asarray(block.todense() if sp.issparse(block) else block, dtype=np.float64)
    linear = np.expm1(dense)
    total = linear.sum(axis=0)
    return total / max(total.sum(), 1e-12)


def main(pred_path, pert_col, control, targets_file, var_dims=None):
    names_all = pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()
    wanted = [l.strip() for l in open(targets_file) if l.strip()]

    pred = ad.read_h5ad(pred_path)
    pred_genes = pred.var_names.to_numpy().astype(str)
    if var_dims:
        # State constructs its output AnnData without `var=` (the argument is commented out
        # in `_predict.py`), so var_names come back as positional strings '0','1',.... The
        # real axis is the `gene_names` the run was built against. Matching names against
        # integers would intersect to nothing and score an empty overlap as if it were a
        # result, so the axis is taken from the run's own var_dims and checked for length.
        import pickle
        names = np.asarray(pickle.load(open(var_dims, 'rb'))['gene_names']).astype(str)
        if names.size != pred.n_vars:
            raise SystemExit(f'var_dims lists {names.size} genes, prediction has {pred.n_vars}')
        pred_genes = names
    labels = pred.obs[pert_col].astype(str).to_numpy()
    x = sp.csr_matrix(pred.X) if not sp.issparse(pred.X) else pred.X

    shared = [g for g in names_all if g in set(pred_genes)]
    into_chal = {g: i for i, g in enumerate(names_all)}
    into_pred = {g: i for i, g in enumerate(pred_genes)}
    chal_cols = np.array([into_chal[g] for g in shared])
    pred_cols = np.array([into_pred[g] for g in shared])

    held = Screen.load('nadig_jurkat')
    targets = [t for t in wanted
               if held.cells.get(t, 0) >= 50 and (labels == t).sum() >= 5]
    if len(targets) < 10:
        raise SystemExit(f'only {len(targets)} comparable targets')
    control_rows = np.flatnonzero(labels == control)
    if control_rows.size < 10:
        raise SystemExit(f'only {control_rows.size} control cells labelled {control!r}')

    # Prediction, on the metric's scale, restricted to the shared axis.
    base = pseudobulk(x, control_rows)[pred_cols]
    base = base / base.sum()
    rows = []
    for t in targets:
        q = pseudobulk(x, np.flatnonzero(labels == t))[pred_cols]
        rows.append(q / max(q.sum(), 1e-12))
    q = np.stack(rows)
    predicted = np.log1p(5e4 * q) - np.log1p(5e4 * base)[None, :]

    # Truth: the same split-half effects the baseline was measured against.
    genes = chal_cols
    s = held.halves(targets, genes)
    c = held.control_halves(genes)
    a = profile(s[0]) - profile(c[0])[None, :]
    b = profile(s[1]) - profile(c[1])[None, :]
    column = {g: i for i, g in enumerate(np.asarray(shared))}
    for i, t in enumerate(targets):
        if t in column:
            a[i, column[t]] = b[i, column[t]] = predicted[i, column[t]] = 0.0

    energy = float((a * b).sum())
    norm = float((predicted * predicted).sum())
    inner = 0.5 * float((predicted * a).sum() + (predicted * b).sum())
    cosine = inner / np.sqrt(max(norm, 1e-12) * max(energy, 1e-12))
    mse = 1.0 - cosine ** 2
    print(f'held-out Jurkat: {len(targets)} comparable perturbations, {len(shared)} shared genes')
    print(f'  State    cosine {cosine:7.4f}   mse at best scale {mse:.4f}   '
          f'scaled {min(max((0.989 - mse) / 0.953, 0.0), 1.0):+.4f}')
    print(f'  transfer cosine {BASELINE:7.4f}   mse at best scale {1 - BASELINE ** 2:.4f}   '
          f'scaled {min(max((0.989 - (1 - BASELINE ** 2)) / 0.953, 0.0), 1.0):+.4f}')
    verdict = 'BEATS transfer' if cosine > BASELINE else 'does NOT beat transfer'
    print(f'\n  => State {verdict} on the same held-out cell type.')
    print('     Note this set is essential-gene and shares no target with the challenge '
          'panel, so it bounds what State could give on A/B/C rather than forecasting it.')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('pred', help='State prediction .h5ad for held-out jurkat')
    p.add_argument('--pert-col', default='target_gene')
    p.add_argument('--control', default='non-targeting')
    p.add_argument('--targets', default=str(DATA / 'campaign/20260912/state/heldout_jurkat_perts.txt'))
    p.add_argument('--var-dims', default=None,
                   help="Run's var_dims.pkl, whose gene_names give the prediction's true "
                        'gene axis when State writes positional var_names.')
    a = p.parse_args()
    main(a.pred, a.pert_col, a.control, a.targets, a.var_dims)
