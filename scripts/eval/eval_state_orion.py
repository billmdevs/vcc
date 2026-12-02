"""Score a State prediction on held-out HEK293T against the pinned transfer baseline.

The comparison only means something if it is the same comparison. Transfer scores a
noise-corrected cosine of 0.0870 predicting held-out `orion_hek293t` from `orion_hct116`,
on the 214 challenge-panel targets present in every source at >=50 cells, with each
target's own gene zeroed. That was the best of every transfer variant measured on this
pair: plain mean of five sources 0.0740, inverse-variance pooling 0.0570, per-target
reliability selection 0.0439. This reproduces that measurement exactly, substituting
State's predicted cells for the transfer's predicted effect, so the two numbers differ
only in the predictor.

Two conversions are load-bearing and easy to get silently wrong, both learned the hard way
on the Jurkat version of this script:

* State writes cells by default but pseudobulk under `--pseudobulk`; our truth pipeline does
  its own expm1 -> sum -> renormalise, so feeding it pseudobulk would double-aggregate.
* State builds its output AnnData with `var=` commented out, so `var_names` come back as
  '0','1','2',.... Matching those against gene symbols intersects to nothing and would score
  an empty overlap as if it were a result. Pass `--var-dims` and the axis is taken from the
  run's own `var_dims.pkl`, with its length checked against `n_vars`.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26.atlas import Screen, profile

DATA = DATA_ROOT
BASELINE = 0.0870  # HCT116 -> held-out HEK293T, best transfer variant; see the journal
CONTROL = 'Non-Targeting'


def pseudobulk(x, rows):
    """Linear-space composition of a set of cells."""
    block = x[rows]
    dense = np.asarray(block.todense() if sp.issparse(block) else block, dtype=np.float64)
    total = dense.sum(axis=0)
    return total / max(total.sum(), 1e-12)


def main(pred_path, pert_col, control, var_dims):
    axis = pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()
    panel = sorted(set(pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str)))

    pred = ad.read_h5ad(pred_path)
    pred_genes = pred.var_names.to_numpy().astype(str)
    if var_dims:
        import pickle
        names = np.asarray(pickle.load(open(var_dims, 'rb'))['gene_names']).astype(str)
        if names.size != pred.n_vars:
            raise SystemExit(f'var_dims lists {names.size} genes, prediction has {pred.n_vars}')
        pred_genes = names
    labels = pred.obs[pert_col].astype(str).to_numpy()
    x = sp.csr_matrix(pred.X) if not sp.issparse(pred.X) else pred.X

    held = Screen.load('orion_hek293t')
    src = Screen.load('orion_hct116')
    targets = [t for t in panel
               if held.cells.get(t, 0) >= 50 and src.cells.get(t, 0) >= 50
               and (labels == t).sum() >= 5]
    if len(targets) < 10:
        raise SystemExit(f'only {len(targets)} comparable targets')
    control_rows = np.flatnonzero(labels == control)
    if control_rows.size < 10:
        raise SystemExit(f'only {control_rows.size} control cells labelled {control!r}')

    shared = [g for g in axis if g in set(pred_genes)]
    into_axis = {g: i for i, g in enumerate(axis)}
    into_pred = {g: i for i, g in enumerate(pred_genes)}
    axis_cols = np.array([into_axis[g] for g in shared])
    pred_cols = np.array([into_pred[g] for g in shared])

    base = pseudobulk(x, control_rows)[pred_cols]
    base = base / max(base.sum(), 1e-12)
    rows = []
    for t in targets:
        q = pseudobulk(x, np.flatnonzero(labels == t))[pred_cols]
        rows.append(q / max(q.sum(), 1e-12))
    q = np.stack(rows)
    predicted = np.log1p(5e4 * q) - np.log1p(5e4 * base)[None, :]

    s = held.halves(targets, axis_cols)
    c = held.control_halves(axis_cols)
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

    # The transfer bar is recomputed HERE, on exactly the targets being scored, rather than
    # read from a constant. The remembered 0.0870 was measured on the 214 targets present in
    # all five sources; this script selects on held>=50 and src>=50 (260), and the >=5-cell
    # filter against State's own output shrinks it again. A bar measured on a different
    # target set is not a bar. `mean of the two halves` is the same estimator that won the
    # four-way comparison on this pair (plain mean of five 0.0740, inverse-variance 0.0570,
    # reliability selection 0.0439).
    ss = src.halves(targets, axis_cols)
    cs = src.control_halves(axis_cols)
    transfer = 0.5 * ((profile(ss[0]) - profile(cs[0])[None, :])
                      + (profile(ss[1]) - profile(cs[1])[None, :]))
    for i, t in enumerate(targets):
        if t in column:
            transfer[i, column[t]] = 0.0
    t_inner = 0.5 * float((transfer * a).sum() + (transfer * b).sum())
    baseline = t_inner / np.sqrt(max(float((transfer * transfer).sum()), 1e-12)
                                * max(energy, 1e-12))

    print(f'held-out HEK293T: {len(targets)} challenge-panel targets, {len(shared)} shared genes')
    print(f'  State    noise-corrected cosine {cosine:7.4f}')
    print(f'  transfer noise-corrected cosine {baseline:7.4f}   (recomputed on these targets; '
          f'remembered value {BASELINE:.4f} on 214)')
    verdict = 'BEATS transfer' if cosine > baseline else 'does NOT beat transfer'
    print(f'\n  => State {verdict} on the held-out cell type.')
    print(f'     0.2927 needs ~0.216 on the challenge contexts; cross-lineage transfer '
          f'tops out at 0.139 anywhere in the atlas.')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('pred', help='State prediction .h5ad for held-out hek293t')
    p.add_argument('--pert-col', default='target_gene')
    p.add_argument('--control', default=CONTROL)
    p.add_argument('--var-dims', default=None,
                   help="Run's var_dims.pkl, whose gene_names give the prediction's true axis")
    a = p.parse_args()
    main(a.pred, a.pert_col, a.control, a.var_dims)
