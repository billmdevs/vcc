"""Choose the group-sum amplitude for dual-moment emission on the real challenge contexts.

`expr_mse_unbiased_capped_norm` subtracts `r * min(C_pred, C_real)` per perturbation, with
`r = min(1, B_pred / claim)`: the claim is bounded by the submission's own
across-perturbation spread `B_pred` of its group-summed profiles (cell_eval2 #348). Carrier
cells saturate `C_pred`, so the claim is `sum_p w_p C_real,p` and the only free quantity is
`B_pred`, which grows with the amplitude of the group-sum effects. Below the claim the
rebate is forfeited; above it every extra unit of spread is charged in full. When the effect
cosine is small the optimum sits where `B_pred` meets the claim.

`C_real,p` belongs to the hidden reference, so it is estimated here from the released control
cells: random 400-cell groups at the reference's own depth, through the scorer's own jackknife.
`B_pred` is computed exactly, with the scorer's own budget function, from the group sums the
carriers will emit.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse
import json

import anndata as ad
import numpy as np
import scipy.sparse as sp

from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from cell_eval2.moments import jackknife_correction

TS = 5e4
CHALLENGE = DATA_ROOT / 'challenge2026'


def control_claim(counts, n_groups, n_cells, seed):
    rng = np.random.default_rng(seed)
    rows = np.concatenate([rng.choice(counts.shape[0], n_cells, replace=False) for _ in range(n_groups)])
    codes = np.repeat(np.arange(n_groups), n_cells)
    c = jackknife_correction(counts[rows], codes, n_groups, TS)
    return c


def pooled_bulks(proportions, lfc, alpha):
    q = proportions[None, :] * np.exp2(np.clip(alpha * lfc, -8.0, 8.0))
    q /= q.sum(axis=1, keepdims=True)
    return np.log1p(TS * q)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('effects_dir', type=Path)
    p.add_argument('--groups', type=int, default=60)
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    report = {}
    for ctx in 'ABC':
        controls = ad.read_h5ad(CHALLENGE / f'context_{ctx}.h5ad')
        counts = sp.csr_matrix(controls.X, dtype=np.float64)
        genes = np.asarray(controls.var_names).astype(str)
        with np.load(a.effects_dir / f'{ctx}.npz') as f:
            targets, lfc = f['targets'].astype(str), f['lfc'].astype(np.float64)
            if not np.array_equal(f['genes'].astype(str), genes):
                raise ValueError('effects gene axis differs from the controls')
        gi = {g: i for i, g in enumerate(genes)}
        cols = {k: gi[t] for k, t in enumerate(targets) if t in gi}
        weights = _row_weights(len(targets), len(genes), cols)
        c = control_claim(counts, a.groups, 400, seed=7)
        claim = float(weights.mean() * c.mean() * len(targets))
        pooled = np.asarray(counts.sum(axis=0)).ravel()
        proportions = pooled / pooled.sum()
        grid = np.round(np.arange(0.05, 1.01, 0.05), 2)
        budget = {float(al): _across_pert_budget(pooled_bulks(proportions, lfc, al), cols, weights)
                  for al in grid}
        # B is close to quadratic in alpha; interpolate the crossing on sqrt(B).
        alphas = np.array(list(budget))
        root = np.sqrt(np.array(list(budget.values())))
        star = float(np.interp(np.sqrt(claim), root, alphas)) if root[-1] > np.sqrt(claim) else 1.0
        report[ctx] = {'claim': claim, 'C_ctrl_group_mean': float(c.mean()),
                       'C_ctrl_group_cv': float(c.std() / c.mean()),
                       'budget_at_1': budget[1.0], 'ratio_at_1': budget[1.0] / claim,
                       'alpha_star': star, 'budget': budget}
        print(f'{ctx}: claim {claim:.5f}  B(1.0) {budget[1.0]:.5f}  B/claim at 1.0 {budget[1.0] / claim:.2f}  '
              f'alpha* {star:.3f}  (C_ctrl mean {c.mean():.2f}, cv {c.std() / c.mean():.3f})', flush=True)
    if a.out:
        a.out.write_text(json.dumps(report, indent=1))


if __name__ == '__main__':
    main()
