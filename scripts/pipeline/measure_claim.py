"""Pred-side claim and spread of a built prediction, per context, against the reference cap estimated from control cells.

claim_pred = sum_p w_p * jk_pred_p (our cells' delete-one jackknife, in score units); the scorer caps each row at the real
jackknife, estimated here as the mean jackknife of random 400-cell control groups (the real panel has 400 cells per target;
validated on H1, 0.0796 vs 0.0809). B = across-perturbation centred spread of our pseudobulk means (own target columns
excluded). The mse member is linear in the pooled amplitude while B <= claim_capped and quadratic past it (the cliff), so a
build is calibrated to B / claim_capped ~ 0.92 per context (`--target`), and the per-context bulk alpha that would reach it
is reported as alpha_next = alpha * sqrt(target / measured) (B scales with alpha^2; the claim barely moves).

    python scripts/pipeline/measure_claim.py <prediction.h5ad> <out.json> [--alpha A:1.24,B:1.28,C:1.29] [--target 0.92]
"""
from pathlib import Path
import argparse
import json

import anndata as ad
import numpy as np
import scipy.sparse as sp

from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from cell_eval2.moments import jackknife_correction
from cell_eval2.prep import pseudobulk_bulk_lognorm_with_moments
from vcc26 import challenge

TS = 5e4


def main():
    p = argparse.ArgumentParser()
    p.add_argument('prediction', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--alpha', default='', help='current per-context bulk alpha, e.g. A:1.24,B:1.28,C:1.29')
    p.add_argument('--target', type=float, default=0.92)
    a = p.parse_args()
    alpha = {k: float(v) for k, v in (x.split(':') for x in a.alpha.split(',') if x)}
    pred = ad.read_h5ad(a.prediction, backed='r')
    ctx_col = pred.obs['context'].astype(str).to_numpy()
    out = {}
    for ctx in challenge.contexts():
        rows = np.flatnonzero(ctx_col == ctx)
        sub = pred[rows].to_memory()
        perts, means, mom = pseudobulk_bulk_lognorm_with_moments(sub, 'target_gene', bulk_target_sum=TS)
        perts = np.asarray(perts).astype(str)
        genes = np.asarray(sub.var_names).astype(str)
        gi = {g: i for i, g in enumerate(genes)}
        cols = {k: gi[t] for k, t in enumerate(perts) if t in gi}
        w = _row_weights(len(perts), len(genes), cols)
        jk = np.asarray(mom.jk, dtype=np.float64)
        B = _across_pert_budget(np.asarray(means, dtype=np.float64), cols, w)
        counts = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X, dtype=np.float64)
        rng = np.random.default_rng(7)
        g = 40
        sel = np.concatenate([rng.choice(counts.shape[0], 400, replace=False) for _ in range(g)])
        cap = float(np.mean(jackknife_correction(counts[sel], np.repeat(np.arange(g), 400), g, TS)))
        claim_capped = float((w * np.minimum(jk, cap)).sum())
        rec = dict(B=float(B), claim_pred=float((w * jk).sum()), claim_capped=claim_capped,
                   ref_cap_sum=float((w * cap).sum()), B_over_claim=float(B) / claim_capped,
                   claim_over_cap=claim_capped / float((w * cap).sum()), jk_pred_median=float(np.median(jk)),
                   jk_ref_mean=cap)
        if ctx in alpha:
            rec['alpha'] = alpha[ctx]
            rec['alpha_next'] = alpha[ctx] * float(np.sqrt(a.target / rec['B_over_claim']))
        out[ctx] = rec
        print(ctx, json.dumps({k: round(v, 5) for k, v in rec.items()}), flush=True)
        del sub, counts
    a.out.write_text(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
