"""Measure build-side B/claim for selected challenge contexts only.

This is the same calculation as measure_claim.py, scoped for disk-efficient
single-context calibration. It never changes the protected S8c process.
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from cell_eval2.moments import jackknife_correction
from cell_eval2.prep import pseudobulk_bulk_lognorm_with_moments
from vcc26 import challenge


TS = 5e4


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("prediction", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--contexts", default="A")
    parser.add_argument("--alpha", default="")
    parser.add_argument("--target", type=float, default=0.92)
    args = parser.parse_args()
    alpha = {key: float(value) for key, value in
             (item.split(":") for item in args.alpha.split(",") if item)}
    allowed = set(challenge.contexts())
    contexts = [context for context in args.contexts if context in allowed]
    if not contexts:
        raise ValueError("No active contexts selected")

    prediction = ad.read_h5ad(args.prediction, backed="r")
    context_column = prediction.obs["context"].astype(str).to_numpy()
    output = {}
    try:
        for context in contexts:
            rows = np.flatnonzero(context_column == context)
            if not len(rows):
                raise ValueError(f"Prediction contains no {context} cells")
            subset = prediction[rows].to_memory()
            perts, means, moments = pseudobulk_bulk_lognorm_with_moments(
                subset, "target_gene", bulk_target_sum=TS
            )
            perts = np.asarray(perts).astype(str)
            genes = np.asarray(subset.var_names).astype(str)
            gene_position = {gene: index for index, gene in enumerate(genes)}
            excluded = {index: gene_position[target] for index, target in enumerate(perts)
                        if target in gene_position}
            weights = _row_weights(len(perts), len(genes), excluded)
            jackknife = np.asarray(moments.jk, dtype=np.float64)
            budget = _across_pert_budget(np.asarray(means, dtype=np.float64),
                                         excluded, weights)
            controls = sp.csr_matrix(
                ad.read_h5ad(challenge.CHALLENGE / f"context_{context}.h5ad").X,
                dtype=np.float64
            )
            rng = np.random.default_rng(7)
            groups = 40
            selected = np.concatenate([
                rng.choice(controls.shape[0], 400, replace=False)
                for _ in range(groups)
            ])
            cap = float(np.mean(jackknife_correction(
                controls[selected], np.repeat(np.arange(groups), 400), groups, TS
            )))
            claim_capped = float((weights * np.minimum(jackknife, cap)).sum())
            record = {
                "B": float(budget),
                "claim_pred": float((weights * jackknife).sum()),
                "claim_capped": claim_capped,
                "ref_cap_sum": float((weights * cap).sum()),
                "B_over_claim": float(budget) / claim_capped,
                "claim_over_cap": claim_capped / float((weights * cap).sum()),
                "jk_pred_median": float(np.median(jackknife)),
                "jk_ref_mean": cap,
            }
            if context in alpha:
                record["alpha"] = alpha[context]
                record["alpha_next"] = (
                    alpha[context] * float(np.sqrt(args.target / record["B_over_claim"]))
                )
            output[context] = record
            print(context, json.dumps({key: round(value, 5)
                                       for key, value in record.items()}), flush=True)
            del subset, controls
    finally:
        prediction.file.close()
    args.out.write_text(json.dumps(output, indent=1) + "\n")


if __name__ == "__main__":
    main()
