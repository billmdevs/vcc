"""Decompose rule-3 aggregate MSE from actual emitted cells.

The rule-3 value is computed with the same private primitives as the pinned
cell-eval2 scorer: bulk_lognorm pseudobulks, delete-one jackknives, per-row
reference caps, the whole-panel centred-spread budget, target-gene exclusion,
and ratio-of-sums aggregation.  Additional columns are diagnostics only.
"""
from __future__ import annotations

from pathlib import Path
import argparse
import csv
import json

import anndata as ad
import numpy as np

from cell_eval2.cache import _load_npz_moments
from cell_eval2.metrics.delta import (
    PRED_TRACE_CAP_K,
    _across_pert_budget,
    _aligned_pair,
    _exclusion_cols,
    _row_weights,
    mse_unbiased_capped,
)
from cell_eval2.prep import pseudobulk_bulk_lognorm_with_moments


def _drop_coordinates(values: np.ndarray, a: np.ndarray, b: np.ndarray,
                      cols: dict[int, int]) -> tuple[np.ndarray, np.ndarray]:
    out = np.asarray(values, dtype=np.float64).copy()
    n_row = np.full(out.size, a.shape[1], dtype=np.float64)
    for row, col in cols.items():
        out[row] -= (a[row, col] - b[row, col]) ** 2
        n_row[row] -= 1.0
    return out, n_row


def diagnose(pred_path: Path, real_path: Path, real_cache: Path | None,
             pert_col: str, control: str, target_sum: float) -> dict:
    pred = ad.read_h5ad(pred_path)
    genes = pred.var_names.astype(str).to_numpy()
    pred_bulk, pred_mom = pseudobulk_bulk_lognorm_with_moments(
        pred, pert_col, bulk_target_sum=target_sum)
    del pred

    if real_cache is not None:
        real_bulk, real_mom = _load_npz_moments(str(real_cache))
    else:
        real = ad.read_h5ad(real_path)
        if not np.array_equal(real.var_names.astype(str), genes):
            raise ValueError("prediction and reference gene axes differ")
        real_bulk, real_mom = pseudobulk_bulk_lognorm_with_moments(
            real, pert_col, bulk_target_sum=target_sum)
        del real
    if real_bulk[1].shape[1] != len(genes):
        raise ValueError("cached reference moments have the wrong gene dimension")

    got = _aligned_pair(pred_bulk, real_bulk, pred_mom, real_mom, "diagnostic", control,
                        "mse_correction_diagnostic", comparator="bulk_lognorm")
    if got is None:
        raise ValueError("prediction and reference have no aligned perturbations")
    keep, rows, pred_means, real_means, pred_tn, real_tn, real_index, pred_perts = got
    pred_sel = pred_means[keep]
    real_sel = real_means[rows]
    labels = [str(pred_perts[i]) for i in keep]
    excl = _exclusion_cols(labels, genes, target_gene_map=None,
                           gate_labels=[p for p in real_index if p != control],
                           who="mse_correction_diagnostic", n_genes=len(genes))
    row_w = _row_weights(len(keep), len(genes), excl)

    plugin = np.einsum("ij,ij->i", pred_sel - real_sel, pred_sel - real_sel)
    plugin, n_row = _drop_coordinates(plugin, pred_sel, real_sel, excl)
    pred_raw = pred_tn[keep]
    real_corr = real_tn[rows]
    pred_cap = np.minimum(pred_raw, PRED_TRACE_CAP_K * real_corr)
    claim = float(np.dot(row_w, pred_cap))
    budget_pred = _across_pert_budget(pred_sel, excl, row_w)
    rho = min(1.0, budget_pred / claim) if claim > 0 else 1.0

    real_labels = [str(p) for p in real_bulk[0]]
    ci = real_index[control]
    ctrl = np.broadcast_to(real_means[ci], real_sel.shape)
    den_plugin = np.einsum("ij,ij->i", real_sel - ctrl, real_sel - ctrl)
    den_plugin, den_n_row = _drop_coordinates(den_plugin, real_sel, ctrl, excl)
    if not np.array_equal(n_row, den_n_row):
        raise AssertionError("numerator and denominator gene counts differ")
    den = (den_plugin - real_corr - real_tn[ci]) / n_row
    den_sum = float(den.sum())
    den_plugin_sum = float((den_plugin / n_row).sum())
    if den_sum == 0:
        raise ValueError("reference denominator is zero")

    budget_real = _across_pert_budget(real_sel, excl, row_w)
    rho_real_shadow = min(1.0, budget_pred / claim, budget_real / claim) if claim > 0 else 1.0

    def ratio(pred_credit: np.ndarray, include_real_credit: bool = True,
              denominator: float = den_sum) -> float:
        numerator = plugin - pred_credit
        if include_real_credit:
            numerator = numerator - real_corr
        return float((numerator / n_row).sum() / denominator)

    rule3_rows = mse_unbiased_capped(
        comparator="bulk_lognorm", pred_bulk=pred_bulk, real_bulk=real_bulk,
        pred_moments=pred_mom, real_moments=real_mom, driver="diagnostic",
        control=control, genes=genes, pred_bulk_full=pred_bulk)
    rule3_public = float(sum(rule3_rows.values()) / den_sum)
    variants = {
        "rule3": ratio(rho * pred_cap),
        "rule3_public_helper": rule3_public,
        "no_prediction_credit": ratio(np.zeros_like(pred_cap)),
        "row_cap_only": ratio(pred_cap),
        "uncapped_prediction_credit": ratio(pred_raw),
        "pred_and_reference_spread_cap_shadow": ratio(rho_real_shadow * pred_cap),
        "fully_plugin_ratio": ratio(np.zeros_like(pred_cap), include_real_credit=False,
                                    denominator=den_plugin_sum),
    }
    return {
        "prediction": str(pred_path),
        "reference": str(real_path),
        "real_cache": None if real_cache is None else str(real_cache),
        "cell_eval2_rule": 3,
        "comparator": "bulk_lognorm",
        "bulk_target_sum": target_sum,
        "n_perturbations": len(keep),
        "n_genes": len(genes),
        "claim_after_row_cap": claim,
        "prediction_spread_budget": budget_pred,
        "reference_spread_budget_shadow": budget_real,
        "budget_over_claim": budget_pred / claim if claim > 0 else None,
        "rule3_rho": rho,
        "reference_shadow_rho": rho_real_shadow,
        "pred_correction_raw_sum_score_units": float(np.dot(row_w, pred_raw)),
        "pred_correction_row_capped_sum_score_units": claim,
        "pred_correction_rule3_used_sum_score_units": float(np.dot(row_w, rho * pred_cap)),
        "real_correction_sum_score_units": float(np.dot(row_w, real_corr)),
        "plugin_error_sum_score_units": float(np.dot(row_w, plugin)),
        "reference_denominator_sum": den_sum,
        "reference_plugin_denominator_sum": den_plugin_sum,
        "variants": variants,
        "max_rule3_helper_abs_error": abs(variants["rule3"] - rule3_public),
        "notes": {
            "no_prediction_credit": "official real-side correction and denominator retained; only submission credit is zero",
            "pred_and_reference_spread_cap_shadow": "documented candidate bound min(claim, B_pred, B_real); not an official rule",
            "fully_plugin_ratio": "no sampling corrections on either numerator or denominator",
            "signal_fraction_mask": "not computed: it requires per-gene real jackknives and an unpublished scoring-policy choice",
        },
    }


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("predictions", nargs="+", type=Path)
    p.add_argument("--real", type=Path, required=True)
    p.add_argument("--real-cache", type=Path)
    p.add_argument("--pert-col", default="target_gene")
    p.add_argument("--control", default="non-targeting")
    p.add_argument("--bulk-target-sum", type=float, default=50_000.0)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    rows = [diagnose(x, a.real, a.real_cache, a.pert_col, a.control, a.bulk_target_sum)
            for x in a.predictions]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(rows, indent=1) + "\n")
    csv_path = a.out.with_suffix(".csv")
    fields = [
        "prediction", "rule3", "no_prediction_credit", "row_cap_only",
        "uncapped_prediction_credit", "pred_and_reference_spread_cap_shadow",
        "fully_plugin_ratio", "rule3_rho", "budget_over_claim",
        "claim_after_row_cap", "prediction_spread_budget",
        "pred_correction_rule3_used_sum_score_units", "plugin_error_sum_score_units",
        "reference_denominator_sum", "max_rule3_helper_abs_error",
    ]
    with csv_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({
                **{k: row.get(k) for k in fields},
                **{k: row["variants"].get(k) for k in fields},
            })
    for row in rows:
        print(json.dumps({
            "prediction": row["prediction"],
            **row["variants"],
            "rho": row["rule3_rho"],
            "budget_over_claim": row["budget_over_claim"],
            "helper_error": row["max_rule3_helper_abs_error"],
        }), flush=True)
    print(f"wrote {a.out} and {csv_path}", flush=True)


if __name__ == "__main__":
    main()
