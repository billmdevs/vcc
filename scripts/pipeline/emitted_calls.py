"""Pre-submission gate: how many genes does a candidate actually get CALLED on?

The board scores our predictions with a Wilcoxon test against held-out controls, and
`fid = k / max(n_pred, n_real)` floors a submission that stays silent. Local fixture
scores did not expose that: the 2026-09-08 entry scored fid -1.4156 while its local
counterpart was positive, because the challenge panel's transferred effects are weaker
than the fixture's and fell under the 400-cell detection threshold.

So measure the emitted call count on the real challenge controls before spending one of
two daily submissions. Uses the released controls as the comparison group, which is a
proxy for the held-out ones (same experiment, different cells).

Run: uv run python scripts/pipeline/emitted_calls.py <prediction.h5ad> [--context A] [--targets 40]
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl

# follows VCC_CHALLENGE_DIR like vcc26.challenge (10-22: the final bundle lives elsewhere)
CHALLENGE = Path(__import__("os").environ.get("VCC_CHALLENGE_DIR", str(DATA_ROOT / "challenge2026")))


def emitted_calls(pred_path, context="A", n_targets=40, seed=0):
    from cell_eval2.de_compute import compute_de

    # Backed read: a full submission stores ~2e9 entries, so only the sampled rows
    # are ever materialized.
    backed = ad.read_h5ad(pred_path, backed="r")
    try:
        obs = backed.obs
        targets = sorted(set(obs.loc[obs["context"].astype(str) == context, "target_gene"].astype(str)))
        if n_targets and n_targets < len(targets):
            targets = list(
                np.random.default_rng(seed).choice(targets, size=n_targets, replace=False)
            )
        rows = np.flatnonzero(
            (obs["context"].astype(str) == context).to_numpy()
            & obs["target_gene"].astype(str).isin(targets).to_numpy()
        )
        pred = backed[rows].to_memory()
    finally:
        backed.file.close()

    ctrl = ad.read_h5ad(CHALLENGE / f"context_{context}.h5ad")
    ctrl.obs["target_gene"] = "non-targeting"
    comb = ad.concat([pred, ctrl], join="outer")
    comb.obs["target_gene"] = pd.Categorical(comb.obs["target_gene"].astype(str))

    de = compute_de(
        comb, backend="auto", groupby="target_gene", reference="non-targeting",
        mean_calc="arithmetic", epsilon=1e-9, input_type="counts", target_sum=1e6,
        clip_value=None, filter_gene_min_cpm_cell=5.0, fdr_scope="per_pert", device="cuda",
    )
    gene_col = "feature" if "feature" in de.columns else "gene"
    de = de.filter(pl.col("target") != pl.col(gene_col))
    n = (de.with_columns((pl.col("p_adj") < 0.05).alias("s"))
           .group_by("target").agg(pl.col("s").sum().alias("n_sig")))
    return {
        "context": context,
        "targets_tested": n.height,
        "median": float(n["n_sig"].median()),
        "mean": float(n["n_sig"].mean()),
        "q25": float(n["n_sig"].quantile(0.25)),
        "q75": float(n["n_sig"].quantile(0.75)),
        "max": int(n["n_sig"].max()),
        "zero_call_targets": int((n["n_sig"] == 0).sum()),
    }


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("prediction")
    p.add_argument("--context", default="A")
    p.add_argument("--targets", type=int, default=40)
    a = p.parse_args()
    stats = emitted_calls(a.prediction, context=a.context, n_targets=a.targets)
    for k, v in stats.items():
        print(f"{k:20} {v}")
    # The two failure modes are not symmetric. Silence is fatal: fid = k/max(n_pred, n_real)
    # scores 0 against a reference that called anything, which floored the 09-08 entry.
    # Excess is mild: once n_pred exceeds n_real, fid is just directional precision, and
    # only jaccard pays (capped at ~n_real/n_pred). Both attempts to trim volume toward
    # n_real (E03 selection, E04 evidence weighting) scored strictly worse, so treat a high
    # count as informational rather than as a problem to fix.
    if stats["median"] < 20:
        print("\nGATE: FAIL — too silent; fid will floor. Raise magnitude or coverage.")
        return 1
    if stats["zero_call_targets"]:
        print(f"\nGATE: WARN — {stats['zero_call_targets']} target(s) call nothing; each scores 0 on fid.")
    print("\nGATE: pass — volume is scorable"
          + (f"; high ({stats['median']:.0f}/target) caps jaccard near "
             f"{120/stats['median']:.2f} raw if the reference calls ~120." if stats["median"] > 900 else "."))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
