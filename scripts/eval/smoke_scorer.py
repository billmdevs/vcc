"""Smoke test: exercise cell-eval2's vcc2026 profile end-to-end on the committed fixture.

Proves: (1) the vcc2026 metric set runs in our env (DE backend included),
(2) we can build predictions and score them in-memory,
(3) baseline-vs-good separation looks sane.

Run: uv run python scripts/eval/smoke_scorer.py
"""
from __future__ import annotations

import sys
from dataclasses import replace

import anndata as ad
import numpy as np
import scipy.sparse as sp

FIXTURE = "third_party/cell-eval2/docs/data/H1-VCC-2025-training.h5ad"


def build_predictions(real: ad.AnnData, seed: int = 1):
    X = real.X.toarray() if sp.issparse(real.X) else np.asarray(real.X)
    labels = real.obs["target_gene"].to_numpy()
    rng = np.random.default_rng(seed)

    Xg = np.zeros_like(X)
    for g in np.unique(labels):
        m = labels == g
        mean = X[m].mean(axis=0, keepdims=True)
        Xg[m] = np.rint(mean * rng.lognormal(0.0, 0.35, size=(m.sum(), X.shape[1]))).clip(min=0)

    Xb = np.rint(np.repeat(X.mean(axis=0, keepdims=True), X.shape[0], axis=0)).clip(min=0)

    def mk(mat):
        return ad.AnnData(
            sp.csr_matrix(mat.astype(np.float32)), obs=real.obs.copy(), var=real.var.copy()
        )

    return mk(Xg), mk(Xb)


def main() -> int:
    from cell_eval2 import EvalConfig, aggregate_metrics, compute_metrics

    real = ad.read_h5ad(FIXTURE)
    print(f"fixture: {real.shape}, perts: {real.obs['target_gene'].nunique()}")

    pred_good, pred_baseline = build_predictions(real)

    cfg = replace(
        EvalConfig.from_preset("vcc2026"),
        pert_col="target_gene",
        control="non-targeting",
    )

    for name, pred in [("good", pred_good), ("baseline", pred_baseline)]:
        df = compute_metrics(pred, real, config=cfg)
        agg = aggregate_metrics(df)
        print(f"\n=== {name}")
        print(agg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
