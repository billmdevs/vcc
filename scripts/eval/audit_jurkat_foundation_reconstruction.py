"""Audit exact reconstruction of the Jurkat operator's saved source foundation."""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import json
from pathlib import Path

import numpy as np

from apply_jurkat_fusion_program import NAMES, WEIGHTS
from vcc26 import challenge
from vcc26.atlas import Screen
from vcc26.pooled_fusion import TS, fuse, load_source, reexpress, se_shrink


DATA = DATA_ROOT
FOUNDATION = DATA / "campaign/20261008/jurkat_fusion_program/foundation.npz"


def main() -> None:
    with np.load(FOUNDATION) as saved:
        targets = saved["targets"].astype(str)
        model_genes = saved["genes"].astype(str)
        expected = saved["x"].astype(np.float64)
    axis = challenge.axis().astype(str)
    position = {gene: index for index, gene in enumerate(axis)}
    cols = np.array([position[gene] for gene in model_genes], dtype=np.int64)
    nadig = Screen.load("nadig_jurkat")
    nadig_share = nadig.control_proportions(np.arange(len(axis)))
    sources = []
    for name in NAMES:
        print(f"SOURCE {name}", flush=True)
        source = load_source(name, targets, axis, center=True)
        sources.append(reexpress(se_shrink(source, 1.5), nadig_share, "sens"))
    fused, denominator = fuse(sources, WEIGHTS, len(targets), len(axis), expr_gamma=1.0)
    base = np.log1p(TS * nadig_share)
    reconstructed = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
    reconstructed = reconstructed[:, cols]
    error = reconstructed - expected
    row_cosine = np.sum(reconstructed * expected, axis=1) / np.maximum(
        np.linalg.norm(reconstructed, axis=1) * np.linalg.norm(expected, axis=1), 1e-12
    )
    scale = np.sum(reconstructed * expected) / max(float(np.sum(reconstructed * reconstructed)), 1e-12)
    report = {
        "targets": len(targets),
        "genes": len(model_genes),
        "sources": list(NAMES),
        "weights": WEIGHTS,
        "covered_targets": int(np.any(denominator[:, cols] > 0, axis=1).sum()),
        "max_abs_error": float(np.max(np.abs(error))),
        "abs_error_quantiles": np.quantile(np.abs(error), [0.5, 0.9, 0.99, 0.999, 1]).tolist(),
        "relative_l2_error": float(np.linalg.norm(error) / np.linalg.norm(expected)),
        "global_cosine": float(np.sum(reconstructed * expected) / (
            np.linalg.norm(reconstructed) * np.linalg.norm(expected))),
        "optimal_scale_to_saved": float(scale),
        "row_cosine_quantiles": np.quantile(row_cosine, [0, 0.1, 0.5, 0.9, 1]).tolist(),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
