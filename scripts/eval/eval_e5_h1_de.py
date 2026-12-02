"""Build matched H1 effect files for an end-to-end E1-vs-E5 DE-head test.

The pooled H1 moment is copied unchanged from the established E-at-alpha-0.31
effect file.  Both arms use the production per-cell recipe (mu=.5, source SE
shrinkage c=2, control-PCA, and L1-optimal magnitudes at kappa=1.15).  The sole
difference is per-source, per-target knockdown weighting at scale 1.5.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable

import vcc26.pooled_fusion as pf
from cell_blend_effects import WEIGHTS, blend
from percell_finish import h1_calibration, l1opt
from vcc26.pooled_fusion import fuse, load_source, se_shrink


DATA = DATA_ROOT
INCUMBENT = DATA / "campaign/20261001/corpus3/incumbent.npz"
BASE_EFFECTS = DATA / "campaign/20261004/h1_e_mse_diagnostic/effects_e031.npz"
VISIBLE = DATA / "campaign/20260909/fixtures/H1-8b792aeda4504351/visible.h5ad"
CHALLENGE_AXIS = DATA / "challenge2026/gene_names.csv"


def control_pca_basis(counts, genes, targets, k=100, seed=0):
    keep = ~np.isin(genes, targets)
    rng = np.random.default_rng(seed)
    rows = np.sort(rng.choice(counts.shape[0], min(10_000, counts.shape[0]), replace=False))
    x = counts[rows][:, keep].astype(np.float64)
    depth = np.maximum(np.asarray(counts[rows].sum(axis=1)).ravel(), 1.0)
    x = sp.diags(5e4 / depth) @ x
    x.data = np.log1p(x.data)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    xt = torch.from_numpy(x.toarray().astype(np.float32)).to(device)
    xt -= xt.mean(0, keepdim=True)
    torch.manual_seed(seed)
    _, _, vectors = torch.svd_lowrank(xt, q=k, niter=4)
    return keep, vectors.cpu().numpy().astype(np.float64)


def smooth(matrix, keep, vectors, retain=0.5, fraction=0.2):
    out = matrix.copy()
    values = out[:, keep]
    norms = np.linalg.norm(values, axis=1)
    n = max(1, int(np.ceil(fraction * len(values))))
    chosen = np.argpartition(norms, -n)[-n:]
    projection = (values[chosen] @ vectors) @ vectors.T
    smoothed = projection + retain * (values[chosen] - projection)
    smoothed *= (norms[chosen] / np.maximum(np.linalg.norm(smoothed, axis=1), 1e-12))[:, None]
    values[chosen] = smoothed
    out[:, keep] = values
    return out


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    with np.load(INCUMBENT) as incumbent:
        targets = incumbent["targets"].astype(str)
        genes = incumbent["genes"].astype(str)
        incumbent_lfc = incumbent["lfc"].astype(np.float64)
    axis = pd.read_csv(CHALLENGE_AXIS).iloc[:, 0].astype(str).to_numpy()
    axis_lookup = {gene: index for index, gene in enumerate(axis)}
    axis_index = np.asarray([axis_lookup.get(gene, -1) for gene in genes])
    mapped = axis_index >= 0

    pf.SPACE.update(kind="ratio", eps_cpm=5.0)
    sources = [se_shrink(load_source(name, targets, axis, center=True), 2.0) for name in WEIGHTS]
    visible = ad.read_h5ad(VISIBLE)
    counts = sp.csr_matrix(visible.X, dtype=np.float64)
    keep, vectors = control_pca_basis(counts, genes, targets)
    depth = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1.0)
    cpm = np.asarray((sp.diags(1e6 / depth) @ counts).mean(axis=0)).ravel()
    tested = cpm > 5.0
    calibration = h1_calibration()
    base_effects = dict(np.load(BASE_EFFECTS))

    for tag, kd_scale in (("e1_de", 0.0), ("e5_de", 1.5)):
        fused_axis, _ = fuse(
            sources,
            WEIGHTS,
            len(targets),
            len(axis),
            kd_scale=kd_scale,
        )
        fused = np.zeros((len(targets), len(genes)), dtype=np.float64)
        fused[:, mapped] = fused_axis[:, axis_index[mapped]]
        cell = blend(incumbent_lfc, fused, 0.5)
        call_lfc = smooth(cell, keep, vectors)
        fitted_lfc, sign = l1opt(
            call_lfc,
            np.log10(cpm + 1e-9),
            calibration,
            kappa=1.15,
            tested=tested,
        )
        effects = dict(base_effects)
        effects["lfc"] = fitted_lfc
        effects["call_lfc"] = sign * np.abs(call_lfc)
        np.savez_compressed(args.out / f"{tag}.npz", **effects)
        print(
            tag,
            "kd_scale",
            kd_scale,
            "median_abs_lfc_tested",
            float(np.median(np.abs(fitted_lfc[:, tested][fitted_lfc[:, tested] != 0]))),
            flush=True,
        )


if __name__ == "__main__":
    main()
