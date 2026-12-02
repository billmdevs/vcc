"""Build the current E pooled-moment recipe on the public H1 fixture.

This is a validation-only twin of ``blend_bulk_abc.py``.  It uses the H1
fixture's own control composition and held-out target panel, but never reads
the H1 perturbation truth.  The per-cell/call heads are copied from the
existing H1 ``cellblend_mu050`` effects; only ``bulk_lfc`` is replaced.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from cis_boost_effects import neighbours
from vcc26.pooled_fusion import TS, agreement, fuse, load_source


DATA = DATA_ROOT
WEIGHTS = {
    "replogle_k562_gwps": 1,
    "viperturb_k562": 1,
    "orion_hct116": 2,
    "orion_hek293t": 2,
    "kolf2026": 0.5,
    "tcell_rest": 1,
    "tcell_stim8hr": 1,
    "tcell_stim48hr": 1,
}


def _control_share(x) -> np.ndarray:
    pooled = np.asarray(sp.csr_matrix(x).sum(axis=0)).ravel().astype(np.float64)
    if pooled.sum() <= 0:
        raise ValueError("visible controls have no counts")
    return pooled / pooled.sum()


def _bulk_at(base: np.ndarray, direction: np.ndarray, scale: float) -> np.ndarray:
    q = np.expm1(np.maximum(base[None, :] + scale * direction, 0.0))
    total = q.sum(axis=1, keepdims=True)
    return np.divide(q, total, out=np.zeros_like(q), where=total > 0)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--fixture", type=Path, default=DATA / "campaign/20260909/fixtures/H1-8b792aeda4504351")
    p.add_argument("--cell-effects", type=Path,
                   default=DATA / "campaign/20261002/claude_de_h1/cellblend_mu050.npz")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--spread", type=float, default=0.31,
                   help="match the incumbent H1 pooled spread at this alpha")
    p.add_argument("--lam", type=float, default=0.35)
    p.add_argument("--cis-boost", type=float, default=4.0)
    p.add_argument("--cis-window", type=float, default=10_000)
    p.add_argument("--amp-beta", type=float, default=0.5)
    p.add_argument("--amp-gamma", type=float, default=1.0)
    p.add_argument("--ess-kappa", type=float, default=2.0)
    a = p.parse_args()

    with np.load(a.cell_effects, allow_pickle=False) as f:
        copied = {k: f[k] for k in f.files if k != "bulk_lfc"}
        targets = f["targets"].astype(str)
        genes_h1 = f["genes"].astype(str)
        incumbent_h1 = (f["bulk_lfc"] if "bulk_lfc" in f.files else f["lfc"]).astype(np.float64)

    visible = ad.read_h5ad(a.fixture / "visible.h5ad")
    if not np.array_equal(visible.var_names.astype(str), genes_h1):
        raise ValueError("H1 visible-control axis differs from the cell-effects axis")
    share_h1 = _control_share(visible.X)

    axis = pd.read_csv(DATA / "challenge2026/gene_names.csv").iloc[:, 0].astype(str).to_numpy()
    axis_pos = {g: i for i, g in enumerate(axis)}
    idx = np.asarray([axis_pos.get(g, -1) for g in genes_h1], dtype=np.intp)
    mapped = idx >= 0
    missing = genes_h1[~mapped]

    # Normalize and score on the complete H1 axis.  The source libraries live on the
    # challenge axis, so only that component is mapped; the three legacy H1 ``*-1``
    # labels absent from the challenge axis receive zero transferred residual.
    base = np.log1p(TS * share_h1)
    q_inc = share_h1[None, :] * np.exp2(incumbent_h1)
    q_inc /= q_inc.sum(axis=1, keepdims=True)
    inc_delta = np.log1p(TS * q_inc) - base[None, :]

    sources = [load_source(name, targets, axis, center=True) for name in WEIGHTS]
    fused_axis, den = fuse(sources, WEIGHTS, len(targets), len(axis))
    fused = np.zeros_like(inc_delta)
    fused[:, mapped] = fused_axis[:, idx[mapped]]
    fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
    n_inc = np.linalg.norm(inc_delta, axis=1, keepdims=True)
    n_fused = np.linalg.norm(fused, axis=1, keepdims=True)
    direction = ((1.0 - a.lam) * inc_delta / np.maximum(n_inc, 1e-12)
                 + a.lam * fused / np.maximum(n_fused, 1e-12))
    direction /= np.maximum(np.linalg.norm(direction, axis=1, keepdims=True), 1e-12)

    agree = np.nan_to_num(agreement(sources, len(targets)), nan=0.0)[:, None]
    amp_base = np.where(n_fused > 0, n_fused, n_inc)
    amp = amp_base ** a.amp_beta * np.clip(agree, 0.02, None) ** a.amp_gamma
    if a.ess_kappa > 0:
        ge = pd.read_csv(DATA / "raw/depmap/CRISPRGeneEffect.csv", index_col=0)
        ge.columns = [c.split(" (")[0] for c in ge.columns]
        ge = ge.loc[:, ~ge.columns.duplicated()]
        pan = (-ge.mean(axis=0)).clip(lower=0).reindex(targets).fillna(0).to_numpy()[:, None]
        amp *= 1.0 + a.ess_kappa * pan
    direction *= amp

    cis = neighbours(targets, genes_h1, a.cis_window) & (direction < 0)
    direction[cis] *= a.cis_boost

    gene_pos = {g: i for i, g in enumerate(genes_h1)}
    excl = {i: gene_pos[t] for i, t in enumerate(targets) if t in gene_pos}
    row_w = _row_weights(len(targets), len(genes_h1), excl)

    def h1_bulk(scale: float) -> np.ndarray:
        return _bulk_at(base, direction, scale)

    def budget_of(q: np.ndarray) -> float:
        return _across_pert_budget(np.log1p(TS * q), excl, row_w)

    q_target = share_h1[None, :] * np.exp2(a.spread * incumbent_h1)
    q_target /= q_target.sum(axis=1, keepdims=True)
    target_budget = budget_of(q_target)
    lo, hi = 0.0, 1.0
    while budget_of(h1_bulk(hi)) < target_budget and hi < 64:
        hi *= 2.0
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        if budget_of(h1_bulk(mid)) < target_budget:
            lo = mid
        else:
            hi = mid
    scale = 0.5 * (lo + hi)
    q = h1_bulk(scale)
    q /= q.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        bulk_lfc = np.where(share_h1[None, :] > 0, np.log2(q / share_h1[None, :]), 0.0)
    bulk_lfc = np.nan_to_num(bulk_lfc, nan=0.0, posinf=0.0, neginf=0.0)

    a.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out, **copied, bulk_lfc=bulk_lfc)
    actual_budget = budget_of(q)
    meta = {
        "method": "H1 validation twin of board E; no H1 perturbation truth read",
        "cell_effects": str(a.cell_effects),
        "fixture": str(a.fixture),
        "lam": a.lam,
        "cis_boost": a.cis_boost,
        "cis_entries": int(cis.sum()),
        "amp_beta": a.amp_beta,
        "amp_gamma": a.amp_gamma,
        "ess_kappa": a.ess_kappa,
        "essentiality": "pan-line only (H1 has no trusted DepMap line ID)",
        "spread": a.spread,
        "scale": scale,
        "target_budget": target_budget,
        "actual_budget": actual_budget,
        "covered_targets": int((den.sum(axis=1) > 0).sum()),
        "h1_genes_absent_from_challenge_axis": missing.tolist(),
    }
    a.out.with_suffix(".json").write_text(json.dumps(meta, indent=1) + "\n")
    print(json.dumps(meta, indent=1), flush=True)


if __name__ == "__main__":
    main()
