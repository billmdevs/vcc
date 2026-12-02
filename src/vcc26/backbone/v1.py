"""Transfer backbone v1: frontier-shaped confident-set transfer.

Differences from v0 (which injects every sig-in-any-ref gene at shrunk mean LFC):
  1. Rank-fusion confidence: genes ranked by (sign-agreement across refs, #refs sig,
     mean |lfc|). S = the top of that ranking.
  2. Frontier shaping: a gene stays in S only if its (shrunk) |lfc| clears the context's
     empirical detection frontier m(cpm) — genes we cannot HONESTLY make significant are
     dropped (never inflated), protecting fid precision and jac balance.
  3. Everything outside S carries lfc = 0 — no accidental significance, nmae-neutral.
  4. Harder magnitude shrinkage for nmae (sign-right beats size-loud).
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path

import numpy as np
import polars as pl

from vcc26.backbone.v0 import load_signature_lfc

SIG_DIR = DATA_ROOT / "signatures"


def v1_lfc_for_target(
    target: str,
    corpora: list[str],
    gene_names: np.ndarray,
    ctrl_cpm: np.ndarray,
    frontier_m,  # callable cpm -> min detectable |lfc|
    *,
    shrink: float = 0.5,
    cpm_gate: float = 0.5,
    max_S: int = 400,
    sig_dir: Path = SIG_DIR,
) -> tuple[np.ndarray, dict]:
    """Return (lfc vector on context axis, info dict)."""
    lfc = np.zeros(gene_names.shape[0], dtype=np.float64)
    info = {"n_candidates": 0, "n_S": 0}
    sigs = load_signature_lfc(corpora, target, sig_dir=sig_dir)
    if sigs is None:
        return lfc, info

    agg = (
        sigs.group_by("gene")
        .agg(
            pl.col("log2_fold_change").mean().alias("lfc_mean"),
            pl.col("log2_fold_change").sign().sum().alias("sign_sum"),
            pl.col("sig").sum().alias("n_sig_refs"),
            pl.len().alias("n_refs"),
        )
        .filter(pl.col("n_sig_refs") >= 1)
        .with_columns(
            (pl.col("sign_sum").abs() / pl.col("n_refs")).alias("sign_agree"),
        )
    )
    info["n_candidates"] = agg.height
    if agg.height == 0:
        return lfc, info

    # confidence: sig in more refs > sign agreement > effect size
    agg = agg.sort(
        by=["n_sig_refs", "sign_agree", pl.col("lfc_mean").abs()],
        descending=[True, True, True],
    )

    gidx = {g: i for i, g in enumerate(gene_names)}
    n_S = 0
    for gene, m_lfc in zip(agg["gene"], agg["lfc_mean"]):
        if n_S >= max_S:
            break
        i = gidx.get(gene)
        if i is None or ctrl_cpm[i] < cpm_gate:
            continue
        shrunk = shrink * m_lfc
        need = frontier_m(np.array([ctrl_cpm[i]]))[0]
        if abs(shrunk) < need:
            continue  # cannot honestly reach significance -> leave at 0
        lfc[i] = shrunk
        n_S += 1
    info["n_S"] = n_S
    return lfc, info
