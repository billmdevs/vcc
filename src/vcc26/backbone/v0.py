"""Transfer backbone v0: naive cross-context LFC transfer from signature parquets.

For target gene g in context t:
  lfc_v0(g, t) = shrink * mean over reference contexts holding a signature for g,
  averaging only genes measured in each reference, gated by expression in t
  (control CPM < cpm_gate => predicted 0: an unexpressed gene can't respond),
  restricted to genes significant in >=1 reference (everything else 0).

Deliberately simple — the floor the real backbone must beat.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path

import numpy as np
import polars as pl

SIG_DIR = DATA_ROOT / "signatures"


def load_signature_lfc(
    corpora: list[str],
    target: str,
    *,
    sig_dir: Path = SIG_DIR,
    only_sig_refs: bool = True,
) -> pl.DataFrame | None:
    """Long frame of (gene, lfc, sig, corpus) for one target across reference corpora."""
    frames = []
    for name in corpora:
        f = sig_dir / f"{name}.de.parquet"
        if not f.exists():
            continue
        df = (
            pl.scan_parquet(f)
            .filter(pl.col("target") == target)
            .select(["gene", "log2_fold_change", "sig"])
            .with_columns(pl.lit(name).alias("corpus"))
            .collect()
        )
        if df.height:
            frames.append(df)
    if not frames:
        return None
    return pl.concat(frames)


def v0_lfc_for_target(
    target: str,
    corpora: list[str],
    gene_names: np.ndarray,
    ctrl_cpm: np.ndarray,
    *,
    shrink: float = 0.7,
    cpm_gate: float = 0.5,
    max_genes: int = 3000,
    sig_dir: Path = SIG_DIR,
) -> np.ndarray:
    """Return per-gene lfc vector on the target context's gene axis (0 = no change)."""
    lfc = np.zeros(gene_names.shape[0], dtype=np.float64)
    sigs = load_signature_lfc(corpora, target, sig_dir=sig_dir)
    if sigs is None:
        return lfc

    agg = (
        sigs.group_by("gene")
        .agg(
            pl.col("log2_fold_change").mean().alias("lfc_mean"),
            pl.col("sig").any().alias("any_sig"),
            pl.len().alias("n_refs"),
        )
        .filter(pl.col("any_sig"))
    )
    if agg.height > max_genes:
        agg = agg.sort(pl.col("lfc_mean").abs(), descending=True).head(max_genes)

    gidx = {g: i for i, g in enumerate(gene_names)}
    for gene, m in zip(agg["gene"], agg["lfc_mean"]):
        i = gidx.get(gene)
        if i is None:
            continue
        if ctrl_cpm[i] < cpm_gate:
            continue
        lfc[i] = shrink * m
    return lfc
