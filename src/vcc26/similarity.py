"""Context similarity & identification against DepMap/CCLE bulk expression.

Identify which cell line an anonymized context is (or is closest to) by rank-correlating
its control-cell pseudobulk with every DepMap model's log2(TPM+1) profile on common genes.
Scale-robust (Spearman), so CPM-vs-TPM differences don't matter much. Lines absent from
DepMap (e.g. H1 hESC, RPE1) will show as low-confidence matches — the gap between top hits
is the confidence signal, not the absolute correlation.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import re
from pathlib import Path

import numpy as np
import polars as pl

DEPMAP_DIR = DATA_ROOT / "raw" / "depmap"


def load_depmap(depmap_dir: str | Path = DEPMAP_DIR):
    """Return (expr: models x genes float32 DataFrame, meta: Model.csv DataFrame).

    Expression column headers are 'HUGO (Entrez)'; we strip to HUGO symbol.
    """
    depmap_dir = Path(depmap_dir)
    expr = pl.read_csv(depmap_dir / "OmicsExpressionProteinCodingGenesTPMLogp1.csv")
    first = expr.columns[0]
    expr = expr.rename({first: "ModelID"})
    expr = expr.rename(
        {c: re.sub(r"\s*\(\d+\)$", "", c) for c in expr.columns if c != "ModelID"}
    )
    meta = pl.read_csv(depmap_dir / "Model.csv", infer_schema_length=10000)
    return expr, meta


def identify_context(
    pseudobulk_cpm: np.ndarray,
    gene_names: np.ndarray,
    expr: pl.DataFrame,
    meta: pl.DataFrame,
    *,
    top: int = 10,
    min_cpm: float = 1.0,
) -> pl.DataFrame:
    """Spearman-rank the context's control pseudobulk against every DepMap model.

    pseudobulk_cpm: mean CPM per gene of the context's NT control cells.
    Returns top-N models with correlation, lineage, and name.
    """
    genes_dm = [c for c in expr.columns if c != "ModelID"]
    common = sorted(set(genes_dm) & set(gene_names.tolist()))
    gidx = {g: i for i, g in enumerate(gene_names)}
    v = np.asarray([pseudobulk_cpm[gidx[g]] for g in common], dtype=np.float64)
    keep = v >= min_cpm  # expressed in the context — reduces dropout noise
    common_kept = [g for g, k in zip(common, keep) if k]
    v = np.log1p(v[keep])

    M = expr.select(common_kept).to_numpy().astype(np.float64)  # models x genes
    # Spearman = Pearson on ranks
    vr = v.argsort().argsort().astype(np.float64)
    Mr = M.argsort(axis=1).argsort(axis=1).astype(np.float64)
    vr -= vr.mean()
    Mr -= Mr.mean(axis=1, keepdims=True)
    denom = np.sqrt((Mr**2).sum(axis=1) * (vr**2).sum())
    rho = (Mr @ vr) / np.where(denom == 0, np.nan, denom)

    out = pl.DataFrame({"ModelID": expr["ModelID"], "spearman": rho})
    out = out.join(
        meta.select(
            ["ModelID", "CellLineName", "StrippedCellLineName", "OncotreeLineage", "OncotreePrimaryDisease"]
        ),
        on="ModelID",
        how="left",
    ).sort("spearman", descending=True)
    return out.head(top)


def pseudobulk_cpm_from_h5ad(path: str | Path, *, obs_filter: tuple[str, str] | None = None):
    """Mean CPM per gene over (optionally filtered) cells. Returns (cpm, gene_names)."""
    import anndata as adlib
    import scipy.sparse as sp

    adata = adlib.read_h5ad(path)
    if obs_filter is not None:
        col, val = obs_filter
        adata = adata[adata.obs[col].astype(str) == val]
    X = adata.X
    rs = np.asarray(X.sum(axis=1)).ravel()
    rs[rs == 0] = 1.0
    if sp.issparse(X):
        cpm = np.asarray(X.multiply(1e6 / rs[:, None]).mean(axis=0)).ravel()
    else:
        cpm = (np.asarray(X) * (1e6 / rs[:, None])).mean(axis=0)
    names = adata.var["gene_name"].to_numpy() if "gene_name" in adata.var else adata.var_names.to_numpy()
    return cpm.astype(np.float64), names.astype(str)
