"""Extract per-(context, target) perturbation signatures from a Perturb-seq corpus.

Uses cell-eval2's compute_de so signature semantics EXACTLY match competition scoring:
per-cell CPM (target_sum=1e6), two-sided Wilcoxon rank-sum, control-only 5-CPM gene filter,
BH per perturbation, lfc = log2 mean-CPM ratio with eps=1e-9, arithmetic means.

Output: one long parquet per (corpus, context) with columns
  target, gene, log2_fold_change, p_value, p_adj, sig (padj<0.05)
plus a companion parquet of context stats (control CPM per gene, group sizes).

Run: uv run python -m vcc26.signatures.extract <adata.h5ad> <corpus_context> [--pert-col gene]
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import sys
import time
from pathlib import Path

import anndata as ad
import numpy as np
import polars as pl
import scipy.sparse as sp

SIG_DIR = DATA_ROOT / "signatures"
ALPHA = 0.05


def extract(
    adata_path: str | Path,
    name: str,
    *,
    pert_col: str = "gene",
    control: str = "non-targeting",
    out_dir: str | Path = SIG_DIR,
    device: str = "cuda",
    min_cells_per_pert: int = 20,
) -> Path:
    from cell_eval2.de_compute import compute_de

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_de = out_dir / f"{name}.de.parquet"
    out_stats = out_dir / f"{name}.stats.parquet"

    t0 = time.time()
    adata = ad.read_h5ad(adata_path)
    print(f"[{name}] loaded {adata.shape} in {time.time()-t0:.0f}s", flush=True)

    labels = adata.obs[pert_col].astype(str)
    sizes = labels.value_counts()
    keep_perts = sizes[sizes >= min_cells_per_pert].index
    mask = labels.isin(keep_perts)
    if (~mask).any():
        print(f"[{name}] dropping {(~mask).sum()} cells in perts <{min_cells_per_pert} cells")
        adata = adata[mask.to_numpy()].copy()
        labels = adata.obs[pert_col].astype(str)
    assert control in set(labels), f"control label {control!r} missing"

    # context stats: control CPM mean per gene, per-pert sizes, depth
    X = adata.X
    row_sums = np.asarray(X.sum(axis=1)).ravel()
    ctrl_mask = (labels == control).to_numpy()
    Xc = X[ctrl_mask]
    if sp.issparse(Xc):
        cpm_mean = np.asarray(
            Xc.multiply(1e6 / row_sums[ctrl_mask, None]).mean(axis=0)
        ).ravel()
    else:
        cpm_mean = (Xc * (1e6 / row_sums[ctrl_mask, None])).mean(axis=0)
    stats = pl.DataFrame(
        {
            "gene": adata.var_names.to_numpy(),
            "control_cpm_mean": cpm_mean.astype(np.float32),
        }
    )
    per_pert = pl.DataFrame(
        {
            "target": sizes.index.to_numpy().astype(str),
            "n_cells": sizes.to_numpy().astype(np.int32),
        }
    )
    meta = pl.DataFrame(
        {
            "key": ["n_cells_total", "n_ctrl", "median_umi", "n_genes", "source"],
            "value": [
                str(adata.n_obs),
                str(int(ctrl_mask.sum())),
                str(float(np.median(row_sums))),
                str(adata.n_vars),
                str(adata_path),
            ],
        }
    )

    t1 = time.time()
    de = compute_de(
        adata,
        backend="auto",
        groupby=pert_col,
        reference=control,
        mean_calc="arithmetic",
        epsilon=1e-9,
        input_type="counts",
        target_sum=1e6,
        clip_value=None,
        filter_gene_min_cpm_cell=5.0,
        fdr_scope="per_pert",
        device=device,
    )
    print(f"[{name}] DE table {de.shape} in {time.time()-t1:.0f}s; cols={de.columns}", flush=True)

    # normalize column names to our schema
    cols = {c.lower(): c for c in de.columns}
    tgt = cols.get("target", cols.get("perturbation", "target"))
    ren = {tgt: "target"}
    for want, cands in {
        "gene": ("gene", "feature", "names"),
        "log2_fold_change": ("log2_fold_change", "log2fc", "lfc"),
        "p_value": ("p_value", "pval", "pvals"),
        "p_adj": ("p_adj", "padj", "pvals_adj", "p_value_adj"),
    }.items():
        for c in cands:
            if c in cols and cols[c] != want:
                ren[cols[c]] = want
                break
    de = de.rename({k: v for k, v in ren.items() if k in de.columns and k != v})
    keep = [c for c in ("target", "gene", "log2_fold_change", "p_value", "p_adj") if c in de.columns]
    de = de.select(keep).with_columns(
        (pl.col("p_adj") < ALPHA).alias("sig"),
        pl.col("log2_fold_change").cast(pl.Float32),
    )
    de.write_parquet(out_de, compression="zstd")
    stats.write_parquet(out_stats.with_suffix(".gene.parquet"), compression="zstd")
    per_pert.write_parquet(out_stats.with_suffix(".pert.parquet"), compression="zstd")
    meta.write_parquet(out_stats.with_suffix(".meta.parquet"), compression="zstd")
    n_sig = de.group_by("target").agg(pl.col("sig").sum().alias("n_sig"))
    print(
        f"[{name}] wrote {out_de.name}: {de.height:,} rows, "
        f"{de['target'].n_unique()} targets, median n_sig="
        f"{int(n_sig['n_sig'].median())}, total {time.time()-t0:.0f}s",
        flush=True,
    )
    return out_de


def extract_chunked(
    adata_path: str | Path,
    name: str,
    *,
    pert_col: str = "gene",
    control: str = "non-targeting",
    out_dir: str | Path = SIG_DIR,
    device: str = "cuda",
    min_cells_per_pert: int = 20,
    chunk_perts: int = 1000,
) -> Path:
    """Same as extract() but streams a too-big-for-RAM corpus in pert-partitions.

    Exact because BH is per-perturbation (fdr_scope=per_pert) and the control-only
    5-CPM gene filter depends only on the control pool, which rides along in full
    with every chunk.
    """
    import h5py

    from cell_eval2.de_compute import compute_de

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_de = out_dir / f"{name}.de.parquet"

    t0 = time.time()
    with h5py.File(adata_path) as f:
        cats = np.array([x.decode() for x in f[f"obs/{pert_col}/categories"][:]])
        codes = f[f"obs/{pert_col}/codes"][:]
        var_names = np.array([x.decode() for x in f["var/gene_name" if "gene_name" in f["var"] else "var/_index"][:]])
        n_obs = codes.shape[0]
    sizes = np.bincount(codes[codes >= 0], minlength=len(cats))
    ctrl_idx = int(np.where(cats == control)[0][0])
    keep = [i for i, s in enumerate(sizes) if s >= min_cells_per_pert and i != ctrl_idx]
    print(f"[{name}] {n_obs:,} cells, {len(keep)} perts kept, ctrl n={sizes[ctrl_idx]:,}", flush=True)

    ctrl_rows = np.where(codes == ctrl_idx)[0]
    parts: list[pl.DataFrame] = []
    for ci in range(0, len(keep), chunk_perts):
        chunk = keep[ci : ci + chunk_perts]
        rows = np.where(np.isin(codes, chunk))[0]
        rows = np.sort(np.concatenate([rows, ctrl_rows]))
        t1 = time.time()
        with h5py.File(adata_path) as f:
            X = f["X"][rows, :]  # sorted fancy read
        labels = cats[codes[rows]]
        sub = ad.AnnData(X, obs={pert_col: labels})
        sub.var_names = var_names
        sub.obs[pert_col] = sub.obs[pert_col].astype("category")
        de = compute_de(
            sub,
            backend="auto",
            groupby=pert_col,
            reference=control,
            mean_calc="arithmetic",
            epsilon=1e-9,
            input_type="counts",
            target_sum=1e6,
            clip_value=None,
            filter_gene_min_cpm_cell=5.0,
            fdr_scope="per_pert",
            device=device,
        )
        parts.append(de)
        print(
            f"[{name}] chunk {ci//chunk_perts+1}/{-(-len(keep)//chunk_perts)}: "
            f"{len(chunk)} perts, {rows.size:,} cells, {time.time()-t1:.0f}s",
            flush=True,
        )
        del X, sub
    de = pl.concat(parts)
    cols = {c.lower(): c for c in de.columns}
    ren = {}
    for want, cands in {
        "gene": ("gene", "feature", "names"),
        "log2_fold_change": ("log2_fold_change", "log2fc", "lfc"),
        "p_value": ("p_value", "pval"),
        "p_adj": ("p_adj", "padj"),
    }.items():
        for c in cands:
            if c in cols and cols[c] != want:
                ren[cols[c]] = want
                break
    de = de.rename({k: v for k, v in ren.items() if k in de.columns and k != v})
    de = de.select(["target", "gene", "log2_fold_change", "p_value", "p_adj"]).with_columns(
        (pl.col("p_adj") < ALPHA).alias("sig"),
        pl.col("log2_fold_change").cast(pl.Float32),
    )
    de.write_parquet(out_de, compression="zstd")
    print(f"[{name}] wrote {out_de.name}: {de.height:,} rows, {de['target'].n_unique()} targets, total {time.time()-t0:.0f}s", flush=True)
    return out_de


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("adata")
    p.add_argument("name", help="output stem, e.g. replogle_rpe1")
    p.add_argument("--pert-col", default="gene")
    p.add_argument("--control", default="non-targeting")
    p.add_argument("--device", default="cuda")
    p.add_argument("--min-cells", type=int, default=20)
    p.add_argument("--chunk-perts", type=int, default=0, help=">0: stream in pert-partitions")
    a = p.parse_args()
    fn = extract_chunked if a.chunk_perts > 0 else extract
    kw = dict(
        pert_col=a.pert_col,
        control=a.control,
        device=a.device,
        min_cells_per_pert=a.min_cells,
    )
    if a.chunk_perts > 0:
        kw["chunk_perts"] = a.chunk_perts
    fn(a.adata, a.name, **kw)
    return 0


if __name__ == "__main__":
    sys.exit(main())
