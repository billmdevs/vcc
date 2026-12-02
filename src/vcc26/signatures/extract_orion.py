"""Extract exact-parity signatures from X-Atlas/Orion cell-level parquets.

Orion layout: data/{LINE}_Batch{N}.parquet, one row per cell with ragged sparse
expression (gene_token_id: list[i64], gene_expression: list[f64]) plus gene_target.
metadata/gene_metadata.parquet maps token ids to gene symbols.

Strategy per cell line:
  1. control pool: scan all batch files for gene_target == control label, subsample
     to n_ctrl_max cells, build CSR once.
  2. target chunks: for each chunk of targets, scan files for matching rows, build
     CSR, run cell-eval2 compute_de with the control pool as an EXTERNAL AnnData
     reference (gpudge in-memory external-ref path; target_sum=1e6 resolved).
  3. concat chunk tables -> {name}.de.parquet in the shared signature schema.

Run: uv run python -m vcc26.signatures.extract_orion HCT116 [--chunk-targets 500]
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import gc
import glob
import time
from pathlib import Path

import anndata as ad
import numpy as np
import polars as pl
import scipy.sparse as sp

ORION = DATA_ROOT / "raw" / "xatlas_orion"
SIG_DIR = DATA_ROOT / "signatures"
ALPHA = 0.05


def log(*a):
    print(*a, flush=True)


def token_map() -> tuple[dict[int, int], np.ndarray]:
    """token_id -> column index, and column gene symbols."""
    gm = pl.read_parquet(ORION / "metadata" / "gene_metadata.parquet")
    cols = {c.lower(): c for c in gm.columns}
    tok_c = next((cols[c] for c in ("gene_token_id", "token_id", "token") if c in cols), None)
    sym_c = next(
        (cols[c] for c in ("gene_symbol", "symbol", "gene_name", "gene") if c in cols), None
    )
    if tok_c is None or sym_c is None:
        raise RuntimeError(f"unrecognized gene_metadata schema: {gm.columns}")
    toks = gm[tok_c].to_numpy()
    syms = gm[sym_c].to_numpy().astype(str)
    order = np.argsort(toks)
    toks, syms = toks[order], syms[order]
    return {int(t): i for i, t in enumerate(toks)}, syms


def rows_to_csr(tok_lists, expr_lists, tok2col: dict[int, int], n_cols: int) -> sp.csr_matrix:
    indptr = [0]
    indices, data = [], []
    for toks, vals in zip(tok_lists, expr_lists):
        cols = [tok2col.get(int(t), -1) for t in toks]
        keep = [i for i, c in enumerate(cols) if c >= 0]
        indices.extend(cols[i] for i in keep)
        data.extend(vals[i] for i in keep)
        indptr.append(len(indices))
    X = sp.csr_matrix(
        (
            np.asarray(data, dtype=np.int32),
            np.asarray(indices, dtype=np.int32),
            np.asarray(indptr, dtype=np.int64),
        ),
        shape=(len(tok_lists), n_cols),
    )
    X.sum_duplicates()
    X.sort_indices()
    return X


def gather(files: list[str], targets: list[str], tok2col, n_cols, *, max_cells: int | None = None, rng=None):
    """Collect cells whose gene_target is in `targets` across files -> (CSR, labels)."""
    mats, labs = [], []
    total = 0
    for f in files:
        df = (
            pl.scan_parquet(f)
            .filter(pl.col("gene_target").is_in(targets))
            .select(["gene_token_id", "gene_expression", "gene_target"])
            .collect()
        )
        if df.height == 0:
            continue
        X = rows_to_csr(df["gene_token_id"].to_list(), df["gene_expression"].to_list(), tok2col, n_cols)
        mats.append(X)
        labs.extend(df["gene_target"].to_list())
        total += df.height
        if max_cells and total >= max_cells:
            break
    if not mats:
        return None, []
    X = sp.vstack(mats).tocsr()
    if max_cells and X.shape[0] > max_cells:
        sel = (rng or np.random.default_rng(0)).choice(X.shape[0], size=max_cells, replace=False)
        sel.sort()
        X = X[sel]
        labs = [labs[i] for i in sel]
    return X, labs


def extract_line(
    line: str,
    *,
    control: str = "non-targeting",
    chunk_targets: int = 500,
    n_ctrl_max: int = 40_000,
    min_cells: int = 20,
    device: str = "cuda",
) -> Path:
    from cell_eval2.de_compute import compute_de

    files = sorted(glob.glob(str(ORION / "data" / f"{line}_Batch*.parquet")))
    assert files, f"no files for line {line}"
    tok2col, syms = token_map()
    n_cols = len(syms)
    log(f"[{line}] {len(files)} files; axis {n_cols} genes")

    # pass 1: label census
    t0 = time.time()
    census = (
        pl.scan_parquet(files)
        .select("gene_target")
        .group_by("gene_target")
        .len()
        .collect()
    )
    counts = dict(zip(census["gene_target"], census["len"]))
    ctrl_label = control if control in counts else max(
        (k for k in counts if "target" in k.lower() or "ntc" in k.lower() or k.lower() == "control"),
        key=lambda k: counts[k],
        default=None,
    )
    assert ctrl_label, f"no control label found; labels sample: {list(counts)[:10]}"
    targets = sorted(
        k for k, v in counts.items() if k != ctrl_label and v >= min_cells
    )
    log(
        f"[{line}] census {time.time()-t0:.0f}s: {len(counts)} labels, ctrl='{ctrl_label}' "
        f"({counts[ctrl_label]:,} cells), {len(targets)} targets >= {min_cells} cells"
    )

    # pass 2: control pool
    t1 = time.time()
    ctrl_X, _ = gather(files, [ctrl_label], tok2col, n_cols, max_cells=n_ctrl_max)
    ctrl_ad = ad.AnnData(ctrl_X.astype(np.float32))
    ctrl_ad.var_names = syms
    ctrl_ad.obs["gene_target"] = ctrl_label
    log(f"[{line}] control pool {ctrl_X.shape} in {time.time()-t1:.0f}s")

    parts = []
    n_chunks = -(-len(targets) // chunk_targets)
    out = SIG_DIR / f"xatlas_{line.lower()}.de.parquet"
    for ci in range(n_chunks):
        chunk = targets[ci * chunk_targets : (ci + 1) * chunk_targets]
        t2 = time.time()
        X, labs = gather(files, chunk, tok2col, n_cols)
        import pandas as pd

        sub = ad.AnnData(X.astype(np.float32))
        sub.var_names = syms
        sub.obs["gene_target"] = pd.Categorical(labs)
        de = compute_de(
            sub,
            backend="auto",
            groupby="gene_target",
            reference=ctrl_ad,
            control_group=ctrl_label,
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
        log(
            f"[{line}] chunk {ci+1}/{n_chunks}: {len(chunk)} targets, {X.shape[0]:,} cells, "
            f"{time.time()-t2:.0f}s"
        )
        del X, sub
        gc.collect()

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
    SIG_DIR.mkdir(parents=True, exist_ok=True)
    de.write_parquet(out, compression="zstd")
    n_sig = de.group_by("target").agg(pl.col("sig").sum().alias("n"))
    log(
        f"[{line}] wrote {out.name}: {de.height:,} rows, {de['target'].n_unique()} targets, "
        f"median n_sig {int(n_sig['n'].median())}"
    )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("line", help="HCT116 or HEK293T")
    p.add_argument("--chunk-targets", type=int, default=500)
    p.add_argument("--control", default="non-targeting")
    a = p.parse_args()
    extract_line(a.line, control=a.control, chunk_targets=a.chunk_targets)
