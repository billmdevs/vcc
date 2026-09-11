"""Build a challenge submission h5ad for contexts A/B/C.

Per context: bootstrap that context's own NTC cells, apply per-target transferred LFC
(v0 backbone), 400 cells per perturbation, exactly the panel's 300 targets, on the exact
18,533-gene axis from gene_names.csv. NO non-targeting rows (upload contract).
"""
from __future__ import annotations

import gc
import json
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

from vcc26.backbone.v0 import v0_lfc_for_target
from vcc26.engine.generate import generate_cells
from vcc26.provenance import stable_seed, digest, file_identity, atomic_json, complete, cache_valid
from vcc26.backbone.library import TransferLibrary
from vcc26.engine.calibrated import CalibratedGenerator
from vcc26.engine.gpu import GPUGenerator

CHALLENGE = Path.home() / "vcc-data" / "challenge2026"


def log(*a):
    print(*a, flush=True)


def load_axis() -> np.ndarray:
    return (
        pl.read_csv(CHALLENGE / "gene_names.csv")["gene_name"].to_numpy().astype(str)
    )


def load_panel() -> list[str]:
    return pl.read_csv(CHALLENGE / "pert_counts.csv")["target_gene"].to_list()


def build_context(
    ctx: str,
    targets: list[str],
    gene_names: np.ndarray,
    *,
    corpora: list[str],
    mode: str = "v0",
    shrink: float = 0.7,
    max_genes: int = 3000,
    n_cells: int = 400,
    seed: int = 0,
    require_significance: bool = True,
    generator: str = "bootstrap",
    top_k: int = 0,
    tail_damp: float = 1.0,
    target_half_sat: float = 0.0,
    library=None,
) -> ad.AnnData:
    t0 = time.time()
    ctrl = ad.read_h5ad(CHALLENGE / f"context_{ctx}.h5ad")
    assert list(ctrl.obs["context"].unique()) == [ctx]
    if set(ctrl.var_names) != set(gene_names):
        raise ValueError("Control gene axis differs from the requested submission axis")
    ctrl = ctrl[:, gene_names].copy()
    ctrl_csr = sp.csr_matrix(ctrl.X).astype(np.int32)
    del ctrl
    gc.collect()
    rs = np.asarray(ctrl_csr.sum(axis=1, dtype=np.int64)).ravel()
    ctrl_cpm = np.asarray(ctrl_csr.multiply(1e6 / rs[:, None]).mean(axis=0)).ravel()

    if generator not in {"bootstrap", "calibrated", "gpu"}:
        raise ValueError(generator)
    library = library or TransferLibrary(corpora, targets, Path.home()/"vcc-data/signatures")
    engine = CalibratedGenerator(ctrl_csr) if generator == "calibrated" else GPUGenerator(ctrl_csr) if generator == "gpu" else None
    mats, obs_t = [], []
    covered = 0
    for k, tgt in enumerate(targets):
        if mode == "zero":
            lfc = np.zeros(gene_names.shape[0])
        else:
            lfc = library.predict(tgt, gene_names, ctrl_cpm, shrink=shrink,
                                  max_genes=max_genes, require_significance=require_significance,
                                  top_k=top_k, tail_damp=tail_damp,
                                  target_half_sat=target_half_sat)
            covered += int(np.any(lfc != 0))
        rng = np.random.default_rng(stable_seed(seed, ctx, tgt))
        mats.append(engine.generate(lfc, n_cells=n_cells, rng=rng) if engine else
                    generate_cells(ctrl_csr, lfc, n_cells=n_cells, rng=rng))
        obs_t.extend([tgt] * n_cells)
        if (k + 1) % 100 == 0:
            log(f"  [{ctx}] {k+1}/{len(targets)} ({time.time()-t0:.0f}s)")
    X = sp.vstack(mats).tocsr()
    X.sort_indices()
    del mats
    gc.collect()
    obs = pd.DataFrame(
        {
            "target_gene": pd.Categorical(obs_t),
            "context": pd.Categorical([ctx] * len(obs_t)),
        }
    )
    obs.index = [f"{ctx}_{i:06d}" for i in range(len(obs_t))]
    adata = ad.AnnData(X.astype(np.float32), obs=obs)
    adata.var_names = gene_names
    if mode != "zero":
        log(f"  [{ctx}] coverage {covered}/{len(targets)}; {adata.shape} in {time.time()-t0:.0f}s")
    else:
        log(f"  [{ctx}] zero-mode; {adata.shape} in {time.time()-t0:.0f}s")
    return adata


def build_submission(
    out_path: str | Path,
    *,
    mode: str = "v0",
    corpora: list[str] | None = None,
    contexts: tuple[str, ...] = ("A", "B", "C"),
    shrink: float = 0.7,
    max_genes: int = 3000,
    seed: int = 0,
    require_significance: bool = True,
    generator: str = "bootstrap",
    top_k: int = 0,
    tail_damp: float = 1.0,
    target_half_sat: float = 0.0,
    corpus_weights: dict | None = None,
) -> Path:
    corpora = corpora or ["replogle_k562_gwps"]
    gene_names = load_axis()
    targets = load_panel()
    log(f"panel {len(targets)} targets x {len(contexts)} contexts; axis {gene_names.shape[0]} genes")
    from anndata.experimental import concat_on_disk
    import h5py
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    sig_dir = Path.home()/"vcc-data/signatures"
    config = {"mode": mode, "corpora": corpora, "contexts": list(contexts), "shrink": shrink,
              "max_genes": max_genes, "seed": seed, "require_significance": require_significance,
              "generator": generator, "top_k": top_k, "tail_damp": tail_damp,
              "target_half_sat": target_half_sat, "corpus_weights": corpus_weights or {}}
    identity = {"config": config, "sources": [file_identity(sig_dir/f"{c}.de.parquet") for c in corpora],
                "controls": [file_identity(CHALLENGE/f"context_{c}.h5ad") for c in contexts],
                "axis": file_identity(CHALLENGE/"gene_names.csv"), "panel": file_identity(CHALLENGE/"pert_counts.csv"),
                "implementation": {str(p): file_identity(p)["sha256"] for p in [Path(__file__),
                  Path(__file__).parents[1]/"backbone/library.py", Path(__file__).parents[1]/"engine/generate.py",
                  Path(__file__).parents[1]/"engine/calibrated.py", Path(__file__).parents[1]/"engine/gpu.py", Path(__file__).parents[1]/"provenance.py"]}}
    parts_root = out_path.parent/("parts-"+digest(identity)[:16])
    parts_root.mkdir(exist_ok=True)
    marker = out_path.with_suffix(".complete.json")
    if cache_valid(marker, identity):
        return out_path
    library = TransferLibrary(corpora, targets, sig_dir, corpus_weights=corpus_weights or {})
    parts = []
    for ctx in contexts:
        part_path = parts_root/f"{ctx}.h5ad"
        part_identity = {"parent": identity, "context": ctx}
        part_marker = part_path.with_suffix(".complete.json")
        if not cache_valid(part_marker, part_identity):
            part = build_context(ctx, targets, gene_names, corpora=corpora, mode=mode, shrink=shrink,
                                 max_genes=max_genes, seed=seed, require_significance=require_significance,
                                 generator=generator, top_k=top_k, tail_damp=tail_damp,
                                 target_half_sat=target_half_sat, library=library)
            part.write_h5ad(part_path)
            del part
            gc.collect()
            complete(part_marker, part_identity, [part_path])
        parts.append(str(part_path))
    temporary = out_path.with_suffix(".partial.h5ad")
    concat_on_disk(parts, str(temporary), join="inner", merge="same", max_loaded_elems=5_000_000)
    metadata = ad.read_h5ad(temporary, backed="r")
    try:
        if list(metadata.var_names) != list(gene_names):
            raise ValueError("Disk assembly changed the gene axis")
        counts = metadata.obs.groupby(["context","target_gene"], observed=True).size()
        if len(counts) != len(contexts)*len(targets) or not (counts == 400).all():
            raise ValueError("Incorrect context/target cell counts")
        shape = metadata.shape
    finally:
        metadata.file.close()
    with h5py.File(temporary) as f:
        entries = f["X/data"].shape[0]
        if entries > 4_750_000_000:
            raise ValueError("Submission exceeds stored-entry cap")
    temporary.replace(out_path)
    atomic_json(out_path.with_suffix(".config.json"), {"identity": identity, "shape": shape, "stored_entries": entries})
    complete(marker, identity, [out_path, out_path.with_suffix(".config.json")])
    log(f"wrote {out_path}; shape {shape}; stored entries {entries:,}")
    return out_path


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("out")
    p.add_argument("--mode", default="v0", choices=["v0", "zero"])
    p.add_argument("--corpora", default="replogle_k562_gwps")
    p.add_argument("--shrink", type=float, default=0.7)
    p.add_argument("--max-genes", type=int, default=3000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--full-effects", action="store_true")
    p.add_argument("--generator", choices=["bootstrap", "calibrated", "gpu"], default="bootstrap")
    p.add_argument("--top-k", type=int, default=0)
    p.add_argument("--tail-damp", type=float, default=1.0)
    p.add_argument("--target-half-sat", type=float, default=0.0)
    a = p.parse_args()
    build_submission(
        a.out, mode=a.mode, corpora=a.corpora.split(","), shrink=a.shrink,
        max_genes=a.max_genes, seed=a.seed, require_significance=not a.full_effects,
        generator=a.generator, top_k=a.top_k, tail_damp=a.tail_damp,
        target_half_sat=a.target_half_sat,
    )
