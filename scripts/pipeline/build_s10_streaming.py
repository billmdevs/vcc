"""Append deterministic S8c-compatible B/C blocks to the calibrated S10 A block.

The ordinary three-part builder needs enough disk for all context parts plus the
combined H5AD. This builder instead extends a *copy* of the already calibrated A
H5AD one context at a time. After every successful append it rewrites ``obs`` so
the file remains a valid, resumable AnnData artifact.
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import gc
import json
import shutil
from pathlib import Path

import anndata as ad
from anndata._io.specs import write_elem
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from build_from_effects import build_context, load_effects
from vcc26 import challenge
from vcc26.provenance import file_identity


N_CELLS = 400
STORED_ENTRY_CAP = 4_750_000_000
WRITE_CHUNK = 5_000_000


def load_block(context: str, effects_dir: Path, bulk_effects_dir: Path,
               targets: list[str], genes: np.ndarray) -> ad.AnnData:
    effect_path = effects_dir / f"{context}.npz"
    lfc = load_effects(effect_path, targets, genes)
    with np.load(effect_path, allow_pickle=False) as source:
        call_lfc = (load_effects(effect_path, targets, genes, key="call_lfc")
                    if "call_lfc" in source.files else None)
    bulk_lfc = load_effects(bulk_effects_dir / f"{context}.npz", targets, genes)
    return build_context(
        context, lfc, targets, genes, "emit", 0,
        calls=12_000, push=0.6, grade=0.9,
        bulk_lfc=bulk_lfc, carriers=16, carrier_depth=1_000_000,
        base="nb", carrier_exempt=20, call_lfc=call_lfc,
    )


def normalized_obs(obs: pd.DataFrame, targets: list[str],
                   contexts: list[str]) -> pd.DataFrame:
    result = obs[["target_gene", "context"]].copy()
    result["target_gene"] = pd.Categorical(
        result["target_gene"].astype(str), categories=targets
    )
    result["context"] = pd.Categorical(
        result["context"].astype(str), categories=contexts
    )
    return result


def inspect(path: Path, targets: list[str], genes: np.ndarray) -> tuple[pd.DataFrame, list[str]]:
    backed = ad.read_h5ad(path, backed="r")
    try:
        if list(backed.var_names.astype(str)) != list(genes):
            raise ValueError("Candidate gene axis differs from the active challenge")
        obs = backed.obs.copy()
        contexts = list(dict.fromkeys(obs["context"].astype(str).tolist()))
        sizes = obs.groupby(["context", "target_gene"], observed=True).size()
        if len(sizes) != len(contexts) * len(targets) or not (sizes == N_CELLS).all():
            raise ValueError("Candidate does not have 400 cells for every present context/target")
        if backed.shape != (len(contexts) * len(targets) * N_CELLS, len(genes)):
            raise ValueError(f"Unexpected candidate shape {backed.shape}")
        return obs, contexts
    finally:
        backed.file.close()


def write_slice(dataset: h5py.Dataset, start: int, values: np.ndarray) -> None:
    for offset in range(0, len(values), WRITE_CHUNK):
        stop = min(offset + WRITE_CHUNK, len(values))
        dataset[start + offset:start + stop] = values[offset:stop]


def append_block(path: Path, block: ad.AnnData, old_obs: pd.DataFrame,
                 targets: list[str], all_contexts: list[str]) -> pd.DataFrame:
    matrix = sp.csr_matrix(block.X, dtype=np.float32)
    matrix.sort_indices()
    old_rows = len(old_obs)
    old_nnz = -1
    with h5py.File(path, "r+") as handle:
        x_group = handle["X"]
        data = x_group["data"]
        indices = x_group["indices"]
        indptr = x_group["indptr"]
        old_nnz = int(data.shape[0])
        if int(indices.shape[0]) != old_nnz or int(indptr.shape[0]) != old_rows + 1:
            raise ValueError("Existing CSR arrays are inconsistent with obs")
        if int(indptr[-1]) != old_nnz:
            raise ValueError("Existing CSR indptr does not end at the data length")
        new_nnz = old_nnz + int(matrix.nnz)
        new_rows = old_rows + int(matrix.shape[0])
        if new_nnz > STORED_ENTRY_CAP:
            raise ValueError(f"Stored-entry cap exceeded: {new_nnz:,}")
        if new_nnz > np.iinfo(indptr.dtype).max:
            raise ValueError(
                f"CSR indptr dtype {indptr.dtype} cannot represent {new_nnz:,} entries"
            )
        free = shutil.disk_usage(path.parent).free
        conservative_need = int(matrix.nnz) * (data.dtype.itemsize + indices.dtype.itemsize)
        conservative_need += (matrix.shape[0] + 1) * indptr.dtype.itemsize + (256 << 20)
        if free < conservative_need:
            raise OSError(
                f"Insufficient free space: {free:,} bytes available, "
                f"{conservative_need:,} conservatively required"
            )

        try:
            data.resize((new_nnz,))
            indices.resize((new_nnz,))
            indptr.resize((new_rows + 1,))
            write_slice(data, old_nnz, matrix.data.astype(data.dtype, copy=False))
            write_slice(indices, old_nnz, matrix.indices.astype(indices.dtype, copy=False))
            tail = matrix.indptr[1:].astype(np.int64) + old_nnz
            indptr[old_rows + 1:new_rows + 1] = tail.astype(indptr.dtype)
            x_group.attrs["shape"] = np.asarray([new_rows, matrix.shape[1]], dtype=np.int64)

            combined = pd.concat([old_obs, block.obs], axis=0)
            combined = normalized_obs(combined, targets, all_contexts)
            del handle["obs"]
            write_elem(handle, "obs", combined)
            handle.flush()
        except Exception:
            data.resize((old_nnz,))
            indices.resize((old_nnz,))
            indptr.resize((old_rows + 1,))
            x_group.attrs["shape"] = np.asarray([old_rows, matrix.shape[1]], dtype=np.int64)
            if "obs" not in handle:
                write_elem(handle, "obs", normalized_obs(old_obs, targets, all_contexts))
            handle.flush()
            raise
    return combined


def validate(path: Path, targets: list[str], genes: np.ndarray,
             expected_contexts: list[str]) -> dict:
    obs, contexts = inspect(path, targets, genes)
    if contexts != expected_contexts:
        raise ValueError(f"Contexts are {contexts}, expected {expected_contexts}")
    if not obs.index.is_unique:
        raise ValueError("Cell identifiers are not unique")
    with h5py.File(path, "r") as handle:
        entries = int(handle["X/data"].shape[0])
        if int(handle["X/indices"].shape[0]) != entries:
            raise ValueError("CSR data and indices lengths differ")
        if int(handle["X/indptr"][-1]) != entries:
            raise ValueError("CSR indptr does not end at stored-entry count")
        if entries > STORED_ENTRY_CAP:
            raise ValueError("Stored-entry cap exceeded")
    return {
        "shape": [len(obs), len(genes)],
        "contexts": contexts,
        "targets": len(targets),
        "cells_per_context_target": N_CELLS,
        "stored_entries": entries,
        "bytes": path.stat().st_size,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("candidate", type=Path,
                        help="copy of the calibrated A H5AD to extend in place")
    parser.add_argument("effects_dir", type=Path)
    parser.add_argument("bulk_effects_dir", type=Path,
                        help="directory containing already alpha-scaled B/C bulk effects")
    parser.add_argument("--contexts", default="B,C")
    args = parser.parse_args()

    genes = challenge.axis().astype(str)
    targets = list(challenge.panel())
    all_contexts = list(challenge.contexts())
    requested = [item.strip() for item in args.contexts.split(",") if item.strip()]
    if any(context not in all_contexts or context == "A" for context in requested):
        raise ValueError("Only active non-A contexts may be appended")

    obs, present = inspect(args.candidate, targets, genes)
    if not present or present[0] != "A":
        raise ValueError(f"Candidate must begin with calibrated A; present={present}")
    for context in requested:
        if context in present:
            print(f"PRESENT {context}", flush=True)
            continue
        expected_prefix = all_contexts[:all_contexts.index(context)]
        if present != expected_prefix:
            raise ValueError(f"Cannot append {context} after contexts {present}")
        print(f"BUILD {context}", flush=True)
        block = load_block(context, args.effects_dir, args.bulk_effects_dir, targets, genes)
        if float(block.X.data.max(initial=0)) > 1_000_000:
            raise ValueError(f"{context} contains a count above the upload cap")
        print(
            f"APPEND {context}: rows={block.n_obs:,}, nnz={block.X.nnz:,}, "
            f"free={shutil.disk_usage(args.candidate.parent).free:,}",
            flush=True,
        )
        obs = append_block(args.candidate, block, obs, targets, all_contexts)
        present.append(context)
        validate(args.candidate, targets, genes, present)
        del block
        gc.collect()
        print(f"DONE {context}", flush=True)

    report = validate(args.candidate, targets, genes, present)
    report["complete"] = present == all_contexts
    report["inputs"] = {
        "effects": [file_identity(args.effects_dir / f"{context}.npz")
                    for context in requested],
        "bulk_effects": [file_identity(args.bulk_effects_dir / f"{context}.npz")
                         for context in requested],
    }
    report["emitter"] = {
        "engine": "emit", "seed": 0, "calls": 12_000, "push": 0.6,
        "grade": 0.9, "carriers": 16, "carrier_depth": 1_000_000,
        "base": "nb", "carrier_exempt": 20,
    }
    report_path = args.candidate.with_suffix(".streaming.json")
    report_path.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
