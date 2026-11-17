"""Capture and verify the S12 A prefix, then audit the full sparse matrix."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np

from vcc26 import challenge


CHUNK = 5_000_000


def digest_prefix(dataset: h5py.Dataset, length: int) -> str:
    digest = hashlib.sha256()
    for start in range(0, length, CHUNK):
        values = np.ascontiguousarray(dataset[start:min(start + CHUNK, length)])
        digest.update(values.tobytes())
    return digest.hexdigest()


def capture(path: Path, output: Path) -> None:
    with h5py.File(path, "r") as handle:
        record = {
            "rows": int(handle["X/indptr"].shape[0] - 1),
            "entries": int(handle["X/data"].shape[0]),
        }
        if record["rows"] != 120_000:
            raise ValueError(f"A prefix has {record['rows']} rows")
        record["data_sha256"] = digest_prefix(handle["X/data"], record["entries"])
        record["indices_sha256"] = digest_prefix(handle["X/indices"], record["entries"])
        record["indptr_sha256"] = digest_prefix(handle["X/indptr"], record["rows"] + 1)
    output.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps(record, indent=2), flush=True)


def verify(path: Path, prefix_path: Path, output: Path) -> None:
    prefix = json.loads(prefix_path.read_text())
    genes = challenge.axis().astype(str)
    targets = list(challenge.panel())
    backed = ad.read_h5ad(path, backed="r")
    try:
        if backed.shape != (360_000, len(genes)):
            raise ValueError(f"Unexpected shape {backed.shape}")
        if list(backed.var_names.astype(str)) != list(genes):
            raise ValueError("Gene axis mismatch")
        if not backed.obs.index.is_unique:
            raise ValueError("Cell identifiers are not unique")
        sizes = backed.obs.groupby(["context", "target_gene"], observed=True).size()
        if len(sizes) != 3 * len(targets) or not (sizes == 400).all():
            raise ValueError("Incorrect context/target counts")
        contexts = backed.obs["context"].astype(str).value_counts().sort_index().to_dict()
    finally:
        backed.file.close()

    with h5py.File(path, "r") as handle:
        data, indices, indptr = handle["X/data"], handle["X/indices"], handle["X/indptr"]
        entries = int(data.shape[0])
        if int(indices.shape[0]) != entries or int(indptr[-1]) != entries:
            raise ValueError("Inconsistent CSR lengths")
        if not np.all(indptr[1:] >= indptr[:-1]):
            raise ValueError("CSR indptr is not monotone")
        prefix_ok = {
            "data": digest_prefix(data, prefix["entries"]) == prefix["data_sha256"],
            "indices": digest_prefix(indices, prefix["entries"]) == prefix["indices_sha256"],
            "indptr": digest_prefix(indptr, prefix["rows"] + 1) == prefix["indptr_sha256"],
        }
        if not all(prefix_ok.values()):
            raise ValueError(f"A prefix changed: {prefix_ok}")
        minimum, maximum = np.inf, -np.inf
        nonfinite = fractional = bad_indices = 0
        for start in range(0, entries, CHUNK):
            stop = min(start + CHUNK, entries)
            values, cols = data[start:stop], indices[start:stop]
            minimum = min(minimum, float(values.min(initial=np.inf)))
            maximum = max(maximum, float(values.max(initial=-np.inf)))
            nonfinite += int((~np.isfinite(values)).sum())
            fractional += int((values != np.floor(values)).sum())
            bad_indices += int(((cols < 0) | (cols >= len(genes))).sum())
        if minimum < 0 or maximum > 1_000_000 or nonfinite or fractional or bad_indices:
            raise ValueError("Stored count/index audit failed")

    report = {
        "shape": [360_000, len(genes)], "contexts": contexts,
        "targets": len(targets), "cells_per_context_target": 400,
        "stored_entries": entries, "minimum_count": minimum,
        "maximum_count": maximum, "nonfinite_values": nonfinite,
        "fractional_values": fractional, "out_of_range_indices": bad_indices,
        "a_prefix": prefix, "a_prefix_equal": prefix_ok,
    }
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest="command", required=True)
    capture_parser = subparsers.add_parser("capture")
    capture_parser.add_argument("candidate", type=Path)
    capture_parser.add_argument("output", type=Path)
    verify_parser = subparsers.add_parser("verify")
    verify_parser.add_argument("candidate", type=Path)
    verify_parser.add_argument("prefix", type=Path)
    verify_parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.command == "capture":
        capture(args.candidate, args.output)
    else:
        verify(args.candidate, args.prefix, args.output)


if __name__ == "__main__":
    main()
