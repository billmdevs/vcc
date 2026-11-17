"""Streamed structural and prefix-identity audit for the assembled S10 H5AD."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np

from vcc26 import challenge


CHUNK = 5_000_000


def equal_prefix(left: h5py.Dataset, right: h5py.Dataset, length: int) -> bool:
    for start in range(0, length, CHUNK):
        stop = min(start + CHUNK, length)
        if not np.array_equal(left[start:stop], right[start:stop]):
            return False
    return True


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("candidate", type=Path)
    parser.add_argument("a_reference", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()

    genes = challenge.axis().astype(str)
    targets = list(challenge.panel())
    backed = ad.read_h5ad(args.candidate, backed="r")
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

    with h5py.File(args.candidate, "r") as candidate, h5py.File(args.a_reference, "r") as reference:
        data = candidate["X/data"]
        indices = candidate["X/indices"]
        indptr = candidate["X/indptr"][:]
        entries = int(len(data))
        if len(indices) != entries or int(indptr[-1]) != entries:
            raise ValueError("Inconsistent CSR lengths")
        if not np.all(indptr[1:] >= indptr[:-1]):
            raise ValueError("CSR indptr is not monotone")
        minimum = np.inf
        maximum = -np.inf
        nonfinite = 0
        fractional = 0
        bad_indices = 0
        for start in range(0, entries, CHUNK):
            stop = min(start + CHUNK, entries)
            values = data[start:stop]
            cols = indices[start:stop]
            minimum = min(minimum, float(values.min(initial=np.inf)))
            maximum = max(maximum, float(values.max(initial=-np.inf)))
            nonfinite += int((~np.isfinite(values)).sum())
            fractional += int((values != np.floor(values)).sum())
            bad_indices += int(((cols < 0) | (cols >= len(genes))).sum())
        if minimum < 0 or maximum > 1_000_000 or nonfinite or fractional or bad_indices:
            raise ValueError("Stored count/index audit failed")

        ref_entries = int(len(reference["X/data"]))
        prefix_data_equal = equal_prefix(data, reference["X/data"], ref_entries)
        prefix_indices_equal = equal_prefix(indices, reference["X/indices"], ref_entries)
        prefix_indptr_equal = np.array_equal(
            indptr[:len(reference["X/indptr"])], reference["X/indptr"][:]
        )
        if not (prefix_data_equal and prefix_indices_equal and prefix_indptr_equal):
            raise ValueError("Candidate A CSR prefix differs from calibrated A reference")

    report = {
        "shape": [360_000, len(genes)],
        "contexts": contexts,
        "targets": len(targets),
        "cells_per_context_target": 400,
        "stored_entries": entries,
        "minimum_count": minimum,
        "maximum_count": maximum,
        "nonfinite_values": nonfinite,
        "fractional_values": fractional,
        "out_of_range_indices": bad_indices,
        "a_reference_entries": ref_entries,
        "a_prefix_data_equal": prefix_data_equal,
        "a_prefix_indices_equal": prefix_indices_equal,
        "a_prefix_indptr_equal": prefix_indptr_equal,
    }
    args.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
