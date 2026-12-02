"""Build one-factor generic-response probes on top of the E1 effect heads.

E7 changes only context A's per-cell signs using the Nadig/Jurkat generic.
E8 changes only contexts B/C's per-cell signs using the epithelial generic.
All pooled heads and all unaffected per-cell heads are hard-linked to E1 so
their byte identity is explicit and the probes use little additional space.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
import os
from pathlib import Path

import numpy as np

from build_jurkat_s10_effects import GENERIC, load_npz, sha256
from build_s12_effects import add_generic, epithelial_direction
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
BASE_CELL = DATA / "campaign/20261009/cell/s5_kappa115"
BASE_BULK = DATA / "campaign/20261007/blend/s6_cpca02_weak080"
DEFAULT_A_OUT = DATA / "campaign/20261009/e7_a_nadig_generic050"
DEFAULT_BC_OUT = DATA / "campaign/20261009/e8_bc_epithelial010"


def link_exact(source: Path, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if sha256(source) != sha256(destination):
            raise FileExistsError(f"refusing to replace non-identical {destination}")
        return
    os.link(source, destination)


def save_changed(source_path: Path, destination: Path, direction: np.ndarray,
                 strength: float) -> dict:
    base = load_npz(source_path)
    targets = base["targets"].astype(str)
    genes = base["genes"].astype(str)
    calls = base.get("call_lfc", base["lfc"]).astype(np.float64)
    cell, changed_calls, report = add_generic(
        base["lfc"].astype(np.float64), calls, direction, strength, targets, genes
    )
    destination.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(destination, **{
        **base,
        "lfc": cell.astype(base["lfc"].dtype),
        "call_lfc": changed_calls.astype(base.get("call_lfc", base["lfc"]).dtype),
    })
    return report


def audit_variant(out: Path, changed_contexts: set[str]) -> dict:
    report: dict[str, dict] = {"cell": {}, "bulk": {}}
    for context in "ABC":
        for head, base_dir in (("cell", BASE_CELL), ("bulk", BASE_BULK)):
            base = base_dir / f"{context}.npz"
            candidate = out / head / f"{context}.npz"
            equal = sha256(base) == sha256(candidate)
            report[head][context] = {
                "base_sha256": sha256(base),
                "candidate_sha256": sha256(candidate),
                "byte_equal": equal,
                "same_inode": os.path.samefile(base, candidate),
            }
            should_change = head == "cell" and context in changed_contexts
            if equal == should_change:
                raise AssertionError(
                    f"{out.name} {head}/{context}: expected change={should_change}, equal={equal}"
                )
    return report


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--a-out", type=Path, default=DEFAULT_A_OUT)
    parser.add_argument("--bc-out", type=Path, default=DEFAULT_BC_OUT)
    args = parser.parse_args()

    base_a = load_npz(BASE_CELL / "A.npz")
    genes = base_a["genes"].astype(str)
    with np.load(GENERIC) as source:
        if not np.array_equal(source["genes"].astype(str), genes):
            raise ValueError("Nadig generic axis differs from E1")
        nadig = source["generic"].astype(np.float64)
    epithelial = epithelial_direction(genes)

    reports: dict[str, dict] = {}
    a_report = save_changed(BASE_CELL / "A.npz", args.a_out / "cell/A.npz", nadig, 0.5)
    for context in "BC":
        link_exact(BASE_CELL / f"{context}.npz", args.a_out / "cell" / f"{context}.npz")
    for context in "ABC":
        link_exact(BASE_BULK / f"{context}.npz", args.a_out / "bulk" / f"{context}.npz")
    reports["E7"] = {
        "design": "only A per-cell signs receive Nadig/Jurkat generic strength 0.50",
        "changed": {"A": a_report},
        "audit": audit_variant(args.a_out, {"A"}),
    }

    link_exact(BASE_CELL / "A.npz", args.bc_out / "cell/A.npz")
    bc_reports = {}
    for context in "BC":
        base = load_npz(BASE_CELL / f"{context}.npz")
        if not np.array_equal(base["genes"].astype(str), genes):
            raise ValueError(f"{context} gene axis differs from E1 A")
        bc_reports[context] = save_changed(
            BASE_CELL / f"{context}.npz", args.bc_out / "cell" / f"{context}.npz",
            epithelial, 0.1,
        )
    for context in "ABC":
        link_exact(BASE_BULK / f"{context}.npz", args.bc_out / "bulk" / f"{context}.npz")
    reports["E8"] = {
        "design": "only B/C per-cell signs receive epithelial generic strength 0.10",
        "changed": bc_reports,
        "audit": audit_variant(args.bc_out, {"B", "C"}),
    }

    inputs = {
        "base_cell": str(BASE_CELL),
        "base_bulk": str(BASE_BULK),
        "nadig_generic": file_identity(GENERIC),
        "renderer_target_B_claim": 0.92,
    }
    for label, out in (("E7", args.a_out), ("E8", args.bc_out)):
        manifest = {"label": label, "inputs": inputs, **reports[label]}
        atomic_json(out / "config.json", manifest)
    print(json.dumps(reports, indent=2))


if __name__ == "__main__":
    main()
