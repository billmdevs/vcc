"""Build the calibrated context-A prefix for the disk-bounded S12 candidate."""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import anndata as ad

from build_from_effects import write_context_part
from vcc26 import challenge
from vcc26.provenance import file_identity


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("effects_dir", type=Path)
    parser.add_argument("bulk_effects_dir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    args.output.parent.mkdir(parents=True, exist_ok=True)

    targets = list(challenge.panel())
    genes = challenge.axis().astype(str)
    identity = {
        "stage": "S12-A",
        "effect": file_identity(args.effects_dir / "A.npz"),
        "bulk_effect": file_identity(args.bulk_effects_dir / "A.npz"),
        "emitter": {
            "engine": "emit", "seed": 0, "calls": 12_000,
            "push": 0.6, "grade": 0.9, "carriers": 16,
            "carrier_depth": 1_000_000, "base": "nb",
            "carrier_exempt": 20,
        },
    }
    write_context_part(
        "A", args.effects_dir, targets, genes, "emit", 0,
        args.output, identity, calls=12_000, push=0.6, grade=0.9,
        bulk_effects_dir=args.bulk_effects_dir, bulk_alpha=1.0,
        carriers=16, carrier_depth=1_000_000, base="nb",
        carrier_exempt=20,
    )
    backed = ad.read_h5ad(args.output, backed="r")
    try:
        if backed.shape != (120_000, len(genes)):
            raise ValueError(f"Unexpected A shape {backed.shape}")
        if list(backed.var_names.astype(str)) != list(genes):
            raise ValueError("A gene axis mismatch")
        contexts = set(backed.obs["context"].astype(str))
        if contexts != {"A"}:
            raise ValueError(f"Unexpected A contexts {contexts}")
    finally:
        backed.file.close()
    report = {"output": str(args.output), "shape": [120_000, len(genes)],
              "identity": identity}
    args.output.with_suffix(".a.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
