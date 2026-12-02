"""Select Jurkat generic strength on the fixed validation-target fixture.

The 20-target test fixture is not read here. All strengths preserve per-cell
magnitudes, intervention genes, and the separately validated pooled head.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np

from emission_probe import parse_arm, run
from jurkat_dualhead_validation import validation_fixture
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
GENERIC = DATA / "campaign/20261008/nadig_generic_holdout/generic.npz"
BASE_EFFECT = (DATA / "campaign/20261008/jurkat_fusion_program/dualhead_validation/effects"
               / "dual_m0p80_c0p65.npz")
DEFAULT_OUT = DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_validation"
METRICS = ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")


def candidate(arrays: dict[str, np.ndarray], direction: np.ndarray,
              strength: float) -> dict[str, np.ndarray]:
    targets = arrays["targets"].astype(str)
    genes = arrays["genes"].astype(str)
    cell = arrays["lfc"].astype(np.float64)
    calls = arrays["call_lfc"].astype(np.float64)
    blended = calls + strength * np.linalg.norm(calls, axis=1, keepdims=True) * direction[None, :]
    signed = np.sign(blended) * np.abs(cell)
    positions = {gene: index for index, gene in enumerate(genes)}
    for row, target in enumerate(targets):
        if target in positions:
            col = positions[target]
            signed[row, col] = cell[row, col]
            blended[row, col] = calls[row, col]
    return {**arrays, "lfc": signed, "call_lfc": blended}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--strengths", default="0,0.25,0.5,0.75,1,1.25,1.5")
    parser.add_argument("--seed", type=int, default=0)
    args = parser.parse_args()
    strengths = [float(value) for value in args.strengths.split(",")]
    if strengths != sorted(set(strengths)) or strengths[0] != 0:
        raise ValueError("Strengths must be unique, increasing, and begin at zero")
    args.out.mkdir(parents=True, exist_ok=True)

    with np.load(BASE_EFFECT) as source:
        arrays = {key: source[key].copy() for key in source.files}
    targets = arrays["targets"].astype(str)
    genes = arrays["genes"].astype(str)
    fixture = validation_fixture(args.out / "fixture_validation32", targets.tolist())

    with np.load(GENERIC) as source:
        generic_genes = source["genes"].astype(str)
        generic = source["generic"].astype(np.float64)
    positions = {gene: index for index, gene in enumerate(generic_genes)}
    direction = np.zeros(len(genes), dtype=np.float64)
    present = np.array([gene in positions for gene in genes])
    direction[present] = generic[[positions[gene] for gene in genes[present]]]
    direction /= max(float(np.linalg.norm(direction)), 1e-12)

    effects = args.out / "effects"
    effects.mkdir(exist_ok=True)
    results = []
    for strength in strengths:
        tag = f"generic_l{strength:g}".replace(".", "p")
        effect = effects / f"{tag}.npz"
        np.savez_compressed(effect, **candidate(arrays, direction, strength))
        spec = (f"{tag}_seed{args.seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                f"pool:visible,seed:{args.seed},bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
        score = run(parse_arm(spec), fixture, args.out / "runs", effect, args.out / "scorer")
        results.append({"variant": tag, "strength": strength, "seed": args.seed, **score})
        atomic_json(args.out / "results.json", results)

    baseline = results[0]
    paired = [
        {"variant": result["variant"], "strength": result["strength"],
         **{f"delta_{metric}": result[metric] - baseline[metric] for metric in METRICS}}
        for result in results[1:]
    ]
    selected = max(results, key=lambda result: result["overall"])
    selection = {
        "criterion": "maximum official six-member overall on the 32-target validation fixture",
        "selected_strength": selected["strength"],
        "selected_variant": selected["variant"],
        "validation_overall": selected["overall"],
        "baseline_overall": baseline["overall"],
        "delta_overall": selected["overall"] - baseline["overall"],
        "fixed_20_target_test_opened": False,
        "strengths": strengths,
        "inputs": {"base": file_identity(BASE_EFFECT), "generic": file_identity(GENERIC)},
    }
    atomic_json(args.out / "paired.json", paired)
    atomic_json(args.out / "selection.json", selection)
    print(json.dumps({"selection": selection, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
