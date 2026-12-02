"""Select generic-direction coverage at frozen strength 0.50 on validation."""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np

from emission_probe import parse_arm, run
from jurkat_generic_validation import candidate
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
GENERIC = DATA / "campaign/20261008/nadig_generic_holdout/generic.npz"
BASE_EFFECT = (DATA / "campaign/20261008/jurkat_fusion_program/dualhead_validation/effects"
               / "dual_m0p80_c0p65.npz")
FIXTURE = (DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_validation"
           / "fixture_validation32")
SCORER = DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_validation/scorer"
OUT = DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_mask_validation"
METRICS = ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fractions", default="0.25,0.5,0.75,1")
    parser.add_argument("--strength", type=float, default=0.5)
    args = parser.parse_args()
    fractions = [float(value) for value in args.fractions.split(",")]
    if fractions != sorted(set(fractions)) or fractions[-1] != 1.0:
        raise ValueError("Fractions must be unique, increasing, and end at 1")
    OUT.mkdir(parents=True, exist_ok=True)

    with np.load(BASE_EFFECT) as source:
        arrays = {key: source[key].copy() for key in source.files}
    genes = arrays["genes"].astype(str)
    with np.load(GENERIC) as source:
        generic_genes = source["genes"].astype(str)
        generic = source["generic"].astype(np.float64)
    positions = {gene: index for index, gene in enumerate(generic_genes)}
    full = np.zeros(len(genes), dtype=np.float64)
    present = np.array([gene in positions for gene in genes])
    full[present] = generic[[positions[gene] for gene in genes[present]]]
    live = np.flatnonzero(full != 0)

    effects = OUT / "effects"
    effects.mkdir(exist_ok=True)
    results = []
    for fraction in fractions:
        count = max(1, int(np.ceil(fraction * len(live))))
        keep = live[np.argpartition(-np.abs(full[live]), count - 1)[:count]]
        direction = np.zeros_like(full)
        direction[keep] = full[keep]
        direction /= max(float(np.linalg.norm(direction)), 1e-12)
        tag = f"generic_l{args.strength:g}_top{fraction:g}".replace(".", "p")
        effect = effects / f"{tag}.npz"
        np.savez_compressed(effect, **candidate(arrays, direction, args.strength))
        spec = (f"{tag}_seed0=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                "pool:visible,seed:0,bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
        score = run(parse_arm(spec), FIXTURE, OUT / "runs", effect, SCORER)
        results.append({"variant": tag, "fraction": fraction,
                        "kept_genes": count, "seed": 0, **score})
        atomic_json(OUT / "results.json", results)

    baseline = results[-1]
    paired = [
        {"variant": result["variant"], "fraction": result["fraction"],
         "kept_genes": result["kept_genes"],
         **{f"delta_full_{metric}": result[metric] - baseline[metric]
            for metric in METRICS}}
        for result in results[:-1]
    ]
    selected = max(results, key=lambda result: result["overall"])
    selection = {
        "criterion": "maximum official six-member overall on validation",
        "strength": args.strength,
        "selected_fraction": selected["fraction"],
        "selected_variant": selected["variant"],
        "validation_overall": selected["overall"],
        "full_overall": baseline["overall"],
        "delta_vs_full": selected["overall"] - baseline["overall"],
        "fixed_test_opened": False,
        "inputs": {"base": file_identity(BASE_EFFECT), "generic": file_identity(GENERIC)},
    }
    atomic_json(OUT / "paired.json", paired)
    atomic_json(OUT / "selection.json", selection)
    print(json.dumps({"selection": selection, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
