"""Official paired test of a disjoint Nadig-Jurkat generic response.

The generic is estimated from non-challenge Nadig targets and its strength (0.75)
was selected on a disjoint hash-test set of non-challenge Nadig targets. It can
change only the per-cell sign and call ranking; L1-optimal magnitudes, intervention
genes, and the independently controlled pooled head are preserved.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np

from emission_probe import parse_arm, run
from jurkat_s8b_fusion_official import FIXTURE, SCORER
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
GENERIC = DATA / "campaign/20261008/nadig_generic_holdout/generic.npz"
GENERIC_REPORT = DATA / "campaign/20261008/nadig_generic_holdout/report.json"
BASE_ROOT = DATA / "campaign/20261008/jurkat_fusion_program/dualhead_mean080_test"
BASE_EFFECT = BASE_ROOT / "effects/dual_all_m0p80_c0p65_b0p65.npz"
DEFAULT_OUT = DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_test"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--lambda", dest="strength", type=float, default=0.75)
    parser.add_argument("--seeds", default="0,1")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    holdout = json.loads(GENERIC_REPORT.read_text())
    selected = max(holdout["arms"].items(),
                   key=lambda item: item[1]["de_macro_sign"])[0]
    expected = f"soft_l{args.strength:g}"
    if selected != expected:
        raise ValueError(f"Strength {args.strength} was not the disjoint-holdout winner {selected}")

    with np.load(BASE_EFFECT) as base:
        arrays = {key: base[key].copy() for key in base.files}
    with np.load(GENERIC) as source:
        generic_genes = source["genes"].astype(str)
        generic = source["generic"].astype(np.float64)
    targets = arrays["targets"].astype(str)
    genes = arrays["genes"].astype(str)
    pos = {gene: index for index, gene in enumerate(generic_genes)}
    cols = np.array([pos.get(gene, -1) for gene in genes], dtype=np.int64)
    direction = np.zeros(len(genes), dtype=np.float64)
    present = cols >= 0
    direction[present] = generic[cols[present]]
    direction /= max(float(np.linalg.norm(direction)), 1e-12)

    base_cell = arrays["lfc"].astype(np.float64)
    base_call = arrays["call_lfc"].astype(np.float64)
    row_norm = np.linalg.norm(base_call, axis=1, keepdims=True)
    blended_call = base_call + args.strength * row_norm * direction[None, :]
    cell = np.sign(blended_call) * np.abs(base_cell)
    own = {gene: index for index, gene in enumerate(genes)}
    for row, target in enumerate(targets):
        if target in own:
            col = own[target]
            cell[row, col] = base_cell[row, col]
            blended_call[row, col] = base_call[row, col]

    effects = args.out / "effects"
    effects.mkdir(exist_ok=True)
    tag = f"m080_generic_l{args.strength:g}".replace(".", "p")
    effect = effects / f"{tag}.npz"
    np.savez_compressed(effect, **{**arrays, "lfc": cell, "call_lfc": blended_call})
    flips = np.sign(cell) != np.sign(base_cell)
    live = base_cell != 0
    config = {
        "base": file_identity(BASE_EFFECT),
        "generic": file_identity(GENERIC),
        "generic_report": file_identity(GENERIC_REPORT),
        "strength": args.strength,
        "selection": "maximum DE macro sign on disjoint non-challenge Nadig hash-test targets",
        "sign_flip_fraction_live": float(np.mean(flips[live])),
        "magnitude_max_abs_change": float(np.max(np.abs(np.abs(cell) - np.abs(base_cell)))),
        "bulk_max_abs_change": 0.0,
        "own_gene_max_abs_change": float(max(
            [abs(cell[row, own[target]] - base_cell[row, own[target]])
             for row, target in enumerate(targets) if target in own] or [0.0]
        )),
    }
    atomic_json(effects / "config.json", config)

    old_results = json.loads((BASE_ROOT / "results.json").read_text())
    base_by_seed = {row["seed"]: row for row in old_results
                    if row["variant"] == "s8c_twin"}
    program_by_seed = {row["seed"]: row for row in old_results
                       if row["variant"] == "dual_all_m0p80_c0p65_b0p65"}
    results = []
    paired = []
    for seed in [int(value) for value in args.seeds.split(",")]:
        spec = (f"{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                f"pool:visible,seed:{seed},bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
        result = run(parse_arm(spec), FIXTURE, args.out / "runs", effect, SCORER)
        results.append({"variant": tag, "seed": seed, **result})
        base = base_by_seed[seed]
        program = program_by_seed[seed]
        paired.append({
            "variant": tag,
            "seed": seed,
            **{f"delta_s8c_{key}": result[key] - base[key]
               for key in ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")},
            **{f"delta_program_{key}": result[key] - program[key]
               for key in ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")},
        })
        atomic_json(args.out / "results.json", results)
        atomic_json(args.out / "paired.json", paired)
    print(json.dumps({"config": config, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
