"""Select DE call budget for the frozen strength-0.50 Jurkat generic."""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

from emission_probe import parse_arm, run
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
EFFECT = (DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_validation/effects"
          / "generic_l0p5.npz")
FIXTURE = (DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_validation"
           / "fixture_validation32")
SCORER = DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_validation/scorer"
OUT = DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_calls_validation"
METRICS = ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--calls", default="0,1000,2000,4000,6000,8284")
    args = parser.parse_args()
    budgets = [int(value) for value in args.calls.split(",")]
    if budgets != sorted(set(budgets)) or budgets[0] != 0:
        raise ValueError("Call budgets must be unique, increasing, and begin at zero")
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for calls in budgets:
        tag = f"generic_l0p5_calls{calls}"
        spec = (f"{tag}_seed0=mode:emit,calls:{calls},push:.6,tail:.05,grade:.9,"
                "pool:visible,seed:0,bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
        score = run(parse_arm(spec), FIXTURE, OUT / "runs", EFFECT, SCORER)
        results.append({"variant": tag, "calls": calls, "seed": 0, **score})
        atomic_json(OUT / "results.json", results)

    incumbent = next(row for row in results if row["calls"] == 8284)
    paired = [
        {"variant": row["variant"], "calls": row["calls"],
         **{f"delta_incumbent_{metric}": row[metric] - incumbent[metric]
            for metric in METRICS}}
        for row in results if row["calls"] != 8284
    ]
    selected = max(results, key=lambda row: row["overall"])
    selection = {
        "criterion": "maximum official six-member overall on validation",
        "selected_calls": selected["calls"],
        "selected_variant": selected["variant"],
        "validation_overall": selected["overall"],
        "incumbent_overall": incumbent["overall"],
        "delta_vs_incumbent": selected["overall"] - incumbent["overall"],
        "fixed_test_opened": False,
        "effect": file_identity(EFFECT),
    }
    atomic_json(OUT / "paired.json", paired)
    atomic_json(OUT / "selection.json", selection)
    print(json.dumps({"selection": selection, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
