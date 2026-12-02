"""Score the validation-selected cross of independent Jurkat renderer heads."""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np

from emission_probe import parse_arm, run
from vcc26.provenance import atomic_json


DATA = DATA_ROOT
DEFAULT_OUT = DATA / "campaign/20261008/jurkat_fusion_program/dualhead_validation"


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    p.add_argument("--mean-weight", type=float, default=0.80)
    p.add_argument("--call-weight", type=float, default=0.35)
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()

    effects = a.out / "effects"
    mean_tag = f"dual_m{a.mean_weight:.2f}_c0p65".replace(".", "p")
    call_tag = f"dual_m0p65_c{a.call_weight:.2f}".replace(".", "p")
    with np.load(effects / f"{mean_tag}.npz") as mean_source:
        targets = mean_source["targets"].copy()
        genes = mean_source["genes"].copy()
        lfc = mean_source["lfc"].copy()
        bulk_lfc = mean_source["bulk_lfc"].copy()
    with np.load(effects / f"{call_tag}.npz") as call_source:
        if not (np.array_equal(targets, call_source["targets"])
                and np.array_equal(genes, call_source["genes"])
                and np.array_equal(bulk_lfc, call_source["bulk_lfc"])):
            raise ValueError("Cross-head sources do not share exact metadata and pooled head")
        call_lfc = call_source["call_lfc"].copy()

    tag = f"dual_m{a.mean_weight:.2f}_c{a.call_weight:.2f}".replace(".", "p")
    effect = effects / f"{tag}.npz"
    if not effect.exists():
        np.savez_compressed(effect, targets=targets, genes=genes, lfc=lfc,
                            call_lfc=call_lfc, bulk_lfc=bulk_lfc)
    spec = (f"{tag}_seed{a.seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
            f"pool:visible,seed:{a.seed},bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
    result = run(parse_arm(spec), a.out / "fixture_validation32",
                 a.out / "runs", effect, a.out / "scorer")

    previous = json.loads((a.out / "results.json").read_text())
    base = next(row for row in previous
                if row["variant"] == "baseline" and row["seed"] == a.seed)
    paired = {
        "variant": tag,
        "seed": a.seed,
        **{f"delta_{key}": result[key] - base[key]
           for key in ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")},
    }
    candidates = [row for row in previous if row["variant"] != "baseline"]
    candidates.append({"variant": tag, **result})
    best = max(candidates, key=lambda row: row["overall"])
    fields = best["variant"].split("_")
    mean_weight = float(fields[1][1:].replace("p", "."))
    call_weight = float(fields[2][1:].replace("p", "."))
    selection = {
        "criterion": "maximum official overall among one-factor and cross validation arms",
        "selected": best["variant"],
        "mean_weight": mean_weight,
        "call_weight": call_weight,
        "bulk_weight": 0.65,
        "validation_overall": best["overall"],
        "baseline_overall": base["overall"],
        "delta_overall": best["overall"] - base["overall"],
        "fixed_test_opened": False,
    }
    atomic_json(a.out / "cross_result.json", {"result": result, "paired": paired})
    atomic_json(a.out / "selection.json", selection)
    print(json.dumps({"selection": selection, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
