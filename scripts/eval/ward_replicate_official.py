"""Score the frozen replicate-supervised call ordering on official local fixtures.

This script cannot build or submit a challenge artifact.  It loads the two models
selected by ``ward_replicate_confidence.py``, deploys only ``call_lfc`` ordering,
and compares paired seeds with the incumbent profile held bit-identical.
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path
from types import SimpleNamespace

import joblib
import numpy as np

from emission_probe import parse_arm, run
from ward_official import DATA, LOC
from ward_replicate_confidence import deploy
from vcc26.provenance import atomic_json, file_identity


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--model-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--seeds", default="0,1")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    selection = json.loads((args.model_dir / "result.json").read_text())
    if selection.get("decision") != "internal_gate_pass; official fixture scoring required":
        raise ValueError("replicate-confidence model did not pass its internal gate")
    gamma = float(selection["selected"]["gamma"])
    models = [joblib.load(args.model_dir / f"guide{i}_model.joblib") for i in (0, 1)]

    specifications = []
    paths = {}
    for context, (fixture_rel, _scorer_rel, previous_rel) in LOC.items():
        fixture = DATA / fixture_rel
        source = DATA / previous_rel / "baseline.npz"
        output = args.out / "effects" / context / "candidate.npz"
        specifications.append(f"{context}={fixture}={source}={output}")
        paths[context] = output
    deployments = deploy(SimpleNamespace(deploy=specifications), models, None, gamma)

    experiment = {
        "purpose": "local official-fixture confirmation only; no board artifact or submission path",
        "selection": file_identity(args.model_dir / "result.json"),
        "models": [file_identity(args.model_dir / f"guide{i}_model.joblib") for i in (0, 1)],
        "gamma": gamma,
        "seeds": [int(seed) for seed in args.seeds.split(",")],
        "deployments": deployments,
        "script": file_identity(__file__),
    }
    atomic_json(args.out / "experiment.json", experiment)

    records = []
    for context, (fixture_rel, scorer_rel, previous_rel) in LOC.items():
        fixture, scorer, previous = (DATA / value for value in (fixture_rel, scorer_rel, previous_rel))
        candidate = paths[context]
        with np.load(previous / "baseline.npz") as baseline, np.load(candidate) as changed:
            if not np.array_equal(baseline["lfc"], changed["lfc"]):
                raise AssertionError(f"{context}: prediction profile changed")
            if not np.array_equal(np.sign(baseline["lfc"]), np.sign(changed["call_lfc"])):
                raise AssertionError(f"{context}: call sign changed")
        for seed in experiment["seeds"]:
            for variant, work, effect in (
                ("baseline", previous, previous / "baseline.npz"),
                ("candidate", args.out / "scores" / context, candidate),
            ):
                arm = parse_arm(
                    f"{variant}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,"
                    f"grade:.9,pool:visible,seed:{seed}"
                )
                score = run(arm, fixture, work, effect, scorer)
                records.append({"context": context, "variant": variant, "seed": seed, **score})
                atomic_json(args.out / "results.json", records)

    summary = []
    members = ["overall", "pds", "mse", "nmae", "fid", "reach", "jac"]
    for context in LOC:
        base = [r for r in records if r["context"] == context and r["variant"] == "baseline"]
        candidate = [r for r in records if r["context"] == context and r["variant"] == "candidate"]
        delta = {
            member: float(np.mean([r[member] for r in candidate]) - np.mean([r[member] for r in base]))
            for member in members
        }
        summary.append({
            "context": context,
            "baseline": float(np.mean([r["overall"] for r in base])),
            "candidate": float(np.mean([r["overall"] for r in candidate])),
            "delta": delta,
        })
    decision = {
        "mean_overall_delta": float(np.mean([row["delta"]["overall"] for row in summary])),
        "min_context_delta": float(min(row["delta"]["overall"] for row in summary)),
        "pds_mse_bit_identical": all(
            row["delta"]["pds"] == 0.0 and row["delta"]["mse"] == 0.0 for row in summary
        ),
    }
    decision["promote"] = (
        decision["mean_overall_delta"] >= 0.01
        and decision["min_context_delta"] > 0.0
        and decision["pds_mse_bit_identical"]
    )
    atomic_json(args.out / "summary.json", {"contexts": summary, "decision": decision})
    print(json.dumps({"contexts": summary, "decision": decision}, indent=2), flush=True)


if __name__ == "__main__":
    main()
