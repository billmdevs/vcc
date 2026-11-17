"""Prospective epithelial-only generic dose test on the HepG2 fixture."""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import json
from pathlib import Path

import numpy as np

from crossfamily_generic_official import BENCH, DATA, build_effect, family_means
from emission_probe import parse_arm, run
from vcc26.provenance import atomic_json, file_identity


OUT = DATA / "campaign/20261008/epithelial_generic_hepg2"
BASE = DATA / "campaign/20261001/confirm_kolf_norm_hepg2/hepg2/baseline.npz"
FIXTURE = DATA / "campaign/20260911/fixtures/hepg2_100"
SCORER = DATA / "campaign/20261001/hepg2_scorer"
FAMILIES = ("HCT116", "HEK293T", "RPE1", "TELOHAEC")
STRENGTHS = (0.0, 0.10, 0.25, 0.40)
METRICS = ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    genes, means = family_means()
    direction = np.mean([means[family] for family in FAMILIES], axis=0)
    effects = OUT / "effects"
    effects.mkdir(exist_ok=True)
    results = []
    for strength in STRENGTHS:
        tag = f"epithelial_l{strength:g}".replace(".", "p")
        effect = effects / f"{tag}.npz"
        build_effect(BASE, genes, direction, strength, effect)
        spec = (f"{tag}_seed0=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                "pool:visible,seed:0,bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
        score = run(parse_arm(spec), FIXTURE, OUT / "runs", effect, SCORER)
        for prediction in (OUT / "runs" / "arms").glob(
                f"{tag}_seed0-*/prediction.h5ad"):
            prediction.unlink()
        results.append({"strength": strength, "seed": 0, **score})
        atomic_json(OUT / "results.json", results)
    baseline = results[0]
    paired = [
        {"strength": row["strength"],
         **{f"delta_{metric}": row[metric] - baseline[metric] for metric in METRICS}}
        for row in results[1:]
    ]
    best = max(results, key=lambda row: row["overall"])
    report = {
        "design": "HepG2 held out; mean generic from four other epithelial families",
        "families": FAMILIES,
        "strengths": STRENGTHS,
        "selected_strength": best["strength"],
        "delta_overall": best["overall"] - baseline["overall"],
        "base": file_identity(BASE),
        "generic_bench": file_identity(BENCH / "report.json"),
        "paired": paired,
    }
    atomic_json(OUT / "report.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
