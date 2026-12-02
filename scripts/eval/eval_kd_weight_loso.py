"""Leakage-safe evaluation of per-target knockdown weighting.

For each public truth screen, every source from the truth's cell-line family is
excluded.  The remaining production sources are fused with the same destination
re-expression and split-half shrinkage used by the pooled production head.  The
only swept variable is the per-source, per-target weight derived from that
source's own on-target knockdown.

Two missing-knockdown policies are evaluated:

* ``neutral`` matches E5: an unmeasurable target keeps weight one.
* ``floor`` treats an unmeasurable target as failed and gives it the floor weight.

No challenge truth or leaderboard result is used to select a weight.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from robust_fusion_loso import EXTENDED, LINE, CORE, destination_effect, incumbent, score
from vcc26.pooled_fusion import (
    TS,
    fuse,
    knockdown_factor,
    load_source,
    reexpress,
    se_shrink,
)


DATA = DATA_ROOT


def with_missing_policy(source, policy: str):
    if policy == "neutral":
        return source
    if policy != "floor":
        raise ValueError(policy)
    ontarget = np.asarray(source.ontarget, dtype=np.float64).copy()
    ontarget[~np.isfinite(ontarget)] = -0.5
    return replace(source, ontarget=ontarget)


def diagnostics(sources, weights, scale: float) -> dict:
    values = []
    by_source = {}
    for source in sources:
        factor = knockdown_factor(source, scale)
        values.extend(factor.tolist())
        by_source[source.name] = {
            "n": int(len(factor)),
            "mean": float(np.mean(factor)),
            "median": float(np.median(factor)),
            "floor_share": float(np.mean(factor <= 0.0500001)),
            "base_weight": float(weights[source.name]),
        }
    values = np.asarray(values, dtype=np.float64)
    return {
        "weight_mean": float(np.mean(values)),
        "weight_median": float(np.median(values)),
        "weight_floor_share": float(np.mean(values <= 0.0500001)),
        "weight_by_source": by_source,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--truths",
        default=(
            "replogle_k562_gwps,viperturb_k562,orion_hct116,"
            "orion_hek293t,kolf2026,tcell_rest,whitehead_h1,"
            "vcc2025_h1_full,telohaec_schnitzler"
        ),
    )
    parser.add_argument("--sources", choices=["core", "extended"], default="core")
    parser.add_argument("--scales", default="0,0.5,1,1.5,2,3")
    parser.add_argument("--missing", default="neutral,floor")
    parser.add_argument("--lams", default="0.35,0.5,0.65,1")
    parser.add_argument("--se-shrink", type=float, default=1.5)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    panel = pd.read_csv(DATA / "challenge2026/pert_counts.csv").target_gene.astype(str).to_numpy()
    genes = pd.read_csv(DATA / "challenge2026/gene_names.csv").iloc[:, 0].astype(str).to_numpy()
    panel_mask = np.isin(genes, panel)
    configured = CORE if args.sources == "core" else EXTENDED
    scales = [float(value) for value in args.scales.split(",")]
    policies = args.missing.split(",")
    lambdas = [float(value) for value in args.lams.split(",")]
    records = []

    for truth_name in args.truths.split(","):
        truth = load_source(truth_name, panel, genes, center=False)
        if len(truth.rows) < 10:
            print(f"skip {truth_name}: only {len(truth.rows)} panel targets", flush=True)
            continue
        line = LINE[truth_name]
        truth_targets = panel[truth.rows]
        inc = incumbent(truth, line, truth_targets)
        keep = truth.measured & ~panel_mask
        base = np.log1p(TS * truth.control)

        raw_sources = []
        weights = {}
        for name, weight in configured.items():
            if LINE[name] == line:
                continue
            source = load_source(name, panel, genes, center=True)
            source = reexpress(source, truth.control, "sens")
            if args.se_shrink > 0:
                source = se_shrink(source, args.se_shrink)
            raw_sources.append(source)
            weights[name] = weight

        for policy in policies:
            sources = [with_missing_policy(source, policy) for source in raw_sources]
            for scale in scales:
                if scale == 0 and policy != policies[0]:
                    continue
                fused, den = fuse(
                    sources,
                    weights,
                    len(panel),
                    len(genes),
                    kd_scale=scale,
                )
                effect = destination_effect(fused[truth.rows], base)
                diag = diagnostics(sources, weights, scale)
                for metrics in score(inc, effect, truth, keep, lambdas):
                    record = {
                        "truth": truth_name,
                        "line": line,
                        "n_truth": int(len(truth.rows)),
                        "sources": args.sources,
                        "se_shrink": args.se_shrink,
                        "missing": policy,
                        "kd_scale": scale,
                        "covered_targets": int((den[truth.rows] > 0).any(axis=1).sum()),
                        **diag,
                        **metrics,
                    }
                    records.append(record)
                    printable = {k: v for k, v in record.items() if k != "weight_by_source"}
                    print(json.dumps(printable), flush=True)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1) + "\n")

    frame = pd.DataFrame([{k: v for k, v in row.items() if k != "weight_by_source"} for row in records])
    baseline = (
        frame[frame.kd_scale == 0][["truth", "lam", "C", "pds"]]
        .rename(columns={"C": "C0", "pds": "pds0"})
    )
    compared = frame.merge(baseline, on=["truth", "lam"], how="left")
    compared["dC"] = compared.C - compared.C0
    compared["dpds"] = compared.pds - compared.pds0
    summary = (
        compared.groupby(["missing", "kd_scale", "lam"], as_index=False)
        .agg(
            truths=("truth", "nunique"),
            mean_C=("C", "mean"),
            mean_pds=("pds", "mean"),
            mean_dC=("dC", "mean"),
            median_dC=("dC", "median"),
            mean_dpds=("dpds", "mean"),
            median_dpds=("dpds", "median"),
            C_wins=("dC", lambda x: int((x > 0).sum())),
            pds_wins=("dpds", lambda x: int((x > 0).sum())),
        )
        .sort_values(["lam", "mean_dC", "mean_dpds"], ascending=[True, False, False])
    )
    summary_path = args.out.with_suffix(".summary.csv")
    summary.to_csv(summary_path, index=False)
    print(f"wrote {args.out}", flush=True)
    print(f"wrote {summary_path}", flush=True)
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
