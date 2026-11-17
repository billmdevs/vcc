"""Held-out evaluation of Forrest Sheldon's transfer pseudocount family.

This is a direction-only comparison against the current pooled fusion.  Sources,
source pseudo-UMI shrinkage, source centering, weights, incumbent blend, cis boost,
target set, and the current per-target amplitude are frozen.  Only the transfer
pseudocount changes:

    d = mean_s log2((source_perturbed_cpm + c) /
                    (source_control_cpm + c))
    destination_cpm_hat = (destination_control_cpm + c) * 2**d - c

The current pooled-space implementation is algebraically the c=20 member because
log1p(50_000 * share) differences equal log((CPM + 20)/(control_CPM + 20)).
Consequently c=20 is required to reproduce the current baseline numerically.

Public provenance (MIT):
https://github.com/forrestsheldon/virtual-cell-challenge-2026/commit/2c7bef207265110d85afb6b2aa2b705a3903b746
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np

from pooled_eval import BASE_W, LINE, Truth, pds
from vcc26 import pooled_fusion as pf


PROVENANCE = {
    "repository": "https://github.com/forrestsheldon/virtual-cell-challenge-2026",
    "commit": "2c7bef207265110d85afb6b2aa2b705a3903b746",
    "implementation": (
        "https://github.com/forrestsheldon/virtual-cell-challenge-2026/blob/"
        "2c7bef207265110d85afb6b2aa2b705a3903b746/scripts/evaluation/"
        "h1_transfer_regression.py#L35-L91"
    ),
    "validation": (
        "https://github.com/forrestsheldon/virtual-cell-challenge-2026/blob/"
        "2c7bef207265110d85afb6b2aa2b705a3903b746/reports/"
        "donor-pair-pseudocount/README.md#L1-L23"
    ),
    "license": "MIT",
}


def _current_parts(truth: Truth):
    sources = truth.sources(True)
    fused, _ = pf.fuse(sources, BASE_W, len(truth.panel), len(truth.axis))
    agree = np.nan_to_num(pf.agreement(sources, len(truth.panel))[truth.T.rows], nan=0.0)
    fused = np.maximum(truth.base[None, :] + fused[truth.T.rows], 0.0) - truth.base[None, :]
    incumbent = truth.inc
    ni = np.linalg.norm(incumbent, axis=1)
    nf = np.linalg.norm(fused, axis=1)
    live = (ni > 0) & (nf > 0)
    # Freeze this numeric vector for every pseudocount arm, not merely the rule.
    amplitude = nf**0.5 * np.clip(agree, 0.02, None) * (1 + 2 * truth.ess)
    return incumbent, fused, ni, live, amplitude


def _ratio_sources(truth: Truth, c: float):
    old = dict(pf.SPACE)
    try:
        pf.SPACE.update(kind="ratio", eps_cpm=float(c))
        return [
            pf.load_source(name, truth.panel, truth.axis, center=True)
            for name in BASE_W
            if LINE[name] != LINE[truth.name]
        ]
    finally:
        pf.SPACE.clear()
        pf.SPACE.update(old)


def _direction(truth: Truth, c: float):
    sources = _ratio_sources(truth, c)
    log2_ratio, _ = pf.fuse(sources, BASE_W, len(truth.panel), len(truth.axis))
    log2_ratio = log2_ratio[truth.T.rows]
    control_cpm = 1e6 * truth.T.control
    predicted_cpm = np.maximum(
        (control_cpm[None, :] + c) * np.exp2(log2_ratio) - c,
        0.0,
    )
    predicted_share = predicted_cpm / np.maximum(predicted_cpm.sum(axis=1, keepdims=True), 1e-12)
    return np.log1p(pf.TS * predicted_share) - truth.base[None, :]


def _score(truth: Truth, fused, current):
    incumbent, _, ni, live, amplitude = current
    nf = np.linalg.norm(fused, axis=1)
    unit = (
        0.65 * incumbent / np.maximum(ni, 1e-12)[:, None]
        + 0.35 * fused / np.maximum(nf, 1e-12)[:, None]
    )
    unit /= np.maximum(np.linalg.norm(unit, axis=1), 1e-12)[:, None]
    effect = unit * amplitude[:, None]
    cis = truth.cis & (effect < 0)
    effect[cis] *= 8.0
    effect = effect[:, truth.keep][live]
    ta, tb = truth.ta[live], truth.tb[live]
    target = 0.5 * (ta + tb)
    cosine = float(
        (effect * target).sum()
        / np.sqrt((effect * effect).sum() * (ta * tb).sum())
    )
    return cosine, pds(effect, target)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--truths",
        default="vcc2025_h1,orion_hct116,orion_hek293t,viperturb_k562",
    )
    parser.add_argument("--pseudocounts", default="5,20,30,50")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    truths = [Truth(name) for name in args.truths.split(",")]
    current = {truth.name: _current_parts(truth) for truth in truths}
    rows = []

    baseline = []
    for truth in truths:
        c, p = _score(truth, current[truth.name][1], current[truth.name])
        baseline.append({"truth": truth.name, "C": c, "pds": p})
    rows.append(
        {
            "arm": "current_pooled_fusion",
            "pseudocount_cpm": 20.0,
            "screens": baseline,
            "C_mean": float(np.mean([x["C"] for x in baseline])),
            "pds_mean": float(np.mean([x["pds"] for x in baseline])),
        }
    )

    for c in (float(x) for x in args.pseudocounts.split(",")):
        screens = []
        for truth in truths:
            fused = _direction(truth, c)
            cv, pv = _score(truth, fused, current[truth.name])
            screens.append({"truth": truth.name, "C": cv, "pds": pv})
        row = {
            "arm": f"forrest_c{c:g}",
            "pseudocount_cpm": c,
            "screens": screens,
            "C_mean": float(np.mean([x["C"] for x in screens])),
            "pds_mean": float(np.mean([x["pds"] for x in screens])),
        }
        rows.append(row)

    base = rows[0]
    c20 = next(row for row in rows if row["arm"] == "forrest_c20")
    if abs(base["C_mean"] - c20["C_mean"]) > 5e-6 or abs(base["pds_mean"] - c20["pds_mean"]) > 5e-6:
        raise AssertionError((base, c20))

    result = {
        "provenance": PROVENANCE,
        "controls": {
            "weights": BASE_W,
            "center": True,
            "source_pseudo_umi_prior": 100_000,
            "incumbent_blend": 0.65,
            "fusion_blend": 0.35,
            "cis_boost": 8.0,
            "amplitude": "numeric current c20 amplitude frozen per target",
        },
        "rows": rows,
    }
    print(json.dumps(result, indent=2))
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
