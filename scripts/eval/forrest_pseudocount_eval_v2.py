"""Controlled held-out evaluation of Forrest Sheldon's transfer pseudocount.

The exact recipe floors and then renormalizes destination CPM.  The current pooled
fusion does not perform that early renormalization, so this script reports both:

* ``forrest_exact_normalized``: the public implementation semantics;
* ``forrest_no_early_renorm``: an ablation whose c=20 arm must exactly reproduce
  the current pooled direction (within floating-point tolerance).

Sources, source pseudo-UMI shrinkage, source centering, source weights, target set,
incumbent blend, cis boost, and the numeric per-target current amplitude are frozen.
Only transfer pseudocount and destination normalization vary.
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import gc
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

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
    # Freeze the numeric vector, not merely the rule, for every comparison arm.
    amplitude = nf**0.5 * np.clip(agree, 0.02, None) * (1 + 2 * truth.ess)
    truth.cache.clear()
    del sources
    gc.collect()
    return incumbent, fused, ni, live, amplitude


_RATIO_CACHE = {}


def _load_ratio_family(name, panel, genes, pseudocounts, *, prior=1e5, min_cells=20, chunk=2048):
    """Return lightweight, centered ratio-space sources for all c in one atlas pass."""
    pcs = tuple(float(c) for c in pseudocounts)
    key = (name, tuple(panel), pcs)
    if key in _RATIO_CACHE:
        return _RATIO_CACHE[key]

    root = pf.ATLAS / name
    sums = np.load(root / "sums.npy", mmap_mode="r")
    table = pd.read_csv(root / "targets.csv")
    names = table.target.astype(str).to_numpy()
    measured = np.load(root / "measured.npy").astype(bool)
    if sums.shape[2] != len(genes) or measured.shape[0] != len(genes):
        raise ValueError(f"{name}: atlas is not on the scored gene axis")
    cells = (table.cells_a + table.cells_b).to_numpy()
    umis = (table.umi_a + table.umi_b).to_numpy(dtype=np.float64)
    ntc = np.flatnonzero(names == "non-targeting")
    if len(ntc) != 1:
        raise ValueError(f"{name}: expected one non-targeting row")
    k = int(ntc[0])
    control = np.asarray(sums[0, k], dtype=np.float64) + np.asarray(sums[1, k], dtype=np.float64)
    control /= control.sum()
    usable = (cells >= min_cells) & (names != "non-targeting")

    idx = np.flatnonzero(usable)
    common = {c: np.zeros(len(genes), dtype=np.float64) for c in pcs}
    for start in range(0, len(idx), chunk):
        block = idx[start:start + chunk]
        both = np.asarray(sums[0, block], dtype=np.float64) + np.asarray(sums[1, block], dtype=np.float64)
        q = (both + prior * control[None, :]) / (umis[block, None] + prior)
        for c in pcs:
            eps = c * 1e-6
            common[c] += np.log2((q + eps) / (control[None, :] + eps)).sum(axis=0)
    for c in pcs:
        common[c] /= max(len(idx), 1)

    lookup = {target: i for i, target in enumerate(names)}
    present = [(r, lookup[target]) for r, target in enumerate(panel)
               if target in lookup and usable[lookup[target]]]
    rows = np.asarray([r for r, _ in present], dtype=np.int64)
    src = np.asarray([i for _, i in present], dtype=np.int64)
    both = np.asarray(sums[0, src], dtype=np.float64) + np.asarray(sums[1, src], dtype=np.float64)
    q = (both + prior * control[None, :]) / (umis[src, None] + prior)
    gi = {gene: i for i, gene in enumerate(genes)}
    family = {}
    for c in pcs:
        eps = c * 1e-6
        d = np.log2((q + eps) / (control[None, :] + eps)) - common[c][None, :]
        d[:, ~measured] = 0.0
        for j, r in enumerate(rows):
            g = gi.get(panel[r])
            if g is not None:
                d[j, g] = 0.0
        family[c] = SimpleNamespace(
            name=name,
            rows=rows,
            d=d.astype(np.float32),
            measured=measured,
        )
    _RATIO_CACHE[key] = family
    return family


def _directions(truth: Truth, pseudocounts):
    names = [name for name in BASE_W if LINE[name] != LINE[truth.name]]
    families = [_load_ratio_family(name, truth.panel, truth.axis, pseudocounts) for name in names]
    control_cpm = 1e6 * truth.T.control
    out = {}
    for c in pseudocounts:
        sources = [family[float(c)] for family in families]
        log2_ratio, _ = pf.fuse(sources, BASE_W, len(truth.panel), len(truth.axis))
        log2_ratio = log2_ratio[truth.T.rows]
        raw_cpm = np.maximum((control_cpm[None, :] + c) * np.exp2(log2_ratio) - c, 0.0)
        exact_cpm = raw_cpm * (1e6 / np.maximum(raw_cpm.sum(axis=1, keepdims=True), 1e-12))
        out[c] = {
            "exact": np.log1p(exact_cpm / 20.0) - truth.base[None, :],
            "no_early_renorm": np.log1p(raw_cpm / 20.0) - truth.base[None, :],
        }
    return out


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


def _row(arm, c, screens):
    return {
        "arm": arm,
        "pseudocount_cpm": c,
        "screens": screens,
        "C_mean": float(np.mean([x["C"] for x in screens])),
        "pds_mean": float(np.mean([x["pds"] for x in screens])),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--truths",
        default="vcc2025_h1,orion_hct116,orion_hek293t,viperturb_k562",
    )
    parser.add_argument("--pseudocounts", default="5,20,30,50")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    pseudocounts = tuple(float(x) for x in args.pseudocounts.split(","))
    truths = [Truth(name) for name in args.truths.split(",")]
    current = {truth.name: _current_parts(truth) for truth in truths}
    baseline_screens = []
    exact = {c: [] for c in pseudocounts}
    no_renorm = {c: [] for c in pseudocounts}

    for truth in truths:
        cv, pv = _score(truth, current[truth.name][1], current[truth.name])
        baseline_screens.append({"truth": truth.name, "C": cv, "pds": pv})
        directions = _directions(truth, pseudocounts)
        for c in pseudocounts:
            cv, pv = _score(truth, directions[c]["exact"], current[truth.name])
            exact[c].append({"truth": truth.name, "C": cv, "pds": pv})
            cv, pv = _score(truth, directions[c]["no_early_renorm"], current[truth.name])
            no_renorm[c].append({"truth": truth.name, "C": cv, "pds": pv})
        del directions
        gc.collect()

    rows = [_row("current_pooled_fusion", 20.0, baseline_screens)]
    rows.extend(_row(f"forrest_exact_normalized_c{c:g}", c, exact[c]) for c in pseudocounts)
    rows.extend(_row(f"forrest_no_early_renorm_c{c:g}", c, no_renorm[c]) for c in pseudocounts)

    # This is the valid equality control.  Exact Forrest c20 is intentionally not asserted
    # equal because destination CPM is renormalized after clipping in that family.
    matched = next(row for row in rows if row["arm"] == "forrest_no_early_renorm_c20")
    baseline = rows[0]
    for before, after in zip(baseline["screens"], matched["screens"]):
        if before["truth"] != after["truth"] or abs(before["C"] - after["C"]) > 5e-6 or abs(before["pds"] - after["pds"]) > 5e-6:
            raise AssertionError({"current": before, "c20_no_early_renorm": after})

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
        "semantics": {
            "exact": "floor destination CPM, renormalize each target to 1e6 CPM, then convert to scorer pooled space",
            "no_early_renorm": "floor destination CPM and convert directly; c20 is algebraically the current pooled fusion",
        },
        "rows": rows,
    }
    print(json.dumps(result, indent=2))
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
