"""Pooled scored-space audit of target-centred morphology transfer.

This consumes the frozen outputs of ``morphology_transfer.py``.  It never fits on
an outer context.  The benchmark reports noise-corrected pooled alignment and
error directly on the effect returned by ``atlas.realize``; that effect must not
be passed through ``profile`` a second time.
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np

from vcc26.atlas import realize


def contributions(pred, a, b):
    truth = 0.5 * (a + b)
    return {
        "dot": float(np.sum(pred * truth)),
        "pred2": float(np.sum(pred * pred)),
        "signal2": float(np.sum(a * b)),
        "error": float(np.sum((pred - a) * (pred - b))),
    }


def metrics(parts):
    sums = {k: sum(p[k] for p in parts) for k in parts[0]}
    signal = max(sums["signal2"], 1e-12)
    pred2 = max(sums["pred2"], 1e-12)
    alpha = max(sums["dot"] / pred2, 0.0)
    return {
        "cosine": sums["dot"] / np.sqrt(pred2 * signal),
        "error_ratio": sums["error"] / signal,
        "optimal_scale": alpha,
        "optimal_error_ratio": 1.0 - sums["dot"] ** 2 / (pred2 * signal),
        **sums,
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--predictions", type=Path, required=True)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    rows = []
    pooled = {}
    for path in sorted(a.predictions.glob("*_prediction.npz")):
        name = path.name.removesuffix("_prediction.npz")
        z = np.load(path)
        d = np.load(a.inputs / f"{name}.npz")
        targets, genes = z["targets"], z["genes"]
        if not (np.array_equal(targets, d["targets"]) and np.array_equal(genes, d["genes"])):
            raise ValueError(f"metadata mismatch for {name}")
        base, morph, have = z["baseline"], z["morphology"], z["have"]
        centred = morph - morph[have].mean(axis=0, keepdims=True)
        centred *= np.linalg.norm(base, axis=1, keepdims=True) / np.maximum(
            np.linalg.norm(centred, axis=1, keepdims=True), 1e-12
        )
        own = {g: i for i, g in enumerate(genes)}
        for weight in (0.0, 0.05, 0.1, 0.2):
            lfc = np.where(have[:, None], (1.0 - weight) * base + weight * centred, base)
            lfc *= np.linalg.norm(base, axis=1, keepdims=True) / np.maximum(
                np.linalg.norm(lfc, axis=1, keepdims=True), 1e-12
            )
            pred = realize(d["control_p"], np.clip(lfc, -3.0, 3.0))
            ta, tb = d["truth_a"].copy(), d["truth_b"].copy()
            for i, target in enumerate(targets):
                if target in own:
                    pred[i, own[target]] = ta[i, own[target]] = tb[i, own[target]] = 0.0
            part = contributions(pred, ta, tb)
            tag = f"centered_w{weight:g}" if weight else "baseline"
            pooled.setdefault(tag, []).append(part)
            rows.append({"context": name, "tag": tag, "targets": len(targets),
                         "covered": int(have.sum()), **metrics([part])})
    report = {"contexts": rows, "pooled": {tag: metrics(parts) for tag, parts in pooled.items()},
              "note": "Noise-corrected pooled metrics in atlas.realize scorer space; morphology target-centred across covered targets."}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
