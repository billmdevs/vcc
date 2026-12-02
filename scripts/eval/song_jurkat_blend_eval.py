"""Cross-fit Song/Jurkat TAP-seq corrections against independent guides.

This is a development diagnostic, not a submission builder.  The Song source is
split by both channel and guide identity.  Each arm blends one guide half into the
frozen context-A incumbent and is evaluated on the other guide half; directions
are then reversed and averaged.  The source-wide response is removed per gene
using training targets only, because it otherwise dominates cosine while carrying
little target identity.
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import argparse
import json
from pathlib import Path

import numpy as np


DATA = DATA_ROOT
DEFAULT_CROSSFIT = DATA / "campaign/20261004/song_jurkat_crossfit/crossfit_effects_masks.npz"
DEFAULT_INCUMBENT = DATA / "campaign/20261002/claude_cellblend_abc/mu065/A.npz"


def unit(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    norm = np.linalg.norm(x, axis=1)
    return x / np.maximum(norm[:, None], 1e-12), norm


def target_center(x: np.ndarray) -> np.ndarray:
    return x - np.nanmedian(x, axis=0, keepdims=True)


def pds(pred: np.ndarray, truth: np.ndarray) -> float:
    p, pn = unit(pred)
    t, tn = unit(truth)
    live = (pn > 0) & (tn > 0)
    p, t = p[live], t[live]
    if len(p) < 2:
        return float("nan")
    sim = p @ t.T
    diag = np.diag(sim)[:, None]
    rank = (sim > diag).sum(axis=1) + ((sim == diag).sum(axis=1) - 1) / 2
    return float(np.mean(1 - rank / (len(p) - 1)))


def cosine(pred: np.ndarray, truth: np.ndarray) -> float:
    denom = np.sqrt(float((pred * pred).sum()) * float((truth * truth).sum()))
    return float((pred * truth).sum() / max(denom, 1e-12))


def sign_top(pred: np.ndarray, truth: np.ndarray, fraction: float = 0.1) -> float:
    k = max(1, int(round(truth.shape[1] * fraction)))
    cols = np.argpartition(-np.abs(truth), k - 1, axis=1)[:, :k]
    rows = np.arange(len(truth))[:, None]
    valid = truth[rows, cols] != 0
    return float(np.mean((np.sign(pred[rows, cols]) == np.sign(truth[rows, cols]))[valid]))


def blend(incumbent: np.ndarray, source: np.ndarray, mask: np.ndarray, lam: float) -> np.ndarray:
    out = incumbent.copy()
    iu, inorm = unit(incumbent[:, mask])
    su, snorm = unit(source[:, mask])
    direction = (1 - lam) * iu + lam * su
    direction, _ = unit(direction)
    valid = snorm > 0
    out[valid[:, None] & np.broadcast_to(mask, out.shape)] = (
        direction[valid] * inorm[valid, None]
    ).ravel()
    return out


def evaluate_direction(inc: np.ndarray, train: np.ndarray, test: np.ndarray,
                       mask: np.ndarray, nonpanel: np.ndarray, lam: float) -> dict[str, float]:
    train = target_center(train)
    test = target_center(test)
    pred = blend(inc, train, mask, lam)
    keep = mask & nonpanel
    live = (np.linalg.norm(train[:, keep], axis=1) > 0) & (np.linalg.norm(test[:, keep], axis=1) > 0)
    return {
        "targets": int(live.sum()),
        "C": cosine(pred[live][:, keep], test[live][:, keep]),
        "pds": pds(pred[live][:, keep], test[live][:, keep]),
        "sign_top10": sign_top(pred[live][:, keep], test[live][:, keep]),
    }


def mean_pair(a: dict[str, float], b: dict[str, float]) -> dict[str, float]:
    return {"targets_min": min(a["targets"], b["targets"]),
            **{key: float(np.mean([a[key], b[key]])) for key in ("C", "pds", "sign_top10")}}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--crossfit", type=Path, default=DEFAULT_CROSSFIT)
    parser.add_argument("--incumbent", type=Path, default=DEFAULT_INCUMBENT)
    parser.add_argument("--out", type=Path,
                        default=DATA / "campaign/20261004/song_jurkat_crossfit/blend_grid.json")
    parser.add_argument("--lambdas", default="0,.02,.05,.1,.2,.35,.5,1")
    args = parser.parse_args()

    z = np.load(args.crossfit, allow_pickle=True)
    inc_file = np.load(args.incumbent)
    targets = z["targets"].astype(str)
    genes = z["genes"].astype(str)
    if not np.array_equal(targets, inc_file["targets"].astype(str)):
        raise ValueError("Song and incumbent target axes differ")
    if not np.array_equal(genes, inc_file["genes"].astype(str)):
        raise ValueError("Song and incumbent gene axes differ")
    incumbent = inc_file["lfc"].astype(np.float64)
    nonpanel = ~np.isin(genes, targets)
    lambdas = [float(x) for x in args.lambdas.split(",")]
    rows = []
    for state in ("untreated", "activated"):
        a, b = z[f"{state}_a"].astype(np.float64), z[f"{state}_b"].astype(np.float64)
        mask_prefix = "activated_combined" if state == "activated" else state
        for mask_name in ("core90", "core99", "ntc10", "reliable", "strict"):
            mask = z[f"mask_{mask_prefix}_{mask_name}"].astype(bool)
            for lam in lambdas:
                ab = evaluate_direction(incumbent, a, b, mask, nonpanel, lam)
                ba = evaluate_direction(incumbent, b, a, mask, nonpanel, lam)
                row = {"state": state, "mask": mask_name, "genes": int((mask & nonpanel).sum()),
                       "lambda": lam, "ab": ab, "ba": ba, **mean_pair(ab, ba)}
                rows.append(row)
                print(f"{state:9s} {mask_name:8s} g={row['genes']:5d} lam={lam:4.2f} "
                      f"C={row['C']:+.4f} pds={row['pds']:.4f} sign={row['sign_top10']:.4f}",
                      flush=True)

    # Activated guide effects are better powered.  Test whether they predict the
    # state-matched untreated half rather than merely reproducing activation.
    for mask_name in ("core90", "core99", "ntc10", "reliable", "strict"):
        mask = (z[f"mask_activated_combined_{mask_name}"].astype(bool)
                & z[f"mask_untreated_{mask_name}"].astype(bool))
        for lam in lambdas:
            ab = evaluate_direction(incumbent, z["activated_a"], z["untreated_b"],
                                    mask, nonpanel, lam)
            ba = evaluate_direction(incumbent, z["activated_b"], z["untreated_a"],
                                    mask, nonpanel, lam)
            rows.append({"state": "activated_to_untreated", "mask": mask_name,
                         "genes": int((mask & nonpanel).sum()), "lambda": lam,
                         "ab": ab, "ba": ba, **mean_pair(ab, ba)})

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
