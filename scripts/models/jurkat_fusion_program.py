"""Fit a leakage-safe multi-source-fusion -> Jurkat response operator.

The input fixture contains only non-challenge targets.  Its train/validation/test
split was fixed before this script: models and blend weights are selected on the
validation targets, and the test targets are opened once after selection.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import torch


def pds(pred, truth, exclude):
    keep = ~exclude
    p = pred[:, keep] / np.maximum(np.linalg.norm(pred[:, keep], axis=1, keepdims=True), 1e-12)
    t = truth[:, keep] / np.maximum(np.linalg.norm(truth[:, keep], axis=1, keepdims=True), 1e-12)
    sim = p @ t.T
    own = np.diag(sim)[:, None]
    rank = (sim > own).sum(1) + 0.5 * ((sim == own).sum(1) - 1)
    return float(np.mean(1.0 - rank / (len(pred) - 1)))


def metrics(pred, truth, genes, targets):
    exclude = np.isin(genes, targets)
    dot = float(np.sum(pred * truth))
    pred2 = float(np.sum(pred * pred))
    truth2 = float(np.sum(truth * truth))
    cosine = dot / np.sqrt(max(pred2 * truth2, 1e-12))
    alpha = max(dot / max(pred2, 1e-12), 0.0)
    return {"cosine": cosine, "error_vs_zero": float(np.sum((pred - truth) ** 2) / max(truth2, 1e-12)),
            "optimal_scale": alpha, "optimal_error_vs_zero": 1.0 - cosine * cosine,
            "pds": pds(pred, truth, exclude)}


def fit(x, y, train, rank, strength, intercept, seed):
    torch.manual_seed(seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    xm = x[train].mean(0)
    xt = torch.from_numpy((x - xm).astype("float32")).to(device)
    yt = torch.from_numpy(y.astype("float32")).to(device)
    _, _, basis = torch.pca_lowrank(xt[train], q=rank, center=False, niter=4)
    z = xt @ basis
    scale = torch.clamp(z[train].std(0), min=1e-5)
    z = z / scale
    ym = yt[train].mean(0) if intercept else torch.zeros(y.shape[1], device=device)
    gram = z[train].T @ z[train]
    ridge = strength * int(train.sum())
    decoder = torch.linalg.solve(gram + ridge * torch.eye(rank, device=device), z[train].T @ (yt[train] - ym))
    pred = (z @ decoder + ym).cpu().numpy()
    state = {"source_mean": xm.astype("float32"), "encoder": basis.cpu().numpy().astype("float32"),
             "scale": scale.cpu().numpy().astype("float32"), "decoder": decoder.cpu().numpy().astype("float32"),
             "destination_mean": ym.cpu().numpy().astype("float32"), "intercept": np.array(intercept),
             "rank": np.array(rank), "strength": np.array(strength)}
    return pred, state


def centred_blend(base, program, weight):
    centred = program - program.mean(0, keepdims=True)
    return (1.0 - weight) * base + weight * centred


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--foundation", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--seed", type=int, default=20261008)
    a = p.parse_args()
    z = np.load(a.foundation)
    targets, parts, genes = z["targets"].astype(str), z["parts"].astype(str), z["genes"].astype(str)
    x, y = z["x"].astype("float32"), z["y"].astype("float32")
    train, validation, test = parts == "train", parts == "validation", parts == "test"
    grid = []
    best = None
    for rank in (32, 128, 384):
        for strength in (0.01, 0.1, 1.0, 10.0):
            for intercept in (False, True):
                pred, _ = fit(x, y, train, rank, strength, intercept, a.seed + rank)
                for weight in (0.2, 0.35, 0.5, 0.65, 0.8, 1.0):
                    q = centred_blend(x, pred, weight)
                    m = metrics(q[validation], y[validation], genes, targets[validation])
                    row = {"rank": rank, "strength": strength, "intercept": intercept,
                           "weight": weight, "validation": m}
                    grid.append(row)
                    # Balance expression alignment and retrieval.  PDS below the
                    # foundation is explicitly penalized at one-for-one scale.
                    base_pds = metrics(x[validation], y[validation], genes, targets[validation])["pds"]
                    objective = m["cosine"] + min(m["pds"] - base_pds, 0.0)
                    if best is None or objective > best[0]:
                        best = (objective, row)
                print(json.dumps({"rank": rank, "strength": strength, "intercept": intercept,
                                  "best_weight": max(grid[-6:], key=lambda r: r["validation"]["cosine"])}), flush=True)
    chosen = best[1]
    fit_rows = train | validation
    pred, state = fit(x, y, fit_rows, chosen["rank"], chosen["strength"], chosen["intercept"], a.seed + 999)
    q = centred_blend(x, pred, chosen["weight"])
    report = {"design": {"train": int(train.sum()), "validation": int(validation.sum()), "test": int(test.sum()),
                          "challenge_targets": 0, "selection": "cosine plus one-for-one penalty for PDS loss",
                          "program_target_centered": True},
              "baseline_validation": metrics(x[validation], y[validation], genes, targets[validation]),
              "selected": chosen,
              "baseline_test": metrics(x[test], y[test], genes, targets[test]),
              "candidate_test": metrics(q[test], y[test], genes, targets[test]),
              "grid": grid}
    a.out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(a.out / "model.npz", genes=genes, **state)
    (a.out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: v for k, v in report.items() if k != "grid"}, indent=2))


if __name__ == "__main__":
    main()
