"""Predict a cell context's average perturbation response from control expression.

Every benchmark fold holds out an entire cell-line family. Training generics use
only non-challenge targets with at least 25 cells in each independent split half.
The model sees control profiles only; no held-out perturbation response enters a
prediction. The output includes challenge A/B/C estimates but never modifies a
submission artifact.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from vcc26.atlas import Screen, profile
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
AXIS_FILE = DATA / "challenge2026/gene_names.csv"
PANEL_FILE = DATA / "challenge2026/pert_counts.csv"
DEFAULT_OUT = DATA / "campaign/20261008/control_generic_bench"

SCREEN_FAMILY = {
    "kolf2026": "IPSC",
    "nadig_hepg2": "HEPG2",
    "nadig_jurkat": "JURKAT",
    "orion_hct116": "HCT116",
    "orion_hek293t": "HEK293T",
    "replogle_k562_essential": "K562",
    "replogle_k562_gwps": "K562",
    "replogle_rpe1": "RPE1",
    "tcell_rest": "TCELL",
    "tcell_stim8hr": "TCELL",
    "tcell_stim48hr": "TCELL",
    "telohaec_schnitzler": "TELOHAEC",
    "viperturb_k562": "K562",
    "whitehead_h1": "H1",
}


def row_unit(x: np.ndarray) -> np.ndarray:
    z = x - x.mean(axis=1, keepdims=True)
    return z / np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-12)


def screen_summary(name: str, cols: np.ndarray, panel: set[str],
                   cache: Path, chunk: int = 512) -> dict:
    path = cache / f"{name}.npz"
    if path.exists():
        with np.load(path) as z:
            return {key: z[key] for key in z.files}
    screen = Screen.load(name)
    table = screen.targets
    usable = ((table.cells_a >= 25) & (table.cells_b >= 25)
              & (table.target != "non-targeting")
              & ~table.target.astype(str).isin(panel)).to_numpy()
    rows = np.flatnonzero(usable)
    if len(rows) < 100:
        raise ValueError(f"{name}: only {len(rows)} non-panel targets pass the gate")
    control = screen.control_halves(cols)
    control_full = profile(control[0] + control[1])
    control_a = profile(control[0])
    control_b = profile(control[1])
    sum_a = np.zeros(len(cols), dtype=np.float64)
    sum_b = np.zeros(len(cols), dtype=np.float64)
    for start in range(0, len(rows), chunk):
        take = rows[start:start + chunk]
        counts = np.asarray(screen.sums[:, take][:, :, cols], dtype=np.float64)
        sum_a += (profile(counts[0]) - control_a[None, :]).sum(axis=0)
        sum_b += (profile(counts[1]) - control_b[None, :]).sum(axis=0)
    result = {
        "control": control_full.astype(np.float32),
        "mean_a": (sum_a / len(rows)).astype(np.float32),
        "mean_b": (sum_b / len(rows)).astype(np.float32),
        "targets": np.array(len(rows), dtype=np.int64),
    }
    cache.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, **result)
    return result


def aggregate_families(records: dict[str, dict]) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray]:
    families = sorted(set(SCREEN_FAMILY.values()))
    control, mean_a, mean_b = [], [], []
    for family in families:
        names = [name for name, value in SCREEN_FAMILY.items() if value == family]
        control.append(np.mean([records[name]["control"] for name in names], axis=0))
        mean_a.append(np.mean([records[name]["mean_a"] for name in names], axis=0))
        mean_b.append(np.mean([records[name]["mean_b"] for name in names], axis=0))
    return families, np.asarray(control), np.asarray(mean_a), np.asarray(mean_b)


def methods() -> list[str]:
    names = ["global", "nearest", "pooled_slope"]
    names += [f"softmax_{temp:g}" for temp in (0.02, 0.05, 0.1, 0.2)]
    names += [f"krr_{alpha:g}" for alpha in (0.01, 0.1, 1.0, 10.0)]
    names += [f"gene_ridge_{lam:g}" for lam in (0.1, 1.0, 10.0)]
    return names


def predict(method: str, train_x: np.ndarray, train_y: np.ndarray,
            test_x: np.ndarray) -> np.ndarray:
    ymean = train_y.mean(axis=0)
    if method == "global":
        return ymean.copy()
    unit = row_unit(train_x)
    test_unit = row_unit(test_x[None, :])[0]
    similarity = unit @ test_unit
    if method == "nearest":
        return train_y[int(np.argmax(similarity))].copy()
    if method.startswith("softmax_"):
        temp = float(method.split("_", 1)[1])
        weights = np.exp((similarity - similarity.max()) / temp)
        weights /= weights.sum()
        return weights @ train_y
    if method.startswith("krr_"):
        alpha = float(method.split("_", 1)[1])
        xmean = unit.mean(axis=0)
        xc = unit - xmean
        tc = test_unit - xmean
        yc = train_y - ymean
        gram = xc @ xc.T
        weights = np.linalg.solve(gram + alpha * np.eye(len(train_x)), xc @ tc)
        return ymean + weights @ yc
    dx = train_x - train_x.mean(axis=0)
    dy = train_y - ymean
    if method == "pooled_slope":
        beta = float(np.sum(dx * dy) / max(np.sum(dx * dx), 1e-12))
        return ymean + beta * (test_x - train_x.mean(axis=0))
    if method.startswith("gene_ridge_"):
        lam = float(method.rsplit("_", 1)[1])
        energy = np.sum(dx * dx, axis=0)
        positive = energy[energy > 0]
        penalty = lam * (float(np.median(positive)) if len(positive) else 1.0)
        slope = np.sum(dx * dy, axis=0) / np.maximum(energy + penalty, 1e-12)
        return ymean + slope * (test_x - train_x.mean(axis=0))
    raise ValueError(method)


def score(prediction: np.ndarray, truth_a: np.ndarray, truth_b: np.ndarray) -> dict:
    truth = 0.5 * (truth_a + truth_b)
    pred2 = float(prediction @ prediction)
    signal2 = float(truth_a @ truth_b)
    dot = float(prediction @ truth)
    noise_cosine = dot / np.sqrt(max(pred2 * signal2, 1e-12))
    observed_cosine = dot / np.sqrt(max(pred2 * float(truth @ truth), 1e-12))
    stable = truth_a * truth_b > 0
    if stable.any():
        threshold = np.quantile(np.abs(truth[stable]), 0.9)
        top = stable & (np.abs(truth) >= threshold)
        sign_accuracy = float(np.mean(np.sign(prediction[top]) == np.sign(truth[top])))
    else:
        sign_accuracy = float("nan")
    return {
        "noise_corrected_cosine": noise_cosine,
        "observed_cosine": observed_cosine,
        "top_stable_sign_accuracy": sign_accuracy,
        "pred_norm": np.sqrt(pred2),
        "truth_signal_norm": np.sqrt(max(signal2, 0.0)),
    }


def challenge_control(context: str, cols: np.ndarray) -> np.ndarray:
    path = DATA / f"challenge2026/context_{context}.h5ad"
    cells = ad.read_h5ad(path)
    try:
        axis = pd.read_csv(AXIS_FILE).iloc[:, 0].astype(str).to_numpy()
        if not np.array_equal(cells.var_names.to_numpy().astype(str), axis):
            raise ValueError(f"context {context} gene axis differs")
        counts = np.asarray(cells.X[:, cols].sum(axis=0)).ravel()
    finally:
        if getattr(cells, "isbacked", False):
            cells.file.close()
    return profile(counts).astype(np.float32)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cache = args.out / "screen_cache"

    axis = pd.read_csv(AXIS_FILE).iloc[:, 0].astype(str).to_numpy()
    panel = set(pd.read_csv(PANEL_FILE).target_gene.astype(str))
    screens = {name: Screen.load(name) for name in SCREEN_FAMILY}
    common = np.logical_and.reduce([screen.measured.astype(bool) for screen in screens.values()])
    cols = np.flatnonzero(common)
    genes = axis[cols]
    print(f"screens={len(screens)} families={len(set(SCREEN_FAMILY.values()))} common_genes={len(cols)}",
          flush=True)

    records = {}
    for name in SCREEN_FAMILY:
        records[name] = screen_summary(name, cols, panel, cache)
        print(f"{name}: family={SCREEN_FAMILY[name]} targets={int(records[name]['targets'])}",
              flush=True)
    families, controls, mean_a, mean_b = aggregate_families(records)
    full_mean = 0.5 * (mean_a + mean_b)

    rows = []
    for held, family in enumerate(families):
        train = np.arange(len(families)) != held
        for method in methods():
            estimate = predict(method, controls[train], full_mean[train], controls[held])
            rows.append({"family": family, "method": method,
                         **score(estimate, mean_a[held], mean_b[held])})
    summary = []
    for method in methods():
        chosen = [row for row in rows if row["method"] == method]
        summary.append({
            "method": method,
            "mean_noise_corrected_cosine": float(np.mean([row["noise_corrected_cosine"] for row in chosen])),
            "median_noise_corrected_cosine": float(np.median([row["noise_corrected_cosine"] for row in chosen])),
            "mean_observed_cosine": float(np.mean([row["observed_cosine"] for row in chosen])),
            "mean_top_stable_sign_accuracy": float(np.mean([row["top_stable_sign_accuracy"] for row in chosen])),
            "positive_families": int(sum(row["noise_corrected_cosine"] > 0 for row in chosen)),
        })
    selected = max(summary, key=lambda row: row["mean_noise_corrected_cosine"])
    print(json.dumps({"selected": selected, "summary": summary}, indent=2), flush=True)

    context_profiles = np.stack([challenge_control(context, cols) for context in "ABC"])
    predicted = np.stack([
        predict(selected["method"], controls, full_mean, context)
        for context in context_profiles
    ])
    all_predictions = {
        method: np.stack([predict(method, controls, full_mean, context)
                          for context in context_profiles])
        for method in methods()
    }
    np.savez_compressed(args.out / "challenge_generics.npz", genes=genes,
                        contexts=np.asarray(list("ABC")), selected=predicted,
                        **{f"method_{key.replace('.', 'p')}": value
                           for key, value in all_predictions.items()})
    report = {
        "design": {
            "screens": SCREEN_FAMILY,
            "families": families,
            "common_genes": int(len(cols)),
            "target_gate": "non-challenge targets; >=25 cells in each split half",
            "validation": "leave one whole cell-line family out",
            "challenge_response_accessed": False,
            "axis": file_identity(AXIS_FILE),
            "panel": file_identity(PANEL_FILE),
        },
        "selected": selected,
        "summary": summary,
        "folds": rows,
        "challenge": {
            context: {
                "prediction_norm": float(np.linalg.norm(predicted[index])),
                "nearest_training_family": families[int(np.argmax(
                    row_unit(controls) @ row_unit(context_profiles[index:index + 1])[0]))],
            }
            for index, context in enumerate("ABC")
        },
    }
    atomic_json(args.out / "report.json", report)


if __name__ == "__main__":
    main()
