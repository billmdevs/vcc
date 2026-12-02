"""Select a robust matched-Jurkat generic on a nested nonchallenge split.

The saved Nadig train/test targets are reused. Estimator choice is made only on
a deterministic inner split of the saved train targets; the saved outer test is
opened once for the chosen estimator and the pre-existing raw-mean reference.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import hashlib
import json
from pathlib import Path

import numpy as np

from vcc26 import challenge
from vcc26.atlas import Screen, profile
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
ORIGINAL = DATA / "campaign/20261008/nadig_generic_holdout/generic.npz"
OUT = DATA / "campaign/20261008/nadig_generic_robust"


def response(screen: Screen, targets: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    genes = np.arange(screen.sums.shape[2])
    sums = screen.halves(targets, genes)
    controls = screen.control_halves(genes)
    full = profile(sums[0] + sums[1]) - profile(controls[0] + controls[1])
    first = profile(sums[0]) - profile(controls[0])
    second = profile(sums[1]) - profile(controls[1])
    noise = np.abs(first - second) / 2.0
    return full.astype(np.float32), noise.astype(np.float32)


def estimators(values: np.ndarray) -> dict[str, np.ndarray]:
    mean = values.mean(axis=0, dtype=np.float64)
    sign_consistency = np.abs(np.sign(values).mean(axis=0, dtype=np.float64))
    variance = values.var(axis=0, dtype=np.float64)
    noise_floor = float(np.median(np.sqrt(variance[variance > 0]))) if np.any(variance > 0) else 1.0
    low05, high95 = np.quantile(values, [0.05, 0.95], axis=0)
    low10, high90 = np.quantile(values, [0.10, 0.90], axis=0)
    return {
        "mean": mean,
        "median": np.median(values, axis=0),
        "winsor05": np.clip(values, low05, high95).mean(axis=0, dtype=np.float64),
        "winsor10": np.clip(values, low10, high90).mean(axis=0, dtype=np.float64),
        "mean_consistency1": mean * sign_consistency,
        "mean_consistency2": mean * sign_consistency ** 2,
        "signed_frequency": np.sign(mean) * sign_consistency,
        "standardized_mean": mean / (np.sqrt(variance) + 0.10 * noise_floor),
        "mean_stability": mean * (mean * mean / (mean * mean + variance / len(values) + 1e-12)),
    }


def score(direction: np.ndarray, truth: np.ndarray, noise: np.ndarray,
          targets: np.ndarray, genes: np.ndarray, measured: np.ndarray) -> dict:
    vector = direction / max(float(np.linalg.norm(direction)), 1e-12)
    truth_norm = np.linalg.norm(truth, axis=1)
    cosine = (truth @ vector) / np.maximum(truth_norm, 1e-12)
    called = (np.abs(truth) > 3.0 * noise) & measured[None, :]
    positions = {gene: index for index, gene in enumerate(genes)}
    for row, target in enumerate(targets):
        if target in positions:
            called[row, positions[target]] = False
    correct = np.sign(truth) == np.sign(direction)[None, :]
    counts = called.sum(axis=1)
    macro = np.divide((called & correct).sum(axis=1), counts,
                      out=np.full(len(targets), np.nan), where=counts > 0)
    return {
        "cosine_mean": float(np.mean(cosine)),
        "de_macro_sign": float(np.nanmean(macro)),
        "de_micro_sign": float((called & correct).sum() / max(int(called.sum()), 1)),
        "de_n": int(called.sum()),
        "targets_with_de": int((counts > 0).sum()),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    screen = Screen.load("nadig_jurkat")
    genes = challenge.axis().astype(str)
    with np.load(ORIGINAL) as source:
        original_genes = source["genes"].astype(str)
        original = source["generic"].astype(np.float64)
        outer_train = source["train_targets"].astype(str)
        outer_test = source["test_targets"].astype(str)
    if not np.array_equal(genes, original_genes):
        raise ValueError("Original generic gene axis differs from active challenge")
    if set(outer_train) & set(outer_test):
        raise ValueError("Saved outer train/test targets overlap")
    if (set(outer_train) | set(outer_test)) & set(challenge.panel()):
        raise ValueError("Nadig generic split contains challenge targets")

    hash_bucket = np.array([
        int(hashlib.sha256(target.encode()).hexdigest(), 16) % 5 for target in outer_train
    ])
    inner_fit = outer_train[hash_bucket != 0]
    inner_validation = outer_train[hash_bucket == 0]
    fit_truth, _ = response(screen, inner_fit)
    validation_truth, validation_noise = response(screen, inner_validation)
    methods = estimators(fit_truth)
    del fit_truth
    validation = {
        name: score(vector, validation_truth, validation_noise,
                    inner_validation, genes, screen.measured)
        for name, vector in methods.items()
    }
    selected = max(
        validation,
        key=lambda name: (validation[name]["de_macro_sign"],
                          validation[name]["cosine_mean"]),
    )

    train_truth, _ = response(screen, outer_train)
    fitted = estimators(train_truth)
    raw_reconstruction_error = float(np.max(np.abs(fitted["mean"] - original)))
    del train_truth
    test_truth, test_noise = response(screen, outer_test)
    outer = {
        "mean_reference": score(fitted["mean"], test_truth, test_noise,
                                outer_test, genes, screen.measured),
        "selected": score(fitted[selected], test_truth, test_noise,
                          outer_test, genes, screen.measured),
    }

    np.savez_compressed(
        OUT / "generic.npz", genes=genes, generic=fitted[selected],
        method=np.asarray(selected), train_targets=outer_train, test_targets=outer_test,
        inner_fit_targets=inner_fit, inner_validation_targets=inner_validation,
    )
    report = {
        "design": {
            "outer_train": len(outer_train), "outer_test": len(outer_test),
            "inner_fit": len(inner_fit), "inner_validation": len(inner_validation),
            "challenge_targets_used": 0,
            "selection": "inner-validation DE macro sign, cosine tie-break",
            "de": "abs split-half disagreement z > 3; target genes excluded",
        },
        "original": file_identity(ORIGINAL),
        "raw_mean_reconstruction_max_abs": raw_reconstruction_error,
        "validation": validation,
        "selected_method": selected,
        "outer_test": outer,
        "output": file_identity(OUT / "generic.npz"),
    }
    atomic_json(OUT / "report.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
