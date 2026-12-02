"""Leakage-safe PRD/DepMap benchmark for the pooled VCC effect model.

This is an independent implementation of the generic method described in Molina and
Zhang, *Perturbation response decomposition enables biologically aligned
generalization to unseen perturbations and cellular contexts* (bioRxiv 2026,
doi:10.64898/2026.07.24.740459): PCA-reduce target-gene DepMap dependency profiles,
then use ridge regression to map them into pooled perturbation-response space.

Safety properties of this benchmark:
  * no challenge-panel target, and no H1 evaluation target, is used for training;
  * the held truth's entire cell-line family is excluded from response sources;
  * the truth split halves are used only for final C/PDS evaluation;
  * the current pooled-fusion direction, amplitude rule, incumbent blend and cis rule
    are held fixed while only the learned-prior blend changes;
  * target-label-permuted DepMap features are evaluated as a negative control.

The cited repository README says MIT but currently contains no LICENSE file.  No code
from that repository is copied here; PCA and ridge are standard scikit-learn calls.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import sys
import time
from types import SimpleNamespace

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import Ridge

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable

from pooled_eval import BASE_W, LINE, Truth, pds
from vcc26.pooled_fusion import TS, agreement, fuse, load_source


DATA = DATA_ROOT
DEFAULT_TRUTHS = (
    "vcc2025_h1",
    "orion_hct116",
    "orion_hek293t",
    "viperturb_k562",
)
PAPER = "https://doi.org/10.64898/2026.07.24.740459"
REPOSITORY = "https://github.com/xinyizhanglab/perturbation-decomposition"


def stable_order(gene: str, seed: int) -> int:
    payload = f"{seed}\0{gene}".encode()
    return int.from_bytes(hashlib.blake2b(payload, digest_size=8).digest(), "little")


def depmap_column_map(path: Path) -> dict[str, str]:
    """Map a gene symbol to the first matching raw DepMap CSV column."""
    cols = pd.read_csv(path, nrows=0).columns[1:]
    out: dict[str, str] = {}
    for raw in cols:
        out.setdefault(str(raw).split(" (")[0], str(raw))
    return out


def usable_targets(source: str) -> set[str]:
    table = pd.read_csv(DATA / "atlas" / source / "targets.csv")
    ok = (
        (table.cells_a.to_numpy() + table.cells_b.to_numpy() >= 20)
        & (table.target.astype(str).to_numpy() != "non-targeting")
    )
    return set(table.loc[ok, "target"].astype(str))


def select_training_targets(
    sources: list[str],
    depmap_genes: set[str],
    forbidden: set[str],
    min_families: int,
    max_targets: int,
    seed: int,
) -> tuple[list[str], dict[str, int]]:
    """Choose non-evaluation genes observed in multiple source line families."""
    families: dict[str, set[str]] = defaultdict(set)
    for source in sources:
        family = LINE[source]
        for target in usable_targets(source) & depmap_genes - forbidden:
            families[target].add(family)
    eligible = [g for g, fam in families.items() if len(fam) >= min_families]
    eligible.sort(key=lambda g: (-len(families[g]), stable_order(g, seed), g))
    selected = eligible[:max_targets] if max_targets > 0 else eligible
    return selected, {g: len(families[g]) for g in selected}


def load_depmap_profiles(
    path: Path, genes: set[str], column_map: dict[str, str]
) -> dict[str, np.ndarray]:
    selected = sorted(genes & column_map.keys())
    raw = [column_map[g] for g in selected]
    first = pd.read_csv(path, nrows=0).columns[0]
    frame = pd.read_csv(path, usecols=[first, *raw], index_col=0)
    profiles: dict[str, np.ndarray] = {}
    for gene in selected:
        profiles[gene] = frame[column_map[gene]].to_numpy(dtype=np.float32, copy=True)
    return profiles


def slim_source(source, mask: np.ndarray, rows: np.ndarray):
    """Keep only d, which is all fuse/agreement need, and release da/db promptly."""
    return SimpleNamespace(
        name=source.name,
        rows=rows.astype(np.int64, copy=False),
        d=source.d[mask].copy(),
        measured=source.measured,
    )


def load_joint_sources(
    source_names: list[str],
    train_targets: list[str],
    test_targets: list[str],
    genes: np.ndarray,
):
    """Load each source once, then split it into training and held-target views."""
    overlap = set(train_targets) & set(test_targets)
    if overlap:
        raise ValueError(f"training/test target overlap: {sorted(overlap)[:5]}")
    combined = np.asarray([*train_targets, *test_targets], dtype=str)
    n_train = len(train_targets)
    train_sources, test_sources = [], []
    for name in source_names:
        source = load_source(name, combined, genes, center=True)
        is_train = source.rows < n_train
        is_test = ~is_train
        if is_train.any():
            train_sources.append(slim_source(source, is_train, source.rows[is_train]))
        if is_test.any():
            test_sources.append(
                slim_source(source, is_test, source.rows[is_test] - n_train)
            )
        print(
            f"  {name}: train={int(is_train.sum())} test={int(is_test.sum())}",
            flush=True,
        )
        del source
    return train_sources, test_sources


class DepMapRidge:
    def __init__(self, rank: int, alpha: float, seed: int):
        self.rank = rank
        self.alpha = alpha
        self.seed = seed
        self.feature_mean = None
        self.feature_keep = None
        self.pca = None
        self.ridge = None

    def _clean_fit(self, x: np.ndarray) -> np.ndarray:
        finite = np.isfinite(x)
        keep = finite.any(axis=0)
        mean = np.nanmean(x[:, keep], axis=0)
        clean = np.where(np.isfinite(x[:, keep]), x[:, keep], mean[None, :])
        self.feature_keep = keep
        self.feature_mean = mean.astype(np.float32)
        return clean.astype(np.float32, copy=False)

    def _clean_predict(self, x: np.ndarray) -> np.ndarray:
        x = x[:, self.feature_keep]
        return np.where(np.isfinite(x), x, self.feature_mean[None, :]).astype(
            np.float32, copy=False
        )

    def fit(self, x: np.ndarray, y: np.ndarray):
        x = self._clean_fit(x)
        n_components = min(self.rank, x.shape[0] - 1, x.shape[1])
        self.pca = PCA(
            n_components=n_components,
            svd_solver="randomized",
            random_state=self.seed,
        )
        z = self.pca.fit_transform(x)
        self.ridge = Ridge(alpha=self.alpha)
        self.ridge.fit(z, y)
        return self

    def predict(self, x: np.ndarray) -> np.ndarray:
        z = self.pca.transform(self._clean_predict(x))
        return self.ridge.predict(z).astype(np.float32)


def feature_matrix(targets: list[str], profiles: dict[str, np.ndarray]):
    have = np.asarray([t in profiles for t in targets], dtype=bool)
    if not have.any():
        raise ValueError("none of the requested targets has a DepMap dependency profile")
    width = len(next(iter(profiles.values())))
    out = np.full((len(targets), width), np.nan, dtype=np.float32)
    for i, target in enumerate(targets):
        if target in profiles:
            out[i] = profiles[target]
    return out, have


def normalize_rows(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    norm = np.linalg.norm(x, axis=1)
    return x / np.maximum(norm, 1e-12)[:, None], norm


def score_direction(truth: Truth, test_sources, prior: np.ndarray, rho: float):
    fused, _ = fuse(test_sources, BASE_W, len(truth.targets), len(truth.axis))
    base = truth.base
    fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
    prior = np.maximum(base[None, :] + prior, 0.0) - base[None, :]

    unit_i, norm_i = normalize_rows(truth.inc)
    unit_f, norm_f = normalize_rows(fused)
    unit_p, norm_p = normalize_rows(prior)
    # Missing DepMap predictions are an exact fallback to current fusion.
    unit_p[norm_p == 0] = unit_f[norm_p == 0]
    learned = (1 - rho) * unit_f + rho * unit_p
    learned, _ = normalize_rows(learned)
    direction = 0.65 * unit_i + 0.35 * learned
    direction, _ = normalize_rows(direction)

    agree = np.nan_to_num(agreement(test_sources, len(truth.targets)), nan=0.0)
    amplitude = norm_f**0.5 * np.clip(agree, 0.02, None) * (1 + 2 * truth.ess)
    pred = direction * amplitude[:, None]
    cis = truth.cis & (pred < 0)
    pred[cis] *= 8.0

    live = (norm_i > 0) & (norm_f > 0)
    pred = pred[live][:, truth.keep]
    ta, tb = truth.ta[live], truth.tb[live]
    target = 0.5 * (ta + tb)
    denom = np.sqrt((pred * pred).sum() * (ta * tb).sum())
    c_score = float((pred * target).sum() / max(float(denom), 1e-12))
    return {
        "C": c_score,
        "pds": pds(pred, target),
        "n_targets": int(live.sum()),
        "prior_nonzero": int((norm_p > 0).sum()),
    }


def mean_results(by_truth: dict[str, dict[str, dict]]) -> dict[str, dict[str, float]]:
    arms = next(iter(by_truth.values())).keys()
    out = {}
    for arm in arms:
        out[arm] = {
            metric: float(np.mean([screen[arm][metric] for screen in by_truth.values()]))
            for metric in ("C", "pds")
        }
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--truths", default=",".join(DEFAULT_TRUTHS))
    parser.add_argument("--max-train-targets", type=int, default=1200)
    parser.add_argument("--min-source-families", type=int, default=2)
    parser.add_argument("--rank", type=int, default=50)
    parser.add_argument("--alpha", type=float, default=10.0)
    parser.add_argument("--rhos", default="0,0.1,0.25,0.5,0.75,1")
    parser.add_argument("--seed", type=int, default=20261004)
    parser.add_argument(
        "--out",
        type=Path,
        default=DATA / "campaign/20261004/prd_depmap_eval.json",
    )
    args = parser.parse_args()
    started = time.time()
    truth_names = [x for x in args.truths.split(",") if x]
    rhos = [float(x) for x in args.rhos.split(",")]
    depmap_path = DATA / "raw/depmap/CRISPRGeneEffect.csv"
    colmap = depmap_column_map(depmap_path)

    print("Loading held truths (truth halves remain evaluation-only)", flush=True)
    truths = {name: Truth(name) for name in truth_names}
    challenge = set(
        pd.read_csv(DATA / "challenge2026/pert_counts.csv").target_gene.astype(str)
    )
    held_targets = set().union(*(set(t.targets) for t in truths.values()))
    forbidden = challenge | held_targets

    train_by_truth: dict[str, list[str]] = {}
    family_count_by_truth = {}
    allowed_by_truth = {}
    needed = set(held_targets)
    for name, truth in truths.items():
        held_family = LINE[name]
        sources = [source for source in BASE_W if LINE[source] != held_family]
        allowed_by_truth[name] = sources
        selected, family_count = select_training_targets(
            sources,
            set(colmap),
            forbidden,
            args.min_source_families,
            args.max_train_targets,
            args.seed,
        )
        if set(selected) & forbidden:
            raise AssertionError("forbidden target entered the training set")
        train_by_truth[name] = selected
        family_count_by_truth[name] = family_count
        needed.update(selected)
        print(
            f"{name}: held_family={held_family} sources={sources} "
            f"train_targets={len(selected)} test_targets={len(truth.targets)}",
            flush=True,
        )

    print(f"Loading DepMap profiles for {len(needed)} genes once", flush=True)
    profiles = load_depmap_profiles(depmap_path, needed, colmap)
    results: dict[str, dict[str, dict]] = {}
    diagnostics = {}

    for truth_index, (name, truth) in enumerate(truths.items()):
        print(f"\n=== {name} ===", flush=True)
        train_targets = train_by_truth[name]
        test_targets = truth.targets.astype(str).tolist()
        train_sources, test_sources = load_joint_sources(
            allowed_by_truth[name], train_targets, test_targets, truth.axis
        )
        y_train, den = fuse(
            train_sources, BASE_W, len(train_targets), len(truth.axis)
        )
        response_rows = np.linalg.norm(y_train, axis=1) > 0
        x_train, feature_rows = feature_matrix(train_targets, profiles)
        fit_rows = response_rows & feature_rows
        x_test, test_have = feature_matrix(test_targets, profiles)
        print(
            f"fit rows={int(fit_rows.sum())}/{len(train_targets)}; "
            f"test DepMap={int(test_have.sum())}/{len(test_targets)}",
            flush=True,
        )
        model = DepMapRidge(args.rank, args.alpha, args.seed + truth_index)
        model.fit(x_train[fit_rows], y_train[fit_rows].astype(np.float32, copy=False))
        prior = np.zeros((len(test_targets), len(truth.axis)), dtype=np.float32)
        prior[test_have] = model.predict(x_test[test_have])

        rng = np.random.default_rng(args.seed + 10_000 + truth_index)
        shuffled = np.zeros_like(prior)
        perm = rng.permutation(np.flatnonzero(test_have))
        shuffled[test_have] = model.predict(x_test[perm])

        screen = {}
        for rho in rhos:
            key = f"prd_rho_{rho:g}"
            neg = f"permuted_rho_{rho:g}"
            screen[key] = score_direction(truth, test_sources, prior, rho)
            screen[neg] = score_direction(truth, test_sources, shuffled, rho)
            print(
                f"rho={rho:g} C={screen[key]['C']:.4f} "
                f"pds={screen[key]['pds']:.4f} | perm C={screen[neg]['C']:.4f} "
                f"pds={screen[neg]['pds']:.4f}",
                flush=True,
            )
        results[name] = screen
        diagnostics[name] = {
            "held_family": LINE[name],
            "response_sources": allowed_by_truth[name],
            "n_train_targets": len(train_targets),
            "n_fit_targets": int(fit_rows.sum()),
            "n_test_targets": len(test_targets),
            "n_test_depmap": int(test_have.sum()),
            "training_family_count": dict(Counter(family_count_by_truth[name].values())),
            "pca_explained_variance": float(model.pca.explained_variance_ratio_.sum()),
            "forbidden_overlap": sorted(set(train_targets) & forbidden),
            "mean_output_gene_coverage": float((den > 0).mean()),
        }
        del train_sources, test_sources, y_train, den, prior, shuffled

    payload = {
        "method": "independent PCA(DepMap dependency profile) + multi-output ridge",
        "paper": PAPER,
        "repository": REPOSITORY,
        "license_audit": {
            "paper": "CC-BY 4.0",
            "repository_readme_claim": "MIT",
            "repository_license_file_present": False,
            "implementation": "independent; no repository code copied",
        },
        "config": {
            **vars(args),
            "out": str(args.out),
            "truths": truth_names,
            "rhos": rhos,
            "n_forbidden_targets": len(forbidden),
            "challenge_targets": len(challenge),
            "held_target_union": len(held_targets),
        },
        "diagnostics": diagnostics,
        "screens": results,
        "mean": mean_results(results),
        "elapsed_seconds": time.time() - started,
        "command": " ".join(sys.argv),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2, default=str))
    print(f"\nWrote {args.out}", flush=True)
    print(json.dumps(payload["mean"], indent=2), flush=True)


if __name__ == "__main__":
    main()
