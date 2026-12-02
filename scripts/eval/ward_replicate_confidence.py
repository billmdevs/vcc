"""Replicate-supervised, calls-only DE confidence experiment.

This is deliberately not a submission builder.  It learns whether the incumbent
sign is trustworthy from one Ward/Maffa guide construct and evaluates the rank on
the other construct.  Two orientations (guide 0 -> guide 1 and guide 1 -> guide 0)
are fit independently.  Challenge perturbation targets and challenge-panel readout
genes are excluded from fitting and model selection.

The deployable object is only a within-target ordering.  It preserves the incumbent
LFC matrix, sign, support, and multiset of absolute call magnitudes exactly, so the
expression profile is unchanged.  ``emission_probe`` can then use the reordered
``call_lfc`` for its mean-preserving graded tilt.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from scipy.special import expit, logit
from sklearn.ensemble import HistGradientBoostingClassifier

from vcc26.provenance import atomic_json, file_identity, stable_seed


DATA = DATA_ROOT
ROOT = DATA / "campaign/20261001_blog_review/ward"
TRAIN_CONTEXTS = frozenset(
    ["HCT15", "HKGZCC", "JVE127", "KMRC20", "KYSE140", "MG63",
     "ONE58", "RPMI7951", "SKGII", "SNU8"]
)
VALID_CONTEXTS = frozenset(["KYSE450", "SLR23", "U343"])
TEST_CONTEXTS = frozenset(["C4I", "T3M5", "UMRC3"])
FEATURE_NAMES = [
    "lfc", "log_abs_lfc", "within_target_abs_rank", "readout_logcpm",
    "target_logcpm", "readout_context_deviation", "target_context_deviation",
    "target_log_norm", "log_abs_over_gene_mean",
]


def rank01(x: np.ndarray) -> np.ndarray:
    """Stable [0,1] ranks; zero-length input stays zero-length."""
    if not len(x):
        return np.empty(0, dtype=np.float32)
    order = np.argsort(x, kind="stable")
    out = np.empty(len(x), dtype=np.float32)
    out[order] = np.arange(len(x), dtype=np.float32) / max(len(x) - 1, 1)
    return out


def context_features(
    base: np.ndarray,
    control_p: np.ndarray,
    targets: np.ndarray,
    genes: np.ndarray,
    center: np.ndarray,
) -> np.ndarray:
    """Identity-free deployment features, shape target x gene x feature."""
    logcpm = np.log1p(control_p * 1e6).astype(np.float32)
    lookup = {g: i for i, g in enumerate(genes)}
    own = np.array([lookup.get(t, -1) for t in targets])
    target_cpm = np.where(own >= 0, logcpm[np.maximum(own, 0)], 0.0)
    deviation = logcpm - center
    target_deviation = np.where(own >= 0, deviation[np.maximum(own, 0)], 0.0)
    target_norm = np.log1p(np.linalg.norm(base, axis=1)).astype(np.float32)
    gene_mean = np.mean(np.abs(base), axis=0)
    features = np.empty((*base.shape, len(FEATURE_NAMES)), dtype=np.float32)
    features[:, :, 0] = base
    features[:, :, 1] = np.log1p(np.abs(base))
    for i in range(len(base)):
        features[i, :, 2] = rank01(np.abs(base[i]))
    features[:, :, 3] = logcpm[None, :]
    features[:, :, 4] = target_cpm[:, None]
    features[:, :, 5] = deviation[None, :]
    features[:, :, 6] = target_deviation[:, None]
    features[:, :, 7] = target_norm[:, None]
    features[:, :, 8] = np.log1p(np.abs(base) / np.maximum(gene_mean[None, :], 1e-6))
    return features


def guide_effect(guide: np.ndarray, control: np.ndarray, eps_cpm: float = 5.0) -> np.ndarray:
    gp = guide.astype(np.float64) / max(float(guide.sum()), 1.0) * 1e6
    cp = control.astype(np.float64) / max(float(control.sum()), 1.0) * 1e6
    return np.log2((gp + eps_cpm) / (cp + eps_cpm)).astype(np.float32)


def selected_indices(base: np.ndarray, effect: np.ndarray, seed: int, n_each: int = 512) -> np.ndarray:
    """Signal, incumbent-head, and random genes; fixed before seeing the other guide."""
    live = np.flatnonzero(base != 0)
    if not len(live):
        return live
    n = min(n_each, len(live))
    hi_effect = live[np.argpartition(-np.abs(effect[live]), n - 1)[:n]]
    hi_base = live[np.argpartition(-np.abs(base[live]), n - 1)[:n]]
    rng = np.random.default_rng(seed)
    random = rng.choice(live, size=n, replace=False)
    return np.unique(np.concatenate([hi_effect, hi_base, random]))


def build_training(z, measured, readout_keep, basefull, center, source_guide: int):
    contexts = z["contexts"].astype(str)
    targets = z["targets"].astype(str)
    genes = z["genes"][measured].astype(str)
    held_target = np.array([stable_seed(20261001, "ward-target", t) % 5 == 0 for t in targets])
    rows_x, rows_y, rows_w = [], [], []
    for c, context in enumerate(contexts):
        if context not in TRAIN_CONTEXTS:
            continue
        controls = np.asarray(z["control"][c])[:, measured]
        cp = controls.sum(0)
        cp /= max(float(cp.sum()), 1.0)
        base = basefull.copy()
        base[:, cp * 1e6 < 0.5] = 0.0
        feat = context_features(base, cp, targets, genes, center)
        valid = (z["cells"][c].min(1) >= 10) & ~held_target
        for t in np.flatnonzero(valid):
            effect = guide_effect(
                np.asarray(z["guide"][c, t, source_guide])[measured],
                controls[source_guide],
            )
            ix = selected_indices(
                base[t], effect, stable_seed(20261004, "repconf", context, str(targets[t]), source_guide)
            )
            ix = ix[readout_keep[ix]]
            if not len(ix):
                continue
            # The target is whether the incumbent's committed sign agrees with this guide.
            y = (np.sign(base[t, ix]) == np.sign(effect[ix])).astype(np.uint8)
            # Strong responses receive more weight, but no hard significance call from the
            # same guide is used.  Clipping prevents one count-ratio outlier dominating.
            w = np.clip(np.abs(effect[ix]), 0.05, 2.0).astype(np.float32)
            rows_x.append(feat[t, ix])
            rows_y.append(y)
            rows_w.append(w)
    return np.concatenate(rows_x), np.concatenate(rows_y), np.concatenate(rows_w)


def model_score(model, feat: np.ndarray) -> np.ndarray:
    shape = feat.shape[:2]
    p = model.predict_proba(feat.reshape(-1, feat.shape[-1]))[:, 1]
    return p.reshape(shape)


def priority(base: np.ndarray, probability: np.ndarray, gamma: float) -> np.ndarray:
    """Within-target rank score; gamma=0 is exactly the incumbent |LFC| order."""
    out = np.full_like(base, -np.inf, dtype=np.float64)
    for t in range(len(base)):
        live = np.flatnonzero(base[t] != 0)
        if not len(live):
            continue
        rb = rank01(np.abs(base[t, live])).astype(np.float64)
        # Bounded log-odds avoids a few saturated tree leaves overwhelming all magnitude.
        rp = np.clip(logit(np.clip(probability[t, live], 0.02, 0.98)), -3.0, 3.0) / 6.0
        out[t, live] = rb + gamma * rp
    return out


def guide_rank_metrics(base, score, truth, readout_keep, relevant_n=500):
    """Guide-independent reach/fidelity proxies used only for Ward selection/testing."""
    reach, fidelity = [], []
    for t in range(len(base)):
        live = np.flatnonzero((base[t] != 0) & readout_keep)
        if len(live) < 20:
            continue
        n = min(relevant_n, len(live))
        relevant = live[np.argpartition(-np.abs(truth[t, live]), n - 1)[:n]]
        order = relevant[np.argsort(-score[t, relevant], kind="stable")]
        match = np.sign(base[t, order]) == np.sign(truth[t, order])
        purity = np.cumsum(match) / np.arange(1, len(match) + 1)
        passing = np.flatnonzero(purity >= 0.9)
        reach.append((passing[-1] + 1) / len(relevant) if len(passing) else 0.0)
        broad_n = min(6000, len(live))
        broad = live[np.argpartition(-score[t, live], broad_n - 1)[:broad_n]]
        fidelity.append(float(np.mean(np.sign(base[t, broad]) == np.sign(truth[t, broad]))))
    return {"reach": float(np.mean(reach)), "fidelity": float(np.mean(fidelity)), "targets": len(reach)}


def evaluate_orientation(z, measured, readout_keep, basefull, center, model, truth_guide, contexts_wanted, gamma):
    contexts = z["contexts"].astype(str)
    targets = z["targets"].astype(str)
    genes = z["genes"][measured].astype(str)
    records = []
    for c, context in enumerate(contexts):
        if context not in contexts_wanted:
            continue
        controls = np.asarray(z["control"][c])[:, measured]
        cp = controls.sum(0)
        cp /= max(float(cp.sum()), 1.0)
        valid = z["cells"][c].min(1) >= 10
        ts = np.flatnonzero(valid)
        if not len(ts):
            continue
        base = basefull[ts].copy()
        base[:, cp * 1e6 < 0.5] = 0.0
        feat = context_features(base, cp, targets[ts], genes, center)
        prob = model_score(model, feat)
        truth = np.stack([
            guide_effect(np.asarray(z["guide"][c, t, truth_guide])[measured], controls[truth_guide])
            for t in ts
        ])
        incumbent = priority(base, np.full_like(base, 0.5), 0.0)
        candidate = priority(base, prob, gamma)
        b = guide_rank_metrics(base, incumbent, truth, readout_keep)
        q = guide_rank_metrics(base, candidate, truth, readout_keep)
        records.append({
            "context": context, "truth_guide": truth_guide,
            "baseline": b, "candidate": q,
            "delta_reach": q["reach"] - b["reach"],
            "delta_fidelity": q["fidelity"] - b["fidelity"],
        })
    return records


def reordered_calls(base: np.ndarray, probability: np.ndarray, gamma: float) -> np.ndarray:
    """Preserve sign/support/absolute-value multiset; change ordering only."""
    score = priority(base, probability, gamma)
    calls = np.zeros_like(base)
    for t in range(len(base)):
        live = np.flatnonzero(base[t] != 0)
        if not len(live):
            continue
        order = live[np.argsort(-score[t, live], kind="stable")]
        magnitudes = np.sort(np.abs(base[t, live]))[::-1]
        calls[t, order] = np.sign(base[t, order]) * magnitudes
    return calls


def deploy(args, models, center, gamma):
    effects = []
    for spec in args.deploy:
        name, fixture, source, out = spec.split("=", 3)
        source, fixture, out = Path(source), Path(fixture), Path(out)
        with np.load(source) as f:
            targets = f["targets"].astype(str)
            genes = f["genes"].astype(str)
            base = f["lfc"].astype(np.float64)
        import anndata as ad
        visible = ad.read_h5ad(fixture / "visible.h5ad", backed="r")
        if not np.array_equal(visible.var_names.astype(str), genes):
            raise ValueError(f"{name}: fixture/source gene axes differ")
        matrix = visible.X.to_memory() if hasattr(visible.X, "to_memory") else visible.X
        sums = np.asarray(matrix.sum(0)).ravel().astype(np.float64)
        visible.file.close()
        cp = sums / max(float(sums.sum()), 1.0)
        # Center was learned on the Ward measured axis. Missing genes use zero deviation;
        # no identity embedding or fitted per-gene coefficient exists.
        with np.load(ROOT / "replicate_confidence_center.npz") as f:
            train_genes, train_center = f["genes"].astype(str), f["center"]
        lookup = {g: i for i, g in enumerate(train_genes)}
        destination_center = np.log1p(cp * 1e6).astype(np.float32)
        for j, g in enumerate(genes):
            if g in lookup:
                destination_center[j] = train_center[lookup[g]]
        feat = context_features(base, cp, targets, genes, destination_center)
        prob = np.mean([model_score(model, feat) for model in models], axis=0)
        calls = reordered_calls(base, prob, gamma)
        if not np.array_equal(np.sign(calls), np.sign(base)):
            raise AssertionError("call signs changed")
        for t in range(len(base)):
            if not np.array_equal(np.sort(np.abs(calls[t])), np.sort(np.abs(base[t]))):
                raise AssertionError("call magnitude multiset changed")
        out.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out, targets=targets, genes=genes, lfc=base, call_lfc=calls)
        effects.append({
            "name": name, "fixture": str(fixture), "source": file_identity(source),
            "output": file_identity(out), "profile_bit_identical": True,
            "sign_bit_identical": True, "magnitude_multiset_bit_identical": True,
        })
    return effects


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--deploy", action="append", default=[], metavar="NAME=FIXTURE=SOURCE=OUT",
        help="optional fixture/effect deployment; may be repeated",
    )
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    z = np.load(ROOT / "counts.npz", mmap_mode="r")
    measured = z["measured"]
    genes = z["genes"][measured].astype(str)
    targets = z["targets"].astype(str)
    panel = set(pd.read_csv(DATA / "challenge2026/pert_counts.csv").target_gene.astype(str))
    target_overlap = sorted(set(targets) & panel)
    if target_overlap:
        raise ValueError(f"Ward perturbation targets overlap challenge panel: {target_overlap}")
    readout_keep = np.array([g not in panel for g in genes])
    controls = np.asarray(z["control"])[:, :, measured].sum(1)
    controls /= np.maximum(controls.sum(1, keepdims=True), 1.0)
    center = np.log1p(controls[[c in TRAIN_CONTEXTS for c in z["contexts"].astype(str)]] * 1e6).mean(0).astype(np.float32)
    np.savez_compressed(ROOT / "replicate_confidence_center.npz", genes=genes, center=center)
    basefull = np.load(ROOT / "hybrid_base.npy")[:, measured].astype(np.float32)

    models, internal = [], []
    for source_guide in (0, 1):
        X, y, weight = build_training(z, measured, readout_keep, basefull, center, source_guide)
        model = HistGradientBoostingClassifier(
            loss="log_loss", learning_rate=0.08, max_iter=160, max_leaf_nodes=31,
            min_samples_leaf=80, l2_regularization=1.0,
            random_state=20261004 + source_guide,
        )
        model.fit(X, y, sample_weight=weight)
        joblib.dump(model, args.out / f"guide{source_guide}_model.joblib")
        models.append(model)
        internal.append({
            "source_guide": source_guide, "rows": len(y), "positive_fraction": float(y.mean()),
        })
        del X, y, weight

    # One gamma is selected on the independent opposite guide in validation contexts.
    sweep = []
    for gamma in (0.25, 0.5, 1.0, 1.5):
        orientations = []
        for source_guide, model in enumerate(models):
            rec = evaluate_orientation(
                z, measured, readout_keep, basefull, center, model, 1 - source_guide,
                VALID_CONTEXTS, gamma,
            )
            orientations.append({
                "source_guide": source_guide, "truth_guide": 1 - source_guide,
                "contexts": rec,
                "mean_delta_reach": float(np.mean([r["delta_reach"] for r in rec])),
                "mean_delta_fidelity": float(np.mean([r["delta_fidelity"] for r in rec])),
            })
        sweep.append({
            "gamma": gamma, "orientations": orientations,
            "min_orientation_delta_reach": min(o["mean_delta_reach"] for o in orientations),
            "mean_delta_reach": float(np.mean([o["mean_delta_reach"] for o in orientations])),
        })
    eligible = [r for r in sweep if r["min_orientation_delta_reach"] > 0]
    selected = max(eligible, key=lambda r: r["mean_delta_reach"]) if eligible else None
    result = {
        "design": {
            "challenge_perturbation_target_overlap": target_overlap,
            "challenge_readout_genes_excluded_from_fit_selection": int((~readout_keep).sum()),
            "features": FEATURE_NAMES, "train_contexts": sorted(TRAIN_CONTEXTS),
            "validation_contexts": sorted(VALID_CONTEXTS), "test_contexts": sorted(TEST_CONTEXTS),
            "source": file_identity(ROOT / "counts.npz"),
            "baseline": file_identity(ROOT / "hybrid_base.npy"),
            "script": file_identity(__file__),
        },
        "training": internal,
        "validation_sweep": sweep,
        "selected": selected,
    }
    if selected is None:
        result["decision"] = "reject_before_test: no gamma improves reach in both guide orientations"
        atomic_json(args.out / "result.json", result)
        print(json.dumps(result, indent=2))
        return
    gamma = selected["gamma"]
    test = []
    for source_guide, model in enumerate(models):
        rec = evaluate_orientation(
            z, measured, readout_keep, basefull, center, model, 1 - source_guide,
            TEST_CONTEXTS, gamma,
        )
        test.append({
            "source_guide": source_guide, "truth_guide": 1 - source_guide,
            "contexts": rec,
            "mean_delta_reach": float(np.mean([r["delta_reach"] for r in rec])),
            "mean_delta_fidelity": float(np.mean([r["delta_fidelity"] for r in rec])),
        })
    result["test"] = test
    if min(r["mean_delta_reach"] for r in test) <= 0:
        result["decision"] = "reject_before_official: held contexts fail guide-orientation stability"
    else:
        result["decision"] = "internal_gate_pass; official fixture scoring required"
        result["deployments"] = deploy(args, models, center, gamma) if args.deploy else []
    atomic_json(args.out / "result.json", result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
