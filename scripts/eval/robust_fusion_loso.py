"""Leakage-safe robust fusion study across whole held-out cell-line families.

This is deliberately an effect-space experiment, not a submission builder.  For each
truth screen, every source from the truth's cell-line family is excluded before any
target-level source agreement is computed.  It compares:

* the production fixed weighted mean;
* equal screen and equal study-family means;
* target-wise reliability weights derived only from cross-source agreement; and
* a rank-one latent direction from the source-by-gene Gram matrix.

Both centred and uncentred public effects can be evaluated.  Split-half SE shrinkage
and destination-expression re-expression match the production pooled head.  Results
are noise-corrected pooled cosine (``C``) and panel-excluded retrieval (``pds``).
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from vcc26.hybrid import HybridPredictor
from vcc26.pooled_fusion import Source, TS, load_source, reexpress, se_shrink


DATA = DATA_ROOT

LINE = {
    "replogle_k562_gwps": "K562",
    "viperturb_k562": "K562",
    "orion_hct116": "HCT116",
    "orion_hek293t": "HEK293T",
    "kolf2026": "iPSC",
    "tcell_rest": "T",
    "tcell_stim8hr": "T",
    "tcell_stim48hr": "T",
    "whitehead_h1": "H1",
    "vcc2025_h1_full": "H1",
    "telohaec_schnitzler": "TeloHAEC",
}

# Correlated states/studies count once in ``family_equal``.  HCT116 and HEK293T
# remain separate: they are different destination cell lines despite one data source.
STUDY = {
    "replogle_k562_gwps": "replogle_k562",
    "viperturb_k562": "viperturb_k562",
    "orion_hct116": "orion_hct116",
    "orion_hek293t": "orion_hek293t",
    "kolf2026": "kolf",
    "tcell_rest": "tcell",
    "tcell_stim8hr": "tcell",
    "tcell_stim48hr": "tcell",
    "whitehead_h1": "whitehead_h1",
    "vcc2025_h1_full": "vcc2025_h1",
    "telohaec_schnitzler": "telohaec",
}

CORE = {
    "replogle_k562_gwps": 1.0,
    "viperturb_k562": 1.0,
    "orion_hct116": 2.0,
    "orion_hek293t": 2.0,
    "kolf2026": 0.5,
    "tcell_rest": 1.0,
    "tcell_stim8hr": 1.0,
    "tcell_stim48hr": 1.0,
}
EXTENDED = {
    **CORE,
    "whitehead_h1": 1.0,
    "vcc2025_h1_full": 2.0,
    "telohaec_schnitzler": 1.0,
}

CORPUS_LINE = {
    "replogle_k562_gwps": "K562",
    "xatlas_hct116": "HCT116",
    "xatlas_hek293t": "HEK293T",
}


def pds(pred: np.ndarray, truth: np.ndarray) -> float:
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    tn = truth / np.maximum(np.linalg.norm(truth, axis=1, keepdims=True), 1e-12)
    sim = pn @ tn.T
    diag = np.diag(sim)[:, None]
    rank = (sim > diag).sum(1) + ((sim == diag).sum(1) - 1) / 2
    return float(np.mean(1 - rank / max(len(pred) - 1, 1)))


def incumbent(truth: Source, line: str, targets: np.ndarray) -> np.ndarray:
    config = json.loads(
        (DATA / "submissions/20260929_cap_grade/effects/config.json").read_text()
    )
    config = dict(config.get("identity", {}).get("config", config))
    config["corpora"] = [
        name
        for name in config.get(
            "corpora", ["replogle_k562_gwps", "xatlas_hct116"]
        )
        if CORPUS_LINE.get(name) != line
    ]
    if line == "T":
        config["mix"] = 0.0
    lfc = HybridPredictor(config).predict(list(targets), truth.control)
    lfc = np.clip(
        lfc * float(config.get("scale", 1.0)),
        -float(config.get("trans_cap", 8.0)),
        float(config.get("trans_cap", 8.0)),
    )
    q = truth.control[None, :] * np.exp2(lfc)
    q /= q.sum(axis=1, keepdims=True)
    base = np.log1p(TS * truth.control)
    return np.log1p(TS * q) - base[None, :]


@dataclass
class Aligned:
    name: str
    study: str
    value: np.ndarray
    mask: np.ndarray
    base_weight: float


def align(source: Source, n_targets: int, n_genes: int, weight: float) -> Aligned:
    value = np.zeros((n_targets, n_genes), dtype=np.float32)
    value[source.rows] = source.d
    row = np.zeros(n_targets, dtype=bool)
    row[source.rows] = True
    mask = row[:, None] & source.measured[None, :]
    return Aligned(source.name, STUDY[source.name], value, mask, float(weight))


def weighted_mean(sources: list[Aligned], weights: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    shape = sources[0].value.shape
    num = np.zeros(shape, dtype=np.float64)
    den = np.zeros(shape, dtype=np.float64)
    for source, weight in zip(sources, weights):
        if weight <= 0:
            continue
        num += weight * source.value
        den += weight * source.mask
    return (
        np.divide(num, den, out=np.zeros_like(num), where=den > 0).astype(np.float32),
        den > 0,
    )


def family_equal(sources: list[Aligned]) -> tuple[np.ndarray, np.ndarray]:
    families: list[tuple[np.ndarray, np.ndarray]] = []
    for family in sorted({source.study for source in sources}):
        members = [source for source in sources if source.study == family]
        families.append(weighted_mean(members, np.ones(len(members))))
    shape = sources[0].value.shape
    num = np.zeros(shape, dtype=np.float64)
    den = np.zeros(shape, dtype=np.float64)
    for value, mask in families:
        num += value
        den += mask
    return (
        np.divide(num, den, out=np.zeros_like(num), where=den > 0).astype(np.float32),
        den > 0,
    )


def row_agreement_weights(
    sources: list[Aligned], keep: np.ndarray, temperature: float
) -> tuple[np.ndarray, dict[str, float]]:
    """Per-target source weights from leave-truth-out cross-source cosine only."""
    n_targets = sources[0].value.shape[0]
    out = np.zeros((len(sources), n_targets), dtype=np.float64)
    pair_values = []
    for row in range(n_targets):
        active = [i for i, source in enumerate(sources) if source.mask[row].any()]
        if not active:
            continue
        if len(active) == 1:
            out[active[0], row] = 1.0
            continue
        scores = np.zeros(len(active), dtype=np.float64)
        counts = np.zeros(len(active), dtype=np.float64)
        for ai, i in enumerate(active):
            for aj in range(ai + 1, len(active)):
                j = active[aj]
                common = keep & sources[i].mask[row] & sources[j].mask[row]
                x = sources[i].value[row, common].astype(np.float64)
                y = sources[j].value[row, common].astype(np.float64)
                denom = np.linalg.norm(x) * np.linalg.norm(y)
                if denom <= 0:
                    continue
                cosine = float(x @ y / denom)
                pair_values.append(cosine)
                scores[ai] += cosine
                scores[aj] += cosine
                counts[ai] += 1
                counts[aj] += 1
        scores = np.divide(scores, counts, out=np.zeros_like(scores), where=counts > 0)
        z = (scores - scores.max()) / max(temperature, 1e-6)
        w = np.exp(np.clip(z, -50, 0))
        w /= w.sum()
        for i, weight in zip(active, w):
            out[i, row] = weight
    summary = {
        "pair_cos_mean": float(np.mean(pair_values)) if pair_values else 0.0,
        "pair_cos_median": float(np.median(pair_values)) if pair_values else 0.0,
    }
    return out, summary


def row_weighted_mean(
    sources: list[Aligned], row_weights: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    shape = sources[0].value.shape
    num = np.zeros(shape, dtype=np.float64)
    den = np.zeros(shape, dtype=np.float64)
    for i, source in enumerate(sources):
        w = row_weights[i, :, None]
        num += w * source.value
        den += w * source.mask
    return (
        np.divide(num, den, out=np.zeros_like(num), where=den > 0).astype(np.float32),
        den > 0,
    )


def latent_rank1(
    sources: list[Aligned], keep: np.ndarray, reference: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """First cross-source latent direction per target, oriented to the source mean."""
    n_targets, n_genes = reference.shape
    out = np.zeros((n_targets, n_genes), dtype=np.float32)
    covered = np.zeros((n_targets, n_genes), dtype=bool)
    for row in range(n_targets):
        active = [source for source in sources if source.mask[row].any()]
        if not active:
            continue
        if len(active) == 1:
            out[row] = active[0].value[row]
            covered[row] = active[0].mask[row]
            continue
        common = keep.copy()
        for source in active:
            common &= source.mask[row]
        if common.sum() < 100:
            common = keep & np.logical_or.reduce([source.mask[row] for source in active])
        X = np.stack([source.value[row, common] for source in active]).astype(np.float64)
        norms = np.linalg.norm(X, axis=1, keepdims=True)
        X = np.divide(X, norms, out=np.zeros_like(X), where=norms > 0)
        gram = X @ X.T
        values, vectors = np.linalg.eigh(gram)
        coeff = vectors[:, -1]
        if coeff.sum() < 0:
            coeff = -coeff
        # Reconstruct over the full gene axis with measured-value normalization.
        num = np.zeros(n_genes, dtype=np.float64)
        den = np.zeros(n_genes, dtype=np.float64)
        for c, source, norm in zip(coeff, active, norms[:, 0]):
            if norm <= 0:
                continue
            num += c * source.value[row] / norm
            den += abs(c) * source.mask[row]
        direction = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
        ref_norm = np.linalg.norm(reference[row, keep])
        direction_norm = np.linalg.norm(direction[keep])
        if direction_norm > 0:
            direction *= ref_norm / direction_norm
        out[row] = direction.astype(np.float32)
        covered[row] = den > 0
    return out, covered


def destination_effect(
    fused: np.ndarray, base: np.ndarray
) -> np.ndarray:
    return np.maximum(base[None, :] + fused, 0.0) - base[None, :]


def score(
    incumbent_effect: np.ndarray,
    fused_effect: np.ndarray,
    truth: Source,
    keep: np.ndarray,
    lambdas: list[float],
) -> list[dict]:
    ta = truth.da[:, keep].astype(np.float64)
    tb = truth.db[:, keep].astype(np.float64)
    target = 0.5 * (ta + tb)
    truth_energy = float((ta * tb).sum())
    I = incumbent_effect[:, keep]
    F = fused_effect[:, keep]
    n_i = np.linalg.norm(I, axis=1, keepdims=True)
    n_f = np.linalg.norm(F, axis=1, keepdims=True)
    live = (n_i[:, 0] > 0) & (n_f[:, 0] > 0)
    rows = []
    for lam in lambdas:
        unit = (
            (1 - lam) * I / np.maximum(n_i, 1e-12)
            + lam * F / np.maximum(n_f, 1e-12)
        )
        unit /= np.maximum(np.linalg.norm(unit, axis=1, keepdims=True), 1e-12)
        prediction = unit * np.where(n_f > 0, n_f, n_i)
        P = prediction[live]
        T = target[live]
        A = ta[live]
        B = tb[live]
        denominator = np.sqrt(
            max(float((P * P).sum()) * float((A * B).sum()), 1e-30)
        )
        rows.append(
            {
                "lam": lam,
                "C": float((P * T).sum()) / denominator,
                "pds": pds(P, T),
                "n": int(live.sum()),
                "truth_energy": truth_energy,
            }
        )
    return rows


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
    parser.add_argument("--sources", choices=["core", "extended"], default="extended")
    parser.add_argument("--center", default="0,1")
    parser.add_argument("--reexpress", type=int, default=1)
    parser.add_argument("--se-shrink", type=float, default=1.5)
    parser.add_argument("--temperatures", default="0.02,0.05,0.1,0.2")
    parser.add_argument("--lams", default="0.35,0.5,0.65,0.8,1")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    panel = pd.read_csv(DATA / "challenge2026/pert_counts.csv").target_gene.astype(str).to_numpy()
    genes = pd.read_csv(DATA / "challenge2026/gene_names.csv").iloc[:, 0].astype(str).to_numpy()
    panel_mask = np.isin(genes, panel)
    configured = EXTENDED if args.sources == "extended" else CORE
    centers = [bool(int(value)) for value in args.center.split(",")]
    temperatures = [float(value) for value in args.temperatures.split(",")]
    lambdas = [float(value) for value in args.lams.split(",")]
    records = []

    for truth_name in args.truths.split(","):
        if truth_name not in LINE:
            raise ValueError(f"unknown truth {truth_name}")
        truth = load_source(truth_name, panel, genes, center=False)
        if len(truth.rows) < 10:
            print(f"skip {truth_name}: only {len(truth.rows)} panel targets", flush=True)
            continue
        line = LINE[truth_name]
        truth_targets = panel[truth.rows]
        inc = incumbent(truth, line, truth_targets)
        keep = truth.measured & ~panel_mask
        base = np.log1p(TS * truth.control)

        for center in centers:
            aligned = []
            for name, weight in configured.items():
                if LINE[name] == line:
                    continue
                source = load_source(name, panel, genes, center=center)
                if args.reexpress:
                    source = reexpress(source, truth.control, "sens")
                if args.se_shrink > 0:
                    source = se_shrink(source, args.se_shrink)
                if len(source.rows):
                    # Align directly to truth rows, not the full panel, to keep robust
                    # estimators and their coverage masks compact and unambiguous.
                    lookup = {int(row): i for i, row in enumerate(source.rows)}
                    local_rows = [lookup.get(int(row), -1) for row in truth.rows]
                    local = Source(
                        name=source.name,
                        targets=truth_targets,
                        rows=np.flatnonzero(np.asarray(local_rows) >= 0),
                        d=np.asarray(
                            [source.d[i] for i in local_rows if i >= 0], dtype=np.float32
                        ),
                        da=np.empty((0, len(genes)), dtype=np.float32),
                        db=np.empty((0, len(genes)), dtype=np.float32),
                        measured=source.measured,
                        control=source.control,
                        common=source.common,
                    )
                    if len(local.rows):
                        aligned.append(align(local, len(truth.rows), len(genes), weight))
            if not aligned:
                continue

            variants: dict[str, tuple[np.ndarray, np.ndarray, dict]] = {}
            production, production_mask = weighted_mean(
                aligned, np.asarray([source.base_weight for source in aligned])
            )
            variants["production_mean"] = (production, production_mask, {})
            equal, equal_mask = weighted_mean(aligned, np.ones(len(aligned)))
            variants["screen_equal"] = (equal, equal_mask, {})
            family, family_mask = family_equal(aligned)
            variants["family_equal"] = (family, family_mask, {})
            for temperature in temperatures:
                weights, summary = row_agreement_weights(aligned, keep, temperature)
                value, mask = row_weighted_mean(aligned, weights)
                variants[f"agreement_t{temperature:g}"] = (
                    value,
                    mask,
                    {**summary, "mean_max_weight": float(weights.max(0).mean())},
                )
            latent, latent_mask = latent_rank1(aligned, keep, family)
            variants["latent_rank1"] = (latent, latent_mask, {})

            for method, (fused, mask, diagnostics) in variants.items():
                effect = destination_effect(fused, base)
                for metrics in score(inc, effect, truth, keep, lambdas):
                    record = {
                        "truth": truth_name,
                        "line": line,
                        "n_truth": len(truth.rows),
                        "sources": args.sources,
                        "center": int(center),
                        "reexpress": args.reexpress,
                        "se_shrink": args.se_shrink,
                        "method": method,
                        "covered_targets": int(mask.any(axis=1).sum()),
                        **diagnostics,
                        **metrics,
                    }
                    records.append(record)
                    print(json.dumps(record), flush=True)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1) + "\n")


if __name__ == "__main__":
    main()
