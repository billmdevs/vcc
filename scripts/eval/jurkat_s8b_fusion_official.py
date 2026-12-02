"""Paired official test of S8b pooled effects plus the Jurkat fusion program.

The per-cell/call head and renderer are identical in every arm.  Only the
pooled moment changes: a validation twin of Claude's frozen S8b recipe is the
baseline, and the candidate applies the already-selected Jurkat program with
the same coefficient-preserving transport used for context A.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from blend_bulk_abc import control_pca_smooth, weak_pds_transform, weak_source_blend
from build_matched_effects import scored_to_lfc
from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from cis_boost_effects import neighbours
from emission_probe import parse_arm, run
from vcc26 import challenge
from vcc26.atlas import Screen, realize
from vcc26.pooled_fusion import (TS, Source, agreement, fuse, load_source, reexpress,
                                 se_shrink)
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
FIXTURE = DATA / "campaign/20261008/jurkat_fusion_program/official_test/fixture_test20"
SCORER = DATA / "campaign/20261008/jurkat_fusion_program/official_test/scorer"
INCUMBENT = DATA / "campaign/20261001/confirm_kolf_zscore/jurkat/baseline.npz"
FOUNDATION = DATA / "campaign/20261008/jurkat_fusion_program/foundation.npz"
MODEL = DATA / "campaign/20261008/jurkat_fusion_program/model_run/model.npz"
WEIGHTS = {
    "replogle_k562_gwps": 1.0,
    "viperturb_k562": 1.0,
    "orion_hct116": 2.0,
    "orion_hek293t": 2.0,
    "kolf2026": 0.5,
    "tcell_rest": 1.0,
    "tcell_stim8hr": 1.0,
    "tcell_stim48hr": 1.0,
}


def load_fixture() -> tuple[np.ndarray, np.ndarray, sp.csr_matrix, np.ndarray]:
    meta = json.loads((FIXTURE / "manifest.json").read_text())
    targets = np.asarray(meta["targets"], dtype=str)
    visible = ad.read_h5ad(FIXTURE / "visible.h5ad")
    genes = visible.var_names.to_numpy().astype(str)
    counts = sp.csr_matrix(visible.X, dtype=np.float64)
    share = np.asarray(counts.sum(axis=0)).ravel()
    share /= share.sum()
    return targets, genes, counts, share


def incumbent_for(targets: np.ndarray, genes: np.ndarray) -> np.ndarray:
    z = np.load(INCUMBENT)
    all_targets = z["targets"].astype(str)
    if not np.array_equal(z["genes"].astype(str), genes):
        raise ValueError("Held-out Jurkat incumbent gene axis differs from fixture")
    row = {t: i for i, t in enumerate(all_targets)}
    if any(t not in row for t in targets):
        raise ValueError("Test target absent from held-out Jurkat incumbent")
    return z["lfc"].astype(np.float64)[[row[t] for t in targets]]


def mapped_source(name: str, targets: np.ndarray, genes: np.ndarray) -> Source:
    """Load a challenge-axis source and restrict it to the fixture scored genes."""
    axis = challenge.axis().astype(str)
    source = load_source(name, targets, axis, center=True)
    pos = {g: i for i, g in enumerate(axis)}
    cols = np.array([pos.get(g, -1) for g in genes], dtype=np.int64)
    if np.any(cols < 0):
        raise ValueError("Fixture contains genes outside the challenge axis")
    control = source.control[cols].copy()
    control /= control.sum()
    return Source(source.name, source.targets.copy(), source.rows.copy(),
                  source.d[:, cols].copy(), source.da[:, cols].copy(), source.db[:, cols].copy(),
                  source.measured[cols].copy(), control, source.common[cols].copy())


def s8b_twin(targets: np.ndarray, genes: np.ndarray, counts: sp.csr_matrix,
             share: np.ndarray, incumbent: np.ndarray) -> tuple[np.ndarray, dict]:
    """Reproduce S8b's pooled recipe on the held-out Jurkat fixture."""
    base = np.log1p(TS * share)
    q_inc = share[None, :] * np.exp2(incumbent)
    q_inc /= q_inc.sum(axis=1, keepdims=True)
    inc = np.log1p(TS * q_inc) - base[None, :]

    raw = [mapped_source(name, targets, genes) for name in WEIGHTS]
    sources = [se_shrink(reexpress(source, share, "sens"), 1.5) for source in raw]
    fused, denominator = fuse(sources, WEIGHTS, len(targets), len(genes), expr_gamma=1.0)
    fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
    ni = np.linalg.norm(inc, axis=1, keepdims=True)
    nf = np.linalg.norm(fused, axis=1, keepdims=True)
    direction = 0.5 * inc / np.maximum(ni, 1e-12) + 0.5 * fused / np.maximum(nf, 1e-12)
    direction /= np.maximum(np.linalg.norm(direction, axis=1, keepdims=True), 1e-12)
    amp = np.sqrt(np.where(nf > 0, nf, ni)) * np.clip(
        np.nan_to_num(agreement(sources, len(targets)), nan=0.0), 0.02, None
    )[:, None]

    ge = pd.read_csv(DATA / "raw/depmap/CRISPRGeneEffect.csv", index_col=0)
    ge.columns = [c.split(" (")[0] for c in ge.columns]
    ge = ge.loc[:, ~ge.columns.duplicated()]
    pan = (-ge.mean(axis=0)).clip(lower=0).reindex(targets).fillna(0).to_numpy()
    model_id = "ACH-000995"  # context A's frozen S8b DepMap ID (Jurkat)
    if model_id not in ge.index:
        raise ValueError(f"Frozen context-A DepMap ID missing: {model_id}")
    own = (-ge.loc[model_id]).clip(lower=0).reindex(targets).fillna(0).to_numpy()
    direction *= (1.0 + 2.0 * 0.5 * (own + pan))[:, None]

    direction = control_pca_smooth(direction, counts, targets, genes, 100, 0.3, 0.2)
    gwps = next(s for s in sources if s.name == "replogle_k562_gwps")
    direction, weak_source_rows = weak_source_blend(
        direction, gwps, base, targets, genes, weight=0.5, share=0.8
    )
    cis = neighbours(targets, genes, 10_000) & (direction < 0)
    direction[cis] *= 8.0
    direction, weak_rows = weak_pds_transform(
        direction, raw, targets, genes, share,
        share_weak=0.8, cons_factor=0.5, topk=300, nbr_rel=1.0,
    )

    gene_pos = {g: i for i, g in enumerate(genes)}
    excluded = {i: gene_pos[t] for i, t in enumerate(targets) if t in gene_pos}
    row_weights = _row_weights(len(targets), len(genes), excluded)

    def bulk_at(scale: float) -> np.ndarray:
        q = np.expm1(np.maximum(base[None, :] + scale * direction, 0.0))
        q /= q.sum(axis=1, keepdims=True)
        return q

    def budget(q: np.ndarray) -> float:
        return _across_pert_budget(np.log1p(TS * q), excluded, row_weights)

    q_target = share[None, :] * np.exp2(0.31 * incumbent)
    q_target /= q_target.sum(axis=1, keepdims=True)
    target_budget = budget(q_target)
    lo, hi = 0.0, 1.0
    while budget(bulk_at(hi)) < target_budget and hi < 64:
        hi *= 2.0
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        if budget(bulk_at(mid)) < target_budget:
            lo = mid
        else:
            hi = mid
    scale = 0.5 * (lo + hi)
    q = bulk_at(scale)
    with np.errstate(divide="ignore", invalid="ignore"):
        lfc = np.where(share[None, :] > 0, np.log2(q / share[None, :]), 0.0)
    lfc = np.nan_to_num(lfc, nan=0.0, posinf=0.0, neginf=0.0)
    report = {
        "scale": scale,
        "target_budget": target_budget,
        "actual_budget": budget(q),
        "covered_targets": int((denominator.sum(axis=1) > 0).sum()),
        "weak_source_rows": weak_source_rows,
        "weak_rows": weak_rows,
        "cis_entries": int(cis.sum()),
        "recipe": "S8b config_ABC: lam .5, expr1, se1.5, sens, cpca100/.3/.2, "
                  "GWPS .5, cis8, weak .8/.5/300/1, essentiality2, incumbent spread .31",
    }
    return lfc, report


def program_lfc(targets: np.ndarray, genes: np.ndarray, share: np.ndarray,
                base_lfc: np.ndarray, *, weight: float, center: str,
                model_path: Path = MODEL,
                expected_part: str = "test") -> tuple[np.ndarray, dict]:
    """Transport a frozen Jurkat program onto an arbitrary fixed split.

    The defaults preserve the original held-out-test behavior. Validation
    experiments pass a train-only model and explicitly require the validation
    partition, preventing a refit model from leaking validation responses.
    """
    f, m = np.load(FOUNDATION), np.load(model_path)
    all_targets = f["targets"].astype(str)
    parts = f["parts"].astype(str)
    model_genes = f["genes"].astype(str)
    x = f["x"].astype(np.float64)
    z = ((x - m["source_mean"]) @ m["encoder"]) / m["scale"]
    raw = z @ m["decoder"] + m["destination_mean"]
    row = {t: i for i, t in enumerate(all_targets)}
    rows = np.array([row[t] for t in targets], dtype=np.int64)
    if not np.all(parts[rows] == expected_part):
        raise ValueError(f"Official panel escaped the fixed model {expected_part} partition")
    if center == "panel":
        offset = raw[rows].mean(axis=0)
    elif center == "fit":
        offset = raw[parts != "test"].mean(axis=0)
    elif center == "all":
        offset = raw.mean(axis=0)
    else:
        raise ValueError(f"Unknown center {center}")
    predicted = raw[rows] - offset

    pos = {g: i for i, g in enumerate(genes)}
    fixture_cols = np.array([pos.get(g, -1) for g in model_genes], dtype=np.int64)
    present = fixture_cols >= 0
    program = np.zeros((len(targets), len(genes)), dtype=np.float64)
    program[:, fixture_cols[present]] = predicted[:, present]

    axis = challenge.axis().astype(str)
    axis_pos = {g: i for i, g in enumerate(axis)}
    source_cols = np.array([axis_pos.get(g, -1) for g in genes], dtype=np.int64)
    if np.any(source_cols < 0):
        raise ValueError("Fixture contains genes outside the challenge axis")
    nadig = Screen.load("nadig_jurkat")
    nadig_share = nadig.control_proportions(source_cols)
    transported_lfc = scored_to_lfc(program, nadig_share, floor_cpm=1.0, clip=3.0)
    transported = realize(share, transported_lfc)
    base_effect = realize(share, base_lfc)
    desired = base_effect.copy()
    cols = fixture_cols[present]
    desired[:, cols] = (1.0 - weight) * base_effect[:, cols] + weight * transported[:, cols]
    for i, target in enumerate(targets):
        if target in pos:
            desired[i, pos[target]] = base_effect[i, pos[target]]

    inverse_clip = max(32.0, float(np.max(np.abs(base_lfc))) + 2.0)
    wanted_lfc = scored_to_lfc(desired, share, floor_cpm=0.0, clip=inverse_clip)
    reference_lfc = scored_to_lfc(base_effect, share, floor_cpm=0.0, clip=inverse_clip)
    residual = wanted_lfc[:, cols] - reference_lfc[:, cols]
    result = base_lfc.copy()
    result[:, cols] += np.clip(residual, -2.0, 2.0)
    for i, target in enumerate(targets):
        if target in pos:
            result[i, pos[target]] = base_lfc[i, pos[target]]
    achieved = realize(share, result)
    report = {
        "weight": weight,
        "center": center,
        "model": file_identity(model_path),
        "expected_part": expected_part,
        "model_genes_present": int(present.sum()),
        "residual_clip_fraction": float(np.mean(np.abs(residual) > 2.0)),
        "roundtrip_abs_quantiles": np.quantile(np.abs(achieved - desired), [.5, .9, .99, .999, 1]).tolist(),
        "max_coefficient_change": float(np.max(np.abs(result - base_lfc))),
    }
    return result, report


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path,
                   default=DATA / "campaign/20261008/jurkat_fusion_program/s8b_official_test")
    p.add_argument("--weight", type=float, default=0.65)
    p.add_argument("--centers", default="panel,fit,all")
    p.add_argument("--seeds", default="0")
    a = p.parse_args()
    centers = [v for v in a.centers.split(",") if v]
    seeds = [int(v) for v in a.seeds.split(",")]
    a.out.mkdir(parents=True, exist_ok=True)

    targets, genes, counts, share = load_fixture()
    cell_lfc = incumbent_for(targets, genes)
    bulk_lfc, base_report = s8b_twin(targets, genes, counts, share, cell_lfc)
    effects = a.out / "effects"
    effects.mkdir(exist_ok=True)
    paths = {"s8b": effects / "s8b.npz"}
    np.savez_compressed(paths["s8b"], targets=targets, genes=genes,
                        lfc=cell_lfc, bulk_lfc=bulk_lfc)
    candidate_reports = {}
    for center in centers:
        candidate, report = program_lfc(
            targets, genes, share, bulk_lfc, weight=a.weight, center=center
        )
        tag = f"program_{center}_w{a.weight:.2f}".replace(".", "p")
        paths[tag] = effects / f"{tag}.npz"
        np.savez_compressed(paths[tag], targets=targets, genes=genes,
                            lfc=cell_lfc, bulk_lfc=candidate)
        candidate_reports[tag] = report
    atomic_json(effects / "config.json", {
        "fixture": file_identity(FIXTURE / "complete.json"),
        "incumbent": file_identity(INCUMBENT),
        "foundation": file_identity(FOUNDATION),
        "model": file_identity(MODEL),
        "base": base_report,
        "candidates": candidate_reports,
        "paired_invariant": "lfc/call head identical; only bulk_lfc differs",
    })

    results = []
    for seed in seeds:
        for tag, effect in paths.items():
            spec = (f"{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                    f"pool:visible,seed:{seed},bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
            result = run(parse_arm(spec), FIXTURE, a.out / "runs", effect, SCORER)
            results.append({"variant": tag, "seed": seed, **result})
            atomic_json(a.out / "results.json", results)
    base = {r["seed"]: r for r in results if r["variant"] == "s8b"}
    paired = []
    for r in results:
        if r["variant"] == "s8b":
            continue
        b = base[r["seed"]]
        paired.append({"variant": r["variant"], "seed": r["seed"],
                       **{f"delta_{k}": r[k] - b[k]
                          for k in ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")}})
    atomic_json(a.out / "paired.json", paired)
    print(json.dumps({"base": base_report, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
