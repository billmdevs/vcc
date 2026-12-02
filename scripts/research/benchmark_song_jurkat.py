"""Cross-fit diagnostics for the condition-specific GSE249595 atlas.

Every activated hash is converted to a target-vs-its-own-NTC log-ratio before
activated effects are averaged.  This avoids treating hash/batch differences as
perturbation response.  Outputs are diagnostics/effect assets only; this script
does not build or deliver submissions.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from vcc26.atlas import Screen
from vcc26.bench import pds
from vcc26.challenge import axis, panel
from vcc26.provenance import atomic_json, file_identity


LABELS = tuple([f"activated{i}" for i in range(1, 7)] + ["untreated"])


def corr_rows(a, b):
    a = a - a.mean(axis=1, keepdims=True)
    b = b - b.mean(axis=1, keepdims=True)
    den = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    return np.divide((a * b).sum(axis=1), den, out=np.full(len(a), np.nan), where=den > 0)


def corr_columns(a, b):
    a = a - a.mean(axis=0, keepdims=True)
    b = b - b.mean(axis=0, keepdims=True)
    den = np.linalg.norm(a, axis=0) * np.linalg.norm(b, axis=0)
    return np.divide((a * b).sum(axis=0), den,
                     out=np.full(a.shape[1], np.nan), where=den > 0)


def cosine_rows(a, b):
    den = np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)
    return np.divide((a * b).sum(axis=1), den, out=np.full(len(a), np.nan), where=den > 0)


def core_mask(umi, fraction):
    order = np.argsort(umi)[::-1]
    total = float(np.sum(umi))
    keep = np.zeros(len(umi), dtype=bool)
    if total <= 0:
        return keep
    n = int(np.searchsorted(np.cumsum(umi[order]), fraction * total) + 1)
    keep[order[:n]] = True
    return keep


def load_one(root, label, targets, genes, prior_cells):
    screen = Screen.load(label, root=root)
    if screen.targets.target.astype(str).tolist() != targets + ["non-targeting"]:
        raise ValueError(f"{label}: target order differs from challenge panel")
    full, a, b = screen.log_ratio_halves(targets, np.arange(len(genes)), prior_cells)
    table = screen.targets.set_index("target")
    ca = table.loc[targets, "cells_a"].to_numpy(dtype=float)
    cb = table.loc[targets, "cells_b"].to_numpy(dtype=float)
    ntc = screen.row["non-targeting"]
    sums = np.asarray(screen.sums)
    ntc_a = sums[0, ntc].astype(float)
    ntc_b = sums[1, ntc].astype(float)
    readout = np.load(Path(root) / label / "readout_umi.npy").astype(float)
    return dict(full=full, a=a, b=b, cells_a=ca, cells_b=cb,
                ntc_a=ntc_a, ntc_b=ntc_b, readout=readout)


def combine(parts, keys, half):
    stack = np.stack([parts[key][half] for key in keys])
    cells = np.stack([parts[key][f"cells_{half}"] for key in keys])
    # Weight labels after their individual NTC subtraction.  Cell weighting is
    # fixed a priori; it is not tuned against any challenge truth.
    weights = np.maximum(cells, 0.0)
    total = weights.sum(axis=0)
    return np.divide((stack * weights[:, :, None]).sum(axis=0), total[:, None],
                     out=np.zeros_like(stack[0]), where=total[:, None] > 0), total


def summarize(name, full, a, b, cells_a, cells_b, readout, ntc_a, ntc_b,
              genes, panel_mask, min_cells):
    usable = (cells_a >= min_cells) & (cells_b >= min_cells)
    abundance = (ntc_a >= 10) & (ntc_b >= 10)
    measured = readout > 0
    core90 = core_mask(readout, .90)
    core99 = core_mask(readout, .99)
    gene_corr = corr_columns(a[usable], b[usable]) if usable.any() else np.full(len(genes), np.nan)
    reliable = abundance & measured & np.isfinite(gene_corr) & (gene_corr > 0)
    strict = abundance & core99 & np.isfinite(gene_corr) & (gene_corr >= .1)
    masks = dict(measured=measured, ntc10=abundance, core90=core90,
                 core99=core99, reliable=reliable, strict=strict)
    report = dict(name=name, usable_targets=int(usable.sum()),
                  cells_a_q10_median_q90=np.quantile(cells_a, [.1, .5, .9]).tolist(),
                  cells_b_q10_median_q90=np.quantile(cells_b, [.1, .5, .9]).tolist(),
                  masks={key: int(value.sum()) for key, value in masks.items()},
                  gene_corr_median_reliable=float(np.nanmedian(gene_corr[reliable])) if reliable.any() else None)
    if usable.sum() >= 2:
        keep = ~panel_mask
        aa, bb = a[usable][:, keep], b[usable][:, keep]
        den = np.linalg.norm(aa) * np.linalg.norm(bb)
        report["guide_half_C_nonpanel"] = float(np.sum(aa * bb) / den) if den > 0 else None
        report["guide_half_pds_nonpanel"] = pds(aa, bb, np.zeros(aa.shape[1], dtype=bool))
        ac = aa - aa.mean(axis=0, keepdims=True)
        bc = bb - bb.mean(axis=0, keepdims=True)
        den = np.linalg.norm(ac) * np.linalg.norm(bc)
        report["guide_half_C_target_centered_nonpanel"] = float(np.sum(ac * bc) / den) if den > 0 else None
        report["guide_half_pds_target_centered_nonpanel"] = pds(ac, bc, np.zeros(ac.shape[1], dtype=bool))
    for key, mask in masks.items():
        cols = mask & ~panel_mask
        if cols.sum() < 2 or not usable.any():
            continue
        c = cosine_rows(a[usable][:, cols], b[usable][:, cols])
        report[f"target_cosine_{key}"] = dict(
            median=float(np.nanmedian(c)), mean=float(np.nanmean(c)), genes=int(cols.sum()))
        aa = a[usable][:, cols]
        bb = b[usable][:, cols]
        na = np.linalg.norm(aa, axis=1)
        nb = np.linalg.norm(bb, axis=1)
        valid = (na > 0) & (nb > 0)
        sim = (aa[valid] / na[valid, None]) @ (bb[valid] / nb[valid, None]).T
        report[f"retrieval_{key}"] = (float(np.mean(np.argmax(sim, axis=1) == np.arange(len(sim))))
                                       if len(sim) else None)
    return report, masks, gene_corr, usable


def compare_incumbent(effect, usable, masks, target_names, genes, path):
    z = np.load(path)
    if z["targets"].astype(str).tolist() != target_names or z["genes"].astype(str).tolist() != genes.tolist():
        raise ValueError(f"Incumbent axis mismatch: {path}")
    incumbent = z["lfc"].astype(float)
    out = {"path": str(Path(path).resolve()), "identity": file_identity(path)}
    for key in ("measured", "core90", "core99", "reliable", "strict"):
        cols = masks[key]
        if cols.sum() < 2 or not usable.any():
            continue
        cos = cosine_rows(effect[usable][:, cols], incumbent[usable][:, cols])
        x = effect[usable][:, cols].ravel()
        y = incumbent[usable][:, cols].ravel()
        flat = float(np.corrcoef(x, y)[0, 1]) if np.std(x) > 0 and np.std(y) > 0 else None
        out[key] = dict(genes=int(cols.sum()), median_target_cosine=float(np.nanmedian(cos)),
                        mean_target_cosine=float(np.nanmean(cos)), flattened_pearson=flat)
    return out


def main(args):
    genes = axis()
    targets = list(panel())
    panel_mask = np.isin(genes, targets)
    parts = {label: load_one(args.atlas, label, targets, genes, args.prior_cells)
             for label in LABELS}
    effects = {}
    diagnostics = {}
    saved = {"genes": genes, "targets": np.asarray(targets)}
    for label in LABELS:
        part = parts[label]
        report, masks, gene_corr, usable = summarize(
            label, part["full"], part["a"], part["b"], part["cells_a"], part["cells_b"],
            part["readout"], part["ntc_a"], part["ntc_b"], genes, panel_mask, args.min_cells)
        diagnostics[label] = report
        effects[label] = (part["full"], part["a"], part["b"], usable, masks)
        saved[f"gene_corr_{label}"] = gene_corr
        for key, value in masks.items():
            saved[f"mask_{label}_{key}"] = value

    activated = LABELS[:-1]
    act_a, act_ca = combine(parts, activated, "a")
    act_b, act_cb = combine(parts, activated, "b")
    act_full = (act_a + act_b) / 2.0
    act_readout = sum(parts[k]["readout"] for k in activated)
    act_ntc_a = sum(parts[k]["ntc_a"] for k in activated)
    act_ntc_b = sum(parts[k]["ntc_b"] for k in activated)
    report, masks, gene_corr, usable = summarize(
        "activated_combined_after_label_baseline", act_full, act_a, act_b, act_ca, act_cb,
        act_readout, act_ntc_a, act_ntc_b, genes, panel_mask, args.min_cells)
    diagnostics["activated_combined"] = report
    effects["activated_combined"] = (act_full, act_a, act_b, usable, masks)
    saved["gene_corr_activated_combined"] = gene_corr
    for key, value in masks.items():
        saved[f"mask_activated_combined_{key}"] = value

    comparisons = {}
    for condition in ("untreated", "activated_combined"):
        full, _, _, usable, masks = effects[condition]
        comparisons[condition] = {
            "incumbent_pooled": compare_incumbent(full, usable, masks, targets, genes, args.pooled),
            "incumbent_cell": compare_incumbent(full, usable, masks, targets, genes, args.cell),
        }
    saved.update(untreated=effects["untreated"][0], untreated_a=effects["untreated"][1],
                 untreated_b=effects["untreated"][2], activated=act_full,
                 activated_a=act_a, activated_b=act_b)
    args.out.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out / "crossfit_effects_masks.npz", **saved)
    result = dict(atlas=file_identity(Path(args.atlas) / "benchmark.json"),
                  prior_cells=args.prior_cells, min_cells_per_half=args.min_cells,
                  estimator="log2 pooled-proportion ratio per hash vs that hash's NTC carriers; activated cell-weighted only after subtraction",
                  diagnostics=diagnostics, incumbent_comparisons=comparisons,
                  state_use=dict(primary_for_context_A="untreated",
                                 activated="auxiliary; anti-TCR/CD28 for 24h and not state-matched unless challenge metadata says activated"),
                  outputs={"effects_masks": str((args.out / "crossfit_effects_masks.npz").resolve())})
    atomic_json(args.out / "crossfit_benchmark.json", result)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    data = DATA_ROOT
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas", type=Path, default=data / "atlas/song_jurkat_v1")
    p.add_argument("--out", type=Path, default=data / "campaign/20261004/song_jurkat_crossfit")
    p.add_argument("--pooled", type=Path, default=data / "campaign/20261002/claude_blend_abc/lam035_cis4_alloc_ess2_matchinc031/A.npz")
    p.add_argument("--cell", type=Path, default=data / "campaign/20261002/claude_cellblend_abc/mu050/A.npz")
    p.add_argument("--prior-cells", type=float, default=5.0)
    p.add_argument("--min-cells", type=int, default=5)
    main(p.parse_args())
