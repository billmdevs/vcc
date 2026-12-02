"""Build the final non-overwriting Jurkat program + generic challenge effects.

Context A receives the leakage-safe Jurkat operator in three independently
validated heads plus a disjoint non-panel Jurkat generic in the per-cell head.
Contexts B/C are byte-identical copies of S8c's effects. No cells or submission
archive are generated here.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import hashlib
import json
import shutil
from pathlib import Path

import numpy as np

from apply_jurkat_fusion_program import NAMES, WEIGHTS, control_share
from build_matched_effects import scored_to_lfc
from vcc26 import challenge
from vcc26.atlas import Screen, realize
from vcc26.pooled_fusion import TS, fuse, load_source, reexpress, se_shrink
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
FOUNDATION = DATA / "campaign/20261008/jurkat_fusion_program/foundation.npz"
MODEL = DATA / "campaign/20261008/jurkat_fusion_program/model_run/model.npz"
GENERIC = DATA / "campaign/20261008/nadig_generic_holdout/generic.npz"
GENERIC_REPORT = DATA / "campaign/20261008/nadig_generic_holdout/report.json"
BASE_CELL = DATA / "campaign/20261008/cell/mu050_se2_expr1_cpca_l1opt"
BASE_BULK = DATA / "campaign/20261008/blend/s8b_expr1_gwps05"
DEFAULT_OUT = DATA / "campaign/20261008/codex_s10_effects/jurkat_m080_c065_b065_generic075"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def challenge_program() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, dict]:
    genes = challenge.axis().astype(str)
    targets = np.asarray(challenge.panel(), dtype=str)
    gene_pos = {gene: index for index, gene in enumerate(genes)}
    with np.load(FOUNDATION) as foundation, np.load(MODEL) as model:
        model_genes = foundation["genes"].astype(str)
        cols = np.array([gene_pos[gene] for gene in model_genes], dtype=np.int64)
        all_x = foundation["x"].astype(np.float64)
        all_z = ((all_x - model["source_mean"]) @ model["encoder"]) / model["scale"]
        all_raw = all_z @ model["decoder"] + model["destination_mean"]
        frozen_center = all_raw.mean(axis=0)

        nadig = Screen.load("nadig_jurkat")
        nadig_share = nadig.control_proportions(np.arange(len(genes)))
        sources = []
        for name in NAMES:
            print(f"SOURCE {name}", flush=True)
            source = load_source(name, targets, genes, center=True)
            sources.append(reexpress(se_shrink(source, 1.5), nadig_share, "sens"))
        fused, denominator = fuse(sources, WEIGHTS, len(targets), len(genes), expr_gamma=1.0)
        base = np.log1p(TS * nadig_share)
        x = (np.maximum(base[None, :] + fused, 0.0) - base[None, :])[:, cols]
        z = ((x - model["source_mean"]) @ model["encoder"]) / model["scale"]
        raw = z @ model["decoder"] + model["destination_mean"]
        program = raw - frozen_center[None, :]

    full = np.zeros((len(targets), len(genes)), dtype=np.float64)
    full[:, cols] = program
    nadig_lfc = scored_to_lfc(full, nadig_share, floor_cpm=1.0, clip=3.0)
    latent_norm = np.linalg.norm(z, axis=1)
    report = {
        "center": "frozen mean prediction over all 1,608 foundation targets",
        "sources": list(NAMES),
        "weights": WEIGHTS,
        "covered_targets": int(np.any(denominator[:, cols] > 0, axis=1).sum()),
        "model_genes": int(len(model_genes)),
        "latent_norm_quantiles": np.quantile(latent_norm, [0, 0.1, 0.5, 0.9, 0.99, 1]).tolist(),
        "program_norm_quantiles": np.quantile(
            np.linalg.norm(program, axis=1), [0, 0.1, 0.5, 0.9, 0.99, 1]).tolist(),
    }
    return targets, genes, cols, nadig_lfc, report


def transport(base_lfc: np.ndarray, targets: np.ndarray, genes: np.ndarray,
              cols: np.ndarray, nadig_lfc: np.ndarray, destination_share: np.ndarray,
              weight: float, delta_clip: float = 2.0) -> tuple[np.ndarray, dict]:
    base_effect = realize(destination_share, base_lfc)
    transported = realize(destination_share, nadig_lfc)
    desired = base_effect.copy()
    desired[:, cols] = ((1.0 - weight) * base_effect[:, cols]
                        + weight * transported[:, cols])
    gene_pos = {gene: index for index, gene in enumerate(genes)}
    for row, target in enumerate(targets):
        desired[row, gene_pos[target]] = base_effect[row, gene_pos[target]]

    inverse_clip = max(32.0, float(np.max(np.abs(base_lfc))) + delta_clip)
    wanted_lfc = scored_to_lfc(desired, destination_share, floor_cpm=0.0, clip=inverse_clip)
    reference_lfc = scored_to_lfc(base_effect, destination_share, floor_cpm=0.0, clip=inverse_clip)
    residual = wanted_lfc[:, cols] - reference_lfc[:, cols]
    result = base_lfc.copy()
    result[:, cols] += np.clip(residual, -delta_clip, delta_clip)
    for row, target in enumerate(targets):
        result[row, gene_pos[target]] = base_lfc[row, gene_pos[target]]
    achieved = realize(destination_share, result)
    return result, {
        "weight": weight,
        "delta_clip": delta_clip,
        "residual_clip_fraction": float(np.mean(np.abs(residual) > delta_clip)),
        "max_abs_coefficient_change": float(np.max(np.abs(result - base_lfc))),
        "roundtrip_abs_quantiles": np.quantile(
            np.abs(achieved - desired), [0.5, 0.9, 0.99, 0.999, 1]).tolist(),
        "max_abs_change_outside_model": float(np.max(np.abs(
            result[:, np.setdiff1d(np.arange(len(genes)), cols)]
            - base_lfc[:, np.setdiff1d(np.arange(len(genes)), cols)]))),
        "max_abs_own_target_change": float(max(
            [abs(result[row, gene_pos[target]] - base_lfc[row, gene_pos[target]])
             for row, target in enumerate(targets)] or [0.0])),
    }


def load_npz(path: Path) -> dict[str, np.ndarray]:
    with np.load(path) as source:
        return {key: source[key].copy() for key in source.files}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--cell-weight", type=float, default=0.80)
    parser.add_argument("--call-weight", type=float, default=0.65)
    parser.add_argument("--bulk-weight", type=float, default=0.65)
    parser.add_argument("--generic-strength", type=float, default=0.75)
    args = parser.parse_args()
    cell_out, bulk_out = args.out / "cell", args.out / "bulk"
    cell_out.mkdir(parents=True, exist_ok=True)
    bulk_out.mkdir(parents=True, exist_ok=True)

    holdout = json.loads(GENERIC_REPORT.read_text())
    selected_generic = max(holdout["arms"].items(),
                           key=lambda item: item[1]["de_macro_sign"])[0]
    if selected_generic != f"soft_l{args.generic_strength:g}":
        raise ValueError("Generic strength differs from the disjoint Nadig holdout winner")

    targets, genes, cols, nadig_lfc, program_report = challenge_program()
    destination_share = control_share("A")
    base_cell = load_npz(BASE_CELL / "A.npz")
    base_bulk = load_npz(BASE_BULK / "A.npz")
    for label, arrays in (("cell", base_cell), ("bulk", base_bulk)):
        if not (np.array_equal(arrays["targets"].astype(str), targets)
                and np.array_equal(arrays["genes"].astype(str), genes)):
            raise ValueError(f"{label} A metadata differs from active challenge")

    program_cell, cell_report = transport(
        base_cell["lfc"].astype(np.float64), targets, genes, cols, nadig_lfc,
        destination_share, args.cell_weight
    )
    original_call = base_cell.get("call_lfc", base_cell["lfc"]).astype(np.float64)
    program_call, call_report = transport(
        original_call, targets, genes, cols, nadig_lfc,
        destination_share, args.call_weight
    )
    program_bulk, bulk_report = transport(
        base_bulk["lfc"].astype(np.float64), targets, genes, cols, nadig_lfc,
        destination_share, args.bulk_weight
    )

    with np.load(GENERIC) as source:
        if not np.array_equal(source["genes"].astype(str), genes):
            raise ValueError("Nadig generic gene axis differs from active challenge")
        direction = source["generic"].astype(np.float64)
    direction /= max(float(np.linalg.norm(direction)), 1e-12)
    row_norm = np.linalg.norm(program_call, axis=1, keepdims=True)
    final_call = program_call + args.generic_strength * row_norm * direction[None, :]
    final_cell = np.sign(final_call) * np.abs(program_cell)
    gene_pos = {gene: index for index, gene in enumerate(genes)}
    for row, target in enumerate(targets):
        col = gene_pos[target]
        final_cell[row, col] = program_cell[row, col]
        final_call[row, col] = program_call[row, col]

    cell_dtype = base_cell["lfc"].dtype
    bulk_dtype = base_bulk["lfc"].dtype
    np.savez_compressed(cell_out / "A.npz", **{
        **base_cell,
        "lfc": final_cell.astype(cell_dtype),
        "call_lfc": final_call.astype(base_cell.get("call_lfc", base_cell["lfc"]).dtype),
    })
    np.savez_compressed(bulk_out / "A.npz", **{
        **base_bulk,
        "lfc": program_bulk.astype(bulk_dtype),
    })
    for context in ("B", "C"):
        shutil.copyfile(BASE_CELL / f"{context}.npz", cell_out / f"{context}.npz")
        shutil.copyfile(BASE_BULK / f"{context}.npz", bulk_out / f"{context}.npz")

    live = program_cell != 0
    report = {
        "design": {
            "context_A": "Jurkat operator plus disjoint non-panel Jurkat generic",
            "contexts_BC": "byte-identical S8c effects",
            "cell_weight": args.cell_weight,
            "call_weight": args.call_weight,
            "bulk_weight": args.bulk_weight,
            "generic_strength": args.generic_strength,
        },
        "inputs": {
            "foundation": file_identity(FOUNDATION),
            "model": file_identity(MODEL),
            "generic": file_identity(GENERIC),
            "generic_report": file_identity(GENERIC_REPORT),
            "base_cell_A": file_identity(BASE_CELL / "A.npz"),
            "base_bulk_A": file_identity(BASE_BULK / "A.npz"),
        },
        "program": program_report,
        "transport": {"cell": cell_report, "call": call_report, "bulk": bulk_report},
        "generic": {
            "selection": "maximum DE macro sign on disjoint non-challenge Nadig hash-test targets",
            "sign_flip_fraction_live": float(np.mean(
                np.sign(final_cell[live]) != np.sign(program_cell[live]))),
            "magnitude_max_abs_change": float(np.max(
                np.abs(np.abs(final_cell) - np.abs(program_cell)))),
            "max_abs_own_target_change": float(max(
                [abs(final_cell[row, gene_pos[target]] - program_cell[row, gene_pos[target]])
                 for row, target in enumerate(targets)] or [0.0])),
        },
        "byte_identity": {
            f"{head}_{context}": {
                "base": sha256(base / f"{context}.npz"),
                "candidate": sha256(out / f"{context}.npz"),
                "equal": sha256(base / f"{context}.npz") == sha256(out / f"{context}.npz"),
            }
            for head, base, out in (("cell", BASE_CELL, cell_out), ("bulk", BASE_BULK, bulk_out))
            for context in ("B", "C")
        },
        "outputs": {
            "cell_A": file_identity(cell_out / "A.npz"),
            "bulk_A": file_identity(bulk_out / "A.npz"),
        },
    }
    if not all(item["equal"] for item in report["byte_identity"].values()):
        raise AssertionError("A B/C copy differs from S8c")
    atomic_json(args.out / "config.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
