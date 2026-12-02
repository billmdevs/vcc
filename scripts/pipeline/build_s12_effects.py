"""Build S12: selected Jurkat generic for A, replicated epithelial generic for B/C."""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
import shutil
from pathlib import Path

import numpy as np

from build_jurkat_s10_effects import (
    BASE_BULK, BASE_CELL, DEFAULT_OUT as S10_OUT, GENERIC, GENERIC_REPORT,
    challenge_program, load_npz, sha256, transport,
)
from crossfamily_generic_official import BENCH, family_means
from apply_jurkat_fusion_program import control_share
from vcc26 import challenge
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
JURKAT_SELECTION = (DATA / "campaign/20261008/jurkat_fusion_program"
                     / "jurkat_generic_validation/selection.json")
EPITHELIAL_SEED0 = DATA / "campaign/20261008/epithelial_generic_hepg2/report.json"
EPITHELIAL_SEED1 = DATA / "campaign/20261008/epithelial_generic_hepg2_seed1/paired.json"
DEFAULT_OUT = DATA / "campaign/20261008/codex_s12_effects/jurkat050_epithelial010"
EPITHELIAL_FAMILIES = ("HCT116", "HEK293T", "HEPG2", "RPE1", "TELOHAEC")


def add_generic(cell: np.ndarray, calls: np.ndarray, direction: np.ndarray,
                strength: float, targets: np.ndarray, genes: np.ndarray) -> tuple[np.ndarray, np.ndarray, dict]:
    vector = direction.astype(np.float64, copy=True)
    vector /= max(float(np.linalg.norm(vector)), 1e-12)
    blended = calls + strength * np.linalg.norm(calls, axis=1, keepdims=True) * vector[None, :]
    signed = np.sign(blended) * np.abs(cell)
    positions = {gene: index for index, gene in enumerate(genes)}
    own_change = 0.0
    for row, target in enumerate(targets):
        if target in positions:
            col = positions[target]
            signed[row, col] = cell[row, col]
            blended[row, col] = calls[row, col]
            own_change = max(own_change, abs(signed[row, col] - cell[row, col]))
    live = cell != 0
    return signed, blended, {
        "strength": strength,
        "sign_flip_fraction_live": float(np.mean(np.sign(signed[live]) != np.sign(cell[live]))),
        "magnitude_max_abs_change": float(np.max(np.abs(np.abs(signed) - np.abs(cell)))),
        "own_gene_max_abs_change": float(own_change),
        "direction_nonzero": int(np.count_nonzero(vector)),
    }


def epithelial_direction(genes: np.ndarray) -> np.ndarray:
    common_genes, means = family_means()
    common = np.mean([means[family] for family in EPITHELIAL_FAMILIES], axis=0)
    positions = {gene: index for index, gene in enumerate(genes)}
    result = np.zeros(len(genes), dtype=np.float64)
    for gene, value in zip(common_genes, common):
        if gene in positions:
            result[positions[gene]] = value
    return result


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args()
    cell_out, bulk_out = args.out / "cell", args.out / "bulk"
    cell_out.mkdir(parents=True, exist_ok=True)
    bulk_out.mkdir(parents=True, exist_ok=True)

    jurkat_selection = json.loads(JURKAT_SELECTION.read_text())
    if (float(jurkat_selection["selected_strength"]) != 0.5
            or not jurkat_selection["fixed_20_target_test_opened"]):
        raise ValueError("Jurkat strength 0.50 is not frozen and fixed-test confirmed")
    epithelial_seed0 = json.loads(EPITHELIAL_SEED0.read_text())
    epithelial_seed1 = json.loads(EPITHELIAL_SEED1.read_text())
    seed0_l01 = next(row for row in epithelial_seed0["paired"] if row["strength"] == 0.1)
    if seed0_l01["delta_overall"] <= 0 or epithelial_seed1["delta"]["overall"] <= 0:
        raise ValueError("Epithelial strength 0.10 did not replicate")

    targets, genes, cols, nadig_lfc, program_report = challenge_program()
    destination_share = control_share("A")
    base_a = load_npz(BASE_CELL / "A.npz")
    bulk_a = load_npz(BASE_BULK / "A.npz")
    program_cell, cell_transport = transport(
        base_a["lfc"].astype(np.float64), targets, genes, cols, nadig_lfc,
        destination_share, 0.80
    )
    base_calls = base_a.get("call_lfc", base_a["lfc"]).astype(np.float64)
    program_calls, call_transport = transport(
        base_calls, targets, genes, cols, nadig_lfc,
        destination_share, 0.65
    )
    program_bulk, bulk_transport = transport(
        bulk_a["lfc"].astype(np.float64), targets, genes, cols, nadig_lfc,
        destination_share, 0.65
    )
    with np.load(GENERIC) as source:
        if not np.array_equal(source["genes"].astype(str), genes):
            raise ValueError("Nadig generic axis differs")
        jurkat_direction = source["generic"].astype(np.float64)
    a_cell, a_calls, a_generic = add_generic(
        program_cell, program_calls, jurkat_direction, 0.50, targets, genes
    )
    np.savez_compressed(cell_out / "A.npz", **{
        **base_a, "lfc": a_cell.astype(base_a["lfc"].dtype),
        "call_lfc": a_calls.astype(base_a.get("call_lfc", base_a["lfc"]).dtype),
    })
    np.savez_compressed(bulk_out / "A.npz", **{
        **bulk_a, "lfc": program_bulk.astype(bulk_a["lfc"].dtype),
    })

    epi = epithelial_direction(genes)
    context_reports = {"A": a_generic}
    for context in ("B", "C"):
        base = load_npz(BASE_CELL / f"{context}.npz")
        if not (np.array_equal(base["targets"].astype(str), targets)
                and np.array_equal(base["genes"].astype(str), genes)):
            raise ValueError(f"{context} S8c metadata differs from active challenge")
        calls = base.get("call_lfc", base["lfc"]).astype(np.float64)
        cell, call, report = add_generic(
            base["lfc"].astype(np.float64), calls, epi, 0.10, targets, genes
        )
        np.savez_compressed(cell_out / f"{context}.npz", **{
            **base, "lfc": cell.astype(base["lfc"].dtype),
            "call_lfc": call.astype(base.get("call_lfc", base["lfc"]).dtype),
        })
        shutil.copyfile(BASE_BULK / f"{context}.npz", bulk_out / f"{context}.npz")
        context_reports[context] = report

    report = {
        "design": {
            "A": "Jurkat program m0.80/c0.65/b0.65 plus selected Nadig generic 0.50",
            "B_C": "S8c magnitudes plus replicated epithelial generic 0.10; pooled heads unchanged",
            "epithelial_families": EPITHELIAL_FAMILIES,
        },
        "selection": {
            "jurkat": file_identity(JURKAT_SELECTION),
            "epithelial_seed0": file_identity(EPITHELIAL_SEED0),
            "epithelial_seed1": file_identity(EPITHELIAL_SEED1),
            "epithelial_seed0_delta": seed0_l01,
            "epithelial_seed1_delta": epithelial_seed1["delta"],
        },
        "program": program_report,
        "transport": {"cell": cell_transport, "call": call_transport, "bulk": bulk_transport},
        "generic": context_reports,
        "bulk_identity": {
            context: {
                "base": sha256(BASE_BULK / f"{context}.npz"),
                "candidate": sha256(bulk_out / f"{context}.npz"),
                "equal": sha256(BASE_BULK / f"{context}.npz") == sha256(bulk_out / f"{context}.npz"),
            }
            for context in ("B", "C")
        },
        "inputs": {
            "nadig_generic": file_identity(GENERIC),
            "nadig_report": file_identity(GENERIC_REPORT),
            "generic_bench": file_identity(BENCH / "report.json"),
        },
        "outputs": {
            head + "_" + context: file_identity(args.out / head / f"{context}.npz")
            for head in ("cell", "bulk") for context in "ABC"
        },
    }
    if not all(value["equal"] for value in report["bulk_identity"].values()):
        raise AssertionError("B/C pooled head changed")
    atomic_json(args.out / "config.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
