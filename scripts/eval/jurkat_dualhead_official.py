"""Official paired test of the Jurkat program in both S8c prediction heads."""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

from blend_bulk_abc import control_pca_smooth
from cell_blend_effects import blend
from emission_probe import parse_arm, run
from jurkat_s8b_fusion_official import (DATA, FIXTURE, SCORER, WEIGHTS,
                                        incumbent_for, load_fixture, mapped_source,
                                        program_lfc)
from percell_finish import h1_calibration, l1opt
from vcc26.pooled_fusion import SPACE, fuse, se_shrink
from vcc26.provenance import atomic_json, file_identity


S8B_EFFECTS = DATA / "campaign/20261008/jurkat_fusion_program/s8b_official_test/effects"


def s8c_cell_twin(targets: np.ndarray, genes: np.ndarray, counts: sp.csr_matrix,
                  incumbent: np.ndarray) -> tuple[np.ndarray, np.ndarray, dict]:
    """Reproduce S8c's cell blend, control-PCA and L1-optimal sizes."""
    previous = dict(SPACE)
    SPACE.update(kind="ratio", eps_cpm=5.0)
    try:
        raw = [mapped_source(name, targets, genes) for name in WEIGHTS]
    finally:
        SPACE.clear()
        SPACE.update(previous)
    sources = [se_shrink(source, 2.0) for source in raw]
    fused, denominator = fuse(sources, WEIGHTS, len(targets), len(genes), expr_gamma=1.0)
    smoothed = blend(incumbent, fused, 0.5)
    smoothed = control_pca_smooth(smoothed, counts, targets, genes, 100, 0.5, 0.2)

    depth = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1.0)
    cpm = np.asarray((sp.diags(1e6 / depth) @ counts).mean(axis=0)).ravel()
    tested = cpm > 5.0
    means, sign = l1opt(smoothed, np.log10(cpm + 1e-9), h1_calibration(),
                        kappa=1.0, eps=0.01, tested=tested)
    calls = sign * np.abs(smoothed)
    return means, calls, {
        "covered_targets": int((denominator.sum(axis=1) > 0).sum()),
        "tested_genes": int(tested.sum()),
        "median_abs_lfc_tested": float(np.median(np.abs(means[:, tested][means[:, tested] != 0]))),
        "recipe": "S8c cell: ratio eps5, mu .5, se2, expr1, cpca100/.5/.2, H1 l1opt",
    }


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path,
                   default=DATA / "campaign/20261008/jurkat_fusion_program/dualhead_official_test")
    p.add_argument("--weight", type=float, default=0.65)
    p.add_argument("--cell-weight", type=float)
    p.add_argument("--call-weight", type=float)
    p.add_argument("--centers", default="panel,fit,all")
    p.add_argument("--seeds", default="0")
    a = p.parse_args()
    centers = [v for v in a.centers.split(",") if v]
    seeds = [int(v) for v in a.seeds.split(",")]
    cell_weight = a.weight if a.cell_weight is None else a.cell_weight
    call_weight = a.weight if a.call_weight is None else a.call_weight
    a.out.mkdir(parents=True, exist_ok=True)

    targets, genes, counts, share = load_fixture()
    incumbent = incumbent_for(targets, genes)
    cell_lfc, call_lfc, cell_report = s8c_cell_twin(targets, genes, counts, incumbent)
    with np.load(S8B_EFFECTS / "s8b.npz") as z:
        if not (np.array_equal(z["targets"].astype(str), targets)
                and np.array_equal(z["genes"].astype(str), genes)):
            raise ValueError("S8b twin metadata differs")
        base_bulk = z["bulk_lfc"].astype(np.float64)

    effects = a.out / "effects"
    effects.mkdir(exist_ok=True)
    paths = {"s8c_twin": effects / "s8c_twin.npz"}
    np.savez_compressed(paths["s8c_twin"], targets=targets, genes=genes,
                        lfc=cell_lfc, call_lfc=call_lfc, bulk_lfc=base_bulk)
    reports = {}
    for center in centers:
        bulk_name = f"program_{center}_w{a.weight:.2f}".replace(".", "p") + ".npz"
        with np.load(S8B_EFFECTS / bulk_name) as z:
            candidate_bulk = z["bulk_lfc"].astype(np.float64)
        candidate_cell, cell_transport = program_lfc(
            targets, genes, share, cell_lfc, weight=cell_weight, center=center
        )
        candidate_calls, call_transport = program_lfc(
            targets, genes, share, call_lfc, weight=call_weight, center=center
        )
        pooled_tag = f"pooled_{center}_w{a.weight:.2f}".replace(".", "p")
        dual_tag = (f"dual_{center}_m{cell_weight:.2f}_c{call_weight:.2f}_b{a.weight:.2f}"
                    .replace(".", "p"))
        paths[pooled_tag] = effects / f"{pooled_tag}.npz"
        paths[dual_tag] = effects / f"{dual_tag}.npz"
        np.savez_compressed(paths[pooled_tag], targets=targets, genes=genes,
                            lfc=cell_lfc, call_lfc=call_lfc, bulk_lfc=candidate_bulk)
        np.savez_compressed(paths[dual_tag], targets=targets, genes=genes,
                            lfc=candidate_cell, call_lfc=candidate_calls, bulk_lfc=candidate_bulk)
        reports[dual_tag] = {"cell": cell_transport, "call": call_transport}
    atomic_json(effects / "config.json", {
        "fixture": file_identity(FIXTURE / "complete.json"),
        "s8b_effects": file_identity(S8B_EFFECTS / "config.json"),
        "cell_twin": cell_report,
        "program_transports": reports,
    })

    results = []
    for seed in seeds:
        for tag, effect in paths.items():
            spec = (f"{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                    f"pool:visible,seed:{seed},bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
            result = run(parse_arm(spec), FIXTURE, a.out / "runs", effect, SCORER)
            results.append({"variant": tag, "seed": seed, **result})
            atomic_json(a.out / "results.json", results)
    base = {r["seed"]: r for r in results if r["variant"] == "s8c_twin"}
    paired = []
    for r in results:
        if r["variant"] == "s8c_twin":
            continue
        b = base[r["seed"]]
        paired.append({"variant": r["variant"], "seed": r["seed"],
                       **{f"delta_{k}": r[k] - b[k]
                          for k in ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")}})
    atomic_json(a.out / "paired.json", paired)
    print(json.dumps({"cell_twin": cell_report, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
