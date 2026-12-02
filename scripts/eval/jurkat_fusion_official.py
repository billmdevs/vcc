"""Official cell-level confirmation of the frozen Jurkat fusion program.

Only targets assigned to the fusion model's predeclared test partition are
used.  The original Jurkat fixture is never modified: this script creates a
derived fixture containing its scoring controls and those test perturbations,
then compares the source-fusion foundation with frozen program blends using
the same emitter and six-metric scorer used elsewhere in the campaign.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

from build_matched_effects import scored_to_lfc
from emission_probe import parse_arm, run
from vcc26.provenance import atomic_json, cache_valid, complete, file_identity


DATA = DATA_ROOT
SOURCE_FIXTURE = DATA / "campaign/20260911/fixtures/jurkat_100"
FOUNDATION = DATA / "campaign/20261008/jurkat_fusion_program/foundation.npz"
MODEL = DATA / "campaign/20261008/jurkat_fusion_program/model_run/model.npz"
TS = 5e4


def derived_fixture(out: Path, test_targets: list[str]) -> Path:
    """Make an immutable test-target view of the existing Jurkat fixture."""
    identity = {
        "kind": "predeclared-fusion-test-target view",
        "source": file_identity(SOURCE_FIXTURE / "complete.json"),
        "targets": test_targets,
        "implementation": file_identity(__file__)["sha256"],
    }
    marker = out / "complete.json"
    if cache_valid(marker, identity):
        return out
    if marker.exists():
        raise RuntimeError(f"Refusing to replace nonmatching derived fixture: {out}")
    out.mkdir(parents=True, exist_ok=True)

    source_visible = SOURCE_FIXTURE / "visible.h5ad"
    visible = out / "visible.h5ad"
    if not visible.exists():
        os.link(source_visible, visible)
    elif not os.path.samefile(source_visible, visible):
        raise RuntimeError(f"Unexpected pre-existing visible controls: {visible}")

    real = ad.read_h5ad(SOURCE_FIXTURE / "evaluation.h5ad", backed="r")
    try:
        labels = real.obs["target_gene"].astype(str).to_numpy()
        keep = (labels == "non-targeting") | np.isin(labels, test_targets)
        sliced = real[keep].to_memory()
    finally:
        real.file.close()
    observed = set(sliced.obs["target_gene"].astype(str)) - {"non-targeting"}
    if observed != set(test_targets):
        raise ValueError(f"Derived fixture target mismatch: {sorted(observed ^ set(test_targets))}")
    temporary = out / "evaluation.partial.h5ad"
    sliced.write_h5ad(temporary)
    temporary.replace(out / "evaluation.h5ad")

    source_manifest = json.loads((SOURCE_FIXTURE / "manifest.json").read_text())
    manifest = {
        **source_manifest,
        "targets": test_targets,
        "n_targets": len(test_targets),
        "parent_fixture": str(SOURCE_FIXTURE),
        "selection": "intersection with predeclared jurkat_fusion_program test partition",
        "identity": identity,
    }
    atomic_json(out / "manifest.json", manifest)
    complete(marker, identity, [visible, out / "evaluation.h5ad", out / "manifest.json"])
    return out


def program_effects(weights: list[float], fixture: Path, out: Path) -> dict[str, Path]:
    """Map the frozen foundation/program effects to the fixture gene axis."""
    f = np.load(FOUNDATION)
    m = np.load(MODEL)
    targets = f["targets"].astype(str)
    parts = f["parts"].astype(str)
    model_genes = f["genes"].astype(str)
    x = f["x"].astype(np.float64)
    z = ((x - m["source_mean"]) @ m["encoder"]) / m["scale"]
    program = z @ m["decoder"] + m["destination_mean"]
    program -= program.mean(axis=0, keepdims=True)

    metadata = json.loads((fixture / "manifest.json").read_text())
    panel = np.asarray(metadata["targets"], dtype=str)
    row = {t: i for i, t in enumerate(targets)}
    if any(t not in row or parts[row[t]] != "test" for t in panel):
        raise ValueError("Derived panel is not wholly inside the fixed fusion test partition")
    rows = np.array([row[t] for t in panel], dtype=np.int64)

    visible = ad.read_h5ad(fixture / "visible.h5ad")
    genes = visible.var_names.to_numpy().astype(str)
    counts = sp.csr_matrix(visible.X)
    control = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
    control /= control.sum()
    pos = {g: i for i, g in enumerate(genes)}
    fixture_cols = np.array([pos.get(g, -1) for g in model_genes], dtype=np.int64)
    present = fixture_cols >= 0
    visible.file.close() if getattr(visible, "isbacked", False) else None

    def expand(effect: np.ndarray) -> np.ndarray:
        full = np.zeros((len(panel), len(genes)), dtype=np.float64)
        full[:, fixture_cols[present]] = effect[:, present]
        return full

    out.mkdir(parents=True, exist_ok=True)
    base_effect = expand(x[rows])
    base_lfc = scored_to_lfc(base_effect, control, floor_cpm=1.0, clip=3.0)
    paths = {"base": out / "base.npz"}
    np.savez_compressed(paths["base"], targets=panel, genes=genes, lfc=base_lfc.astype(np.float32))

    gi = {g: i for i, g in enumerate(genes)}
    for weight in weights:
        candidate = expand((1.0 - weight) * x[rows] + weight * program[rows])
        # The intervention gene is a known consequence rather than an inferred
        # trans program; preserve the foundation there exactly, as deployment does.
        for i, target in enumerate(panel):
            if target in gi:
                candidate[i, gi[target]] = base_effect[i, gi[target]]
        lfc = scored_to_lfc(candidate, control, floor_cpm=1.0, clip=3.0)
        tag = f"w{weight:.2f}".replace(".", "p")
        paths[tag] = out / f"{tag}.npz"
        np.savez_compressed(paths[tag], targets=panel, genes=genes, lfc=lfc.astype(np.float32))

    atomic_json(out / "config.json", {
        "foundation": file_identity(FOUNDATION),
        "model": file_identity(MODEL),
        "fixture": file_identity(fixture / "complete.json"),
        "weights": weights,
        "targets": panel.tolist(),
        "model_genes_present": int(present.sum()),
        "model_genes_total": int(len(model_genes)),
        "scored_effect_definition": "log1p(50000*p_pert)-log1p(50000*p_control)",
        "own_target_preserved": True,
    })
    return paths


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path,
                   default=DATA / "campaign/20261008/jurkat_fusion_program/official_test")
    p.add_argument("--weights", default="0.50,0.65")
    p.add_argument("--seeds", default="0")
    a = p.parse_args()
    weights = [float(v) for v in a.weights.split(",")]
    seeds = [int(v) for v in a.seeds.split(",")]

    f = np.load(FOUNDATION)
    fixed_test = set(f["targets"].astype(str)[f["parts"].astype(str) == "test"])
    source_panel = json.loads((SOURCE_FIXTURE / "manifest.json").read_text())["targets"]
    test_targets = [t for t in source_panel if t in fixed_test]
    if len(test_targets) != 20:
        raise ValueError(f"Expected 20 fixed-test fixture targets, found {len(test_targets)}")

    fixture = derived_fixture(a.out / "fixture_test20", test_targets)
    effects = program_effects(weights, fixture, a.out / "effects")
    scorer = a.out / "scorer"
    results = []
    for seed in seeds:
        for tag, path in effects.items():
            spec = (f"{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,"
                    f"grade:.9,pool:visible,seed:{seed}")
            result = run(parse_arm(spec), fixture, a.out / "runs", path, scorer)
            results.append({"variant": tag, "seed": seed, **result})
            atomic_json(a.out / "results.json", results)

    base = {r["seed"]: r for r in results if r["variant"] == "base"}
    paired = []
    for r in results:
        if r["variant"] == "base":
            continue
        b = base[r["seed"]]
        paired.append({"variant": r["variant"], "seed": r["seed"],
                       **{f"delta_{k}": r[k] - b[k]
                          for k in ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")}})
    atomic_json(a.out / "paired.json", paired)
    print(json.dumps(paired, indent=2))


if __name__ == "__main__":
    main()
