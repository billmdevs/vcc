"""Select Jurkat cell/call program weights without touching the fixed test set.

The operator hyperparameters were selected previously on the matrix validation
partition. This experiment refits that frozen operator on training targets only,
creates a validation-target view of the Jurkat cell fixture, and selects the two
renderer-head weights using the official six-member scorer. The pooled head
remains at the already-selected weight 0.65 in every candidate.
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

from emission_probe import parse_arm, run
from jurkat_dualhead_official import s8c_cell_twin
from jurkat_fusion_program import fit
from jurkat_s8b_fusion_official import incumbent_for, program_lfc, s8b_twin
from vcc26.provenance import atomic_json, cache_valid, complete, file_identity


DATA = DATA_ROOT
SOURCE_FIXTURE = DATA / "campaign/20260911/fixtures/jurkat_100"
FOUNDATION = DATA / "campaign/20261008/jurkat_fusion_program/foundation.npz"
DEFAULT_OUT = DATA / "campaign/20261008/jurkat_fusion_program/dualhead_validation"
MODEL_SEED = 20261008 + 128


def validation_fixture(out: Path, targets: list[str]) -> Path:
    identity = {
        "kind": "predeclared-fusion-validation-target view",
        "source": file_identity(SOURCE_FIXTURE / "complete.json"),
        "targets": targets,
        "implementation": file_identity(__file__)["sha256"],
    }
    marker = out / "complete.json"
    if cache_valid(marker, identity):
        return out
    if marker.exists():
        raise RuntimeError(f"Refusing to replace nonmatching validation fixture: {out}")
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
        keep = (labels == "non-targeting") | np.isin(labels, targets)
        sliced = real[keep].to_memory()
    finally:
        real.file.close()
    observed = set(sliced.obs["target_gene"].astype(str)) - {"non-targeting"}
    if observed != set(targets):
        raise ValueError(f"Validation fixture target mismatch: {sorted(observed ^ set(targets))}")
    temporary = out / "evaluation.partial.h5ad"
    sliced.write_h5ad(temporary)
    temporary.replace(out / "evaluation.h5ad")

    source_manifest = json.loads((SOURCE_FIXTURE / "manifest.json").read_text())
    manifest = {
        **source_manifest,
        "targets": targets,
        "n_targets": len(targets),
        "parent_fixture": str(SOURCE_FIXTURE),
        "selection": "intersection with predeclared jurkat_fusion_program validation partition",
        "identity": identity,
    }
    atomic_json(out / "manifest.json", manifest)
    complete(marker, identity, [visible, out / "evaluation.h5ad", out / "manifest.json"])
    return out


def train_only_model(out: Path) -> Path:
    identity = {
        "foundation": file_identity(FOUNDATION),
        "implementation": file_identity(Path(__file__).resolve().parents[1] / 'models' / 'jurkat_fusion_program.py'),
        "rank": 128,
        "strength": 0.1,
        "intercept": True,
        "seed": MODEL_SEED,
        "fit_partition": "train",
    }
    marker = out / "complete.json"
    model = out / "model.npz"
    if cache_valid(marker, identity):
        return model
    if marker.exists():
        raise RuntimeError(f"Refusing to replace nonmatching train-only model: {out}")
    out.mkdir(parents=True, exist_ok=True)
    with np.load(FOUNDATION) as z:
        parts = z["parts"].astype(str)
        x = z["x"].astype("float32")
        y = z["y"].astype("float32")
        genes = z["genes"].astype(str)
    _, state = fit(x, y, parts == "train", rank=128, strength=0.1,
                   intercept=True, seed=MODEL_SEED)
    temporary = out / "model.partial.npz"
    np.savez_compressed(temporary, genes=genes, **state)
    temporary.replace(model)
    atomic_json(out / "config.json", identity)
    complete(marker, identity, [model, out / "config.json"])
    return model


def load_fixture(fixture: Path) -> tuple[np.ndarray, np.ndarray, sp.csr_matrix, np.ndarray]:
    meta = json.loads((fixture / "manifest.json").read_text())
    targets = np.asarray(meta["targets"], dtype=str)
    visible = ad.read_h5ad(fixture / "visible.h5ad")
    genes = visible.var_names.to_numpy().astype(str)
    counts = sp.csr_matrix(visible.X, dtype=np.float64)
    share = np.asarray(counts.sum(axis=0)).ravel()
    share /= share.sum()
    return targets, genes, counts, share


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    p.add_argument("--mean-weights", default="0.35,0.50,0.65,0.80,1.00")
    p.add_argument("--call-weights", default="0.35,0.50,0.65,0.80,1.00")
    p.add_argument("--seed", type=int, default=0)
    a = p.parse_args()
    mean_weights = [float(v) for v in a.mean_weights.split(",")]
    call_weights = [float(v) for v in a.call_weights.split(",")]
    if 0.65 not in mean_weights or 0.65 not in call_weights:
        raise ValueError("Both axes must include the frozen 0.65 anchor")
    a.out.mkdir(parents=True, exist_ok=True)

    with np.load(FOUNDATION) as z:
        all_targets = z["targets"].astype(str)
        parts = z["parts"].astype(str)
    validation = set(all_targets[parts == "validation"])
    source_panel = json.loads((SOURCE_FIXTURE / "manifest.json").read_text())["targets"]
    selected = [t for t in source_panel if t in validation]
    if len(selected) != 32:
        raise ValueError(f"Expected 32 validation fixture targets, found {len(selected)}")

    fixture = validation_fixture(a.out / "fixture_validation32", selected)
    model = train_only_model(a.out / "train_only_model")
    targets, genes, counts, share = load_fixture(fixture)
    incumbent = incumbent_for(targets, genes)
    cell_lfc, call_lfc, cell_report = s8c_cell_twin(targets, genes, counts, incumbent)
    bulk_lfc, bulk_report = s8b_twin(targets, genes, counts, share, incumbent)

    weights = sorted(set(mean_weights + call_weights + [0.65]))
    cell_program, call_program = {}, {}
    for weight in weights:
        cell_program[weight], _ = program_lfc(
            targets, genes, share, cell_lfc, weight=weight, center="all",
            model_path=model, expected_part="validation"
        )
        call_program[weight], _ = program_lfc(
            targets, genes, share, call_lfc, weight=weight, center="all",
            model_path=model, expected_part="validation"
        )
    candidate_bulk, bulk_transport = program_lfc(
        targets, genes, share, bulk_lfc, weight=0.65, center="all",
        model_path=model, expected_part="validation"
    )

    effects = a.out / "effects"
    effects.mkdir(exist_ok=True)
    paths = {"baseline": effects / "baseline.npz"}
    np.savez_compressed(paths["baseline"], targets=targets, genes=genes,
                        lfc=cell_lfc, call_lfc=call_lfc, bulk_lfc=bulk_lfc)
    candidates = [(weight, 0.65) for weight in mean_weights]
    candidates += [(0.65, weight) for weight in call_weights if weight != 0.65]
    for mean_weight, call_weight in candidates:
        tag = f"dual_m{mean_weight:.2f}_c{call_weight:.2f}".replace(".", "p")
        paths[tag] = effects / f"{tag}.npz"
        np.savez_compressed(paths[tag], targets=targets, genes=genes,
                            lfc=cell_program[mean_weight],
                            call_lfc=call_program[call_weight],
                            bulk_lfc=candidate_bulk)
    atomic_json(effects / "config.json", {
        "fixture": file_identity(fixture / "complete.json"),
        "foundation": file_identity(FOUNDATION),
        "model": file_identity(model),
        "cell_twin": cell_report,
        "bulk_twin": bulk_report,
        "bulk_transport": bulk_transport,
        "selection_design": "one-factor sweeps around 0.65; pooled weight fixed at 0.65",
        "mean_weights": mean_weights,
        "call_weights": call_weights,
    })

    scorer = a.out / "scorer"
    results = []
    for tag, effect in paths.items():
        spec = (f"{tag}_seed{a.seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                f"pool:visible,seed:{a.seed},bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
        result = run(parse_arm(spec), fixture, a.out / "runs", effect, scorer)
        results.append({"variant": tag, "seed": a.seed, **result})
        atomic_json(a.out / "results.json", results)

    base = results[0]
    paired = [{"variant": result["variant"], "seed": result["seed"],
               **{f"delta_{key}": result[key] - base[key]
                  for key in ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")}}
              for result in results[1:]]
    best = max(results[1:], key=lambda result: result["overall"])
    selection = {
        "criterion": "maximum official six-member overall on the validation-target fixture",
        "selected": best["variant"],
        "validation_overall": best["overall"],
        "baseline_overall": base["overall"],
        "delta_overall": best["overall"] - base["overall"],
        "fixed_test_opened": False,
    }
    atomic_json(a.out / "paired.json", paired)
    atomic_json(a.out / "selection.json", selection)
    print(json.dumps({"selection": selection, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
