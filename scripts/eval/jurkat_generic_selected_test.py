"""One-shot fixed-test confirmation of the validation-selected generic strength."""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import json
import os
from pathlib import Path

import anndata as ad
import numpy as np

from emission_probe import parse_arm, run
from jurkat_generic_validation import candidate
from jurkat_s8b_fusion_official import DATA, FIXTURE, SCORER
from vcc26.provenance import atomic_json, file_identity


GENERIC = DATA / "campaign/20261008/nadig_generic_holdout/generic.npz"
SELECTION = (DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_validation"
             / "selection.json")
BASE_ROOT = DATA / "campaign/20261008/jurkat_fusion_program/dualhead_mean080_test"
BASE_EFFECT = BASE_ROOT / "effects/dual_all_m0p80_c0p65_b0p65.npz"
SOURCE_FIXTURE = DATA / "campaign/20260911/fixtures/jurkat_100"
OUT = DATA / "campaign/20261008/jurkat_fusion_program/jurkat_generic_selected_test"
METRICS = ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")


def restore_fixture() -> None:
    manifest = json.loads((FIXTURE / "manifest.json").read_text())
    targets = manifest["targets"]
    visible = FIXTURE / "visible.h5ad"
    if not visible.exists():
        os.link(SOURCE_FIXTURE / "visible.h5ad", visible)
    evaluation = FIXTURE / "evaluation.h5ad"
    if not evaluation.exists():
        source = ad.read_h5ad(SOURCE_FIXTURE / "evaluation.h5ad", backed="r")
        try:
            labels = source.obs["target_gene"].astype(str).to_numpy()
            keep = (labels == "non-targeting") | np.isin(labels, targets)
            sliced = source[keep].to_memory()
        finally:
            source.file.close()
        observed = set(sliced.obs["target_gene"].astype(str)) - {"non-targeting"}
        if observed != set(targets):
            raise ValueError("Restored fixed-test targets differ from the frozen manifest")
        temporary = evaluation.with_suffix(".partial.h5ad")
        sliced.write_h5ad(temporary)
        temporary.replace(evaluation)


def main() -> None:
    selection = json.loads(SELECTION.read_text())
    if selection["fixed_20_target_test_opened"]:
        raise ValueError("Selection record says the fixed test was already opened")
    strength = float(selection["selected_strength"])
    restore_fixture()
    OUT.mkdir(parents=True, exist_ok=True)

    with np.load(BASE_EFFECT) as source:
        arrays = {key: source[key].copy() for key in source.files}
    genes = arrays["genes"].astype(str)
    with np.load(GENERIC) as source:
        generic_genes = source["genes"].astype(str)
        generic = source["generic"].astype(np.float64)
    positions = {gene: index for index, gene in enumerate(generic_genes)}
    direction = np.zeros(len(genes), dtype=np.float64)
    present = np.array([gene in positions for gene in genes])
    direction[present] = generic[[positions[gene] for gene in genes[present]]]
    direction /= max(float(np.linalg.norm(direction)), 1e-12)

    tag = f"m080_generic_selected_l{strength:g}".replace(".", "p")
    effects = OUT / "effects"
    effects.mkdir(exist_ok=True)
    effect = effects / f"{tag}.npz"
    np.savez_compressed(effect, **candidate(arrays, direction, strength))

    old = json.loads((BASE_ROOT / "results.json").read_text())
    s8c = {row["seed"]: row for row in old if row["variant"] == "s8c_twin"}
    program = {row["seed"]: row for row in old
               if row["variant"] == "dual_all_m0p80_c0p65_b0p65"}
    results, paired = [], []
    for seed in (0, 1):
        spec = (f"{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                f"pool:visible,seed:{seed},bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
        score = run(parse_arm(spec), FIXTURE, OUT / "runs", effect, SCORER)
        results.append({"variant": tag, "strength": strength, "seed": seed, **score})
        paired.append({
            "variant": tag, "strength": strength, "seed": seed,
            **{f"delta_s8c_{metric}": score[metric] - s8c[seed][metric]
               for metric in METRICS},
            **{f"delta_program_{metric}": score[metric] - program[seed][metric]
               for metric in METRICS},
        })
        atomic_json(OUT / "results.json", results)
        atomic_json(OUT / "paired.json", paired)
    atomic_json(OUT / "config.json", {
        "selection": file_identity(SELECTION),
        "base": file_identity(BASE_EFFECT),
        "generic": file_identity(GENERIC),
        "strength": strength,
        "fixed_test_variants": 1,
        "seeds": [0, 1],
    })
    selection["fixed_20_target_test_opened"] = True
    selection["fixed_test_result"] = file_identity(OUT / "paired.json")
    atomic_json(SELECTION, selection)
    print(json.dumps({"selection": selection, "paired": paired}, indent=2))


if __name__ == "__main__":
    main()
