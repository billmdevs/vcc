"""Official-like test of leave-family-out global generics on three contexts."""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np

from control_generic_bench import SCREEN_FAMILY
from emission_probe import parse_arm, run
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
BENCH = DATA / "campaign/20261008/control_generic_bench"
OUT = DATA / "campaign/20261008/crossfamily_generic_official"
LOCATIONS = {
    "H1": {
        "family": "H1",
        "fixture": DATA / "campaign/20260909/fixtures/H1-8b792aeda4504351",
        "scorer": DATA / "campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c",
        "base": DATA / "campaign/20261001/confirm_kolf_zscore/H1/baseline.npz",
    },
    "jurkat": {
        "family": "JURKAT",
        "fixture": DATA / "campaign/20260911/fixtures/jurkat_100",
        "scorer": DATA / "campaign/20260911/confirmation/evaluation/jurkat_100",
        "base": DATA / "campaign/20261001/confirm_kolf_zscore/jurkat/baseline.npz",
    },
    "hepg2": {
        "family": "HEPG2",
        "fixture": DATA / "campaign/20260911/fixtures/hepg2_100",
        "scorer": DATA / "campaign/20261001/hepg2_scorer",
        "base": DATA / "campaign/20261001/confirm_kolf_norm_hepg2/hepg2/baseline.npz",
    },
}
METRICS = ("overall", "pds", "mse", "nmae", "fid", "reach", "jac")


def family_means() -> tuple[np.ndarray, dict[str, np.ndarray]]:
    with np.load(BENCH / "challenge_generics.npz", allow_pickle=True) as source:
        genes = source["genes"].astype(str)
    means = {}
    for family in sorted(set(SCREEN_FAMILY.values())):
        names = [name for name, assigned in SCREEN_FAMILY.items() if assigned == family]
        rows = []
        for name in names:
            with np.load(BENCH / "screen_cache" / f"{name}.npz") as source:
                rows.append(0.5 * (source["mean_a"].astype(np.float64)
                                   + source["mean_b"].astype(np.float64)))
        means[family] = np.mean(rows, axis=0)
    return genes, means


def build_effect(base_path: Path, generic_genes: np.ndarray, direction: np.ndarray,
                 strength: float, out: Path) -> None:
    with np.load(base_path) as source:
        arrays = {key: source[key].copy() for key in source.files}
    targets = arrays["targets"].astype(str)
    genes = arrays["genes"].astype(str)
    positions = {gene: index for index, gene in enumerate(generic_genes)}
    mapped = np.zeros(len(genes), dtype=np.float64)
    present = np.array([gene in positions for gene in genes])
    mapped[present] = direction[[positions[gene] for gene in genes[present]]]
    mapped /= max(float(np.linalg.norm(mapped)), 1e-12)
    base = arrays["lfc"].astype(np.float64)
    calls = base + strength * np.linalg.norm(base, axis=1, keepdims=True) * mapped[None, :]
    cell = np.sign(calls) * np.abs(base)
    own = {gene: index for index, gene in enumerate(genes)}
    for row, target in enumerate(targets):
        if target in own:
            col = own[target]
            cell[row, col] = base[row, col]
            calls[row, col] = base[row, col]
    np.savez_compressed(out, targets=targets, genes=genes, lfc=cell,
                        call_lfc=calls, bulk_lfc=base)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--contexts", default="H1,jurkat,hepg2")
    parser.add_argument("--strengths", default="0,0.25,0.5,0.75")
    args = parser.parse_args()
    contexts = args.contexts.split(",")
    strengths = [float(value) for value in args.strengths.split(",")]
    OUT.mkdir(parents=True, exist_ok=True)
    generic_genes, means = family_means()
    results, paired = [], []
    for context in contexts:
        location = LOCATIONS[context]
        direction = np.mean(
            [value for family, value in means.items() if family != location["family"]],
            axis=0,
        )
        effects = OUT / "effects" / context
        effects.mkdir(parents=True, exist_ok=True)
        context_results = []
        for strength in strengths:
            tag = f"lfo_global_l{strength:g}".replace(".", "p")
            effect = effects / f"{tag}.npz"
            build_effect(location["base"], generic_genes, direction, strength, effect)
            spec = (f"{tag}_seed0=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,"
                    "pool:visible,seed:0,bulkalpha:1,carriers:16,nbbase:1,cexempt:20")
            run_root = OUT / "runs" / context
            score = run(parse_arm(spec), location["fixture"], run_root,
                        effect, location["scorer"])
            # emission_probe retains its prediction for general debugging.  This
            # grid needs the score/effects only, and each H1 prediction is ~1.9 GB.
            for prediction in (run_root / "arms").glob(
                    f"{tag}_seed0-*/prediction.h5ad"):
                prediction.unlink()
            row = {"context": context, "family": location["family"],
                   "strength": strength, "seed": 0, **score}
            results.append(row)
            context_results.append(row)
            atomic_json(OUT / "results.json", results)
        baseline = context_results[0]
        paired.extend([
            {"context": context, "strength": row["strength"],
             **{f"delta_{metric}": row[metric] - baseline[metric] for metric in METRICS}}
            for row in context_results[1:]
        ])
        atomic_json(OUT / "paired.json", paired)
    report = {
        "design": "leave destination family out; generic added to signs/call ranking only; pooled head fixed",
        "contexts": contexts,
        "strengths": strengths,
        "inputs": {context: file_identity(LOCATIONS[context]["base"])
                   for context in contexts},
        "paired": paired,
    }
    atomic_json(OUT / "report.json", report)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
