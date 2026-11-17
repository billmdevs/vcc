"""Apply the disjointly trained fusion-to-Jurkat program to challenge context A.

The operator is trained in the Nadig-Jurkat scorer space.  Its predicted program
is target-centred, converted to an implied log2 multiplier under the Nadig
control, realized under context A's released control, then blended with the
incumbent A effect.  Contexts B and C are copied without modification.
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
import shutil
from pathlib import Path

import numpy as np

from build_matched_effects import scored_to_lfc
from vcc26 import challenge
from vcc26.atlas import Screen, realize
from vcc26.pooled_fusion import TS, fuse, load_source, reexpress, se_shrink
from vcc26.provenance import file_identity


NAMES = ("replogle_k562_gwps", "viperturb_k562", "orion_hct116",
         "orion_hek293t", "kolf2026", "tcell_rest", "tcell_stim8hr",
         "tcell_stim48hr", "whitehead_h1", "vcc2025_h1_full")
WEIGHTS = {"replogle_k562_gwps": 1, "viperturb_k562": 1,
           "orion_hct116": 2, "orion_hek293t": 2, "kolf2026": .5,
           "tcell_rest": 1, "tcell_stim8hr": 1, "tcell_stim48hr": 1,
           "whitehead_h1": 1, "vcc2025_h1_full": 2}


def control_share(context):
    counts = challenge.controls(context)
    total = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
    return total / total.sum()


def between(x):
    n = x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-12)
    c = n @ n.T
    return float(c[~np.eye(len(c), dtype=bool)].mean())


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--base", type=Path, required=True)
    p.add_argument("--model", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--weight", type=float, default=.65)
    p.add_argument("--delta-clip", type=float, default=2.0,
                   help="maximum absolute change to an incumbent LFC coefficient")
    a = p.parse_args()
    if not 0 <= a.weight <= 1:
        raise ValueError("weight must be in [0,1]")
    a.out.mkdir(parents=True, exist_ok=True)
    genes = challenge.axis().astype(str)
    targets = np.asarray(challenge.panel(), dtype=str)
    gi = {g: i for i, g in enumerate(genes)}
    m = np.load(a.model)
    model_genes = m["genes"].astype(str)
    cols = np.array([gi[g] for g in model_genes])

    nadig = Screen.load("nadig_jurkat")
    nadig_p = nadig.control_proportions(np.arange(len(genes)))
    sources = []
    for name in NAMES:
        print(f"SOURCE {name}", flush=True)
        source = load_source(name, targets, genes, center=True)
        sources.append(reexpress(se_shrink(source, 1.5), nadig_p, "sens"))
    foundation, denominator = fuse(sources, WEIGHTS, len(targets), len(genes), expr_gamma=1.0)
    nadig_base = np.log1p(TS * nadig_p)
    foundation = np.maximum(nadig_base[None, :] + foundation, 0.0) - nadig_base[None, :]
    x = foundation[:, cols]
    z = ((x - m["source_mean"]) @ m["encoder"]) / m["scale"]
    program = z @ m["decoder"] + m["destination_mean"]
    program -= program.mean(axis=0, keepdims=True)
    full_program = np.zeros((len(targets), len(genes)), dtype=np.float64)
    full_program[:, cols] = program
    nadig_lfc = scored_to_lfc(full_program, nadig_p, floor_cpm=1.0, clip=3.0)

    with np.load(a.base / "A.npz") as q:
        base_targets, base_genes, base_lfc = q["targets"].astype(str), q["genes"].astype(str), q["lfc"].astype(np.float64)
    if not (np.array_equal(base_targets, targets) and np.array_equal(base_genes, genes)):
        raise ValueError("base A metadata differs from the active challenge")
    pa = control_share("A")
    base_effect = realize(pa, base_lfc)
    transported = realize(pa, nadig_lfc)
    candidate_effect = base_effect.copy()
    candidate_effect[:, cols] = ((1.0 - a.weight) * base_effect[:, cols]
                                 + a.weight * transported[:, cols])
    # The target gene is a known intervention consequence, not an inferred trans
    # response; retain the incumbent there.
    for i, target in enumerate(targets):
        candidate_effect[i, gi[target]] = base_effect[i, gi[target]]
    # LFC has a per-row additive gauge: adding the same constant to every gene
    # leaves ``realize`` unchanged.  Invert the desired and incumbent effects
    # with the same wide guard, subtract them to cancel that gauge, and apply
    # only the bounded residual on modeled genes.  This preserves every
    # incumbent coefficient outside the model exactly; absolute clipping here
    # would otherwise truncate legitimate incumbent values above |3|.
    inverse_clip = max(32.0, float(np.max(np.abs(base_lfc))) + a.delta_clip)
    desired_lfc = scored_to_lfc(candidate_effect, pa, floor_cpm=0.0, clip=inverse_clip)
    reference_lfc = scored_to_lfc(base_effect, pa, floor_cpm=0.0, clip=inverse_clip)
    residual_lfc = desired_lfc[:, cols] - reference_lfc[:, cols]
    clipped_residual = np.clip(residual_lfc, -a.delta_clip, a.delta_clip)
    candidate_lfc = base_lfc.copy()
    candidate_lfc[:, cols] += clipped_residual
    for i, target in enumerate(targets):
        candidate_lfc[i, gi[target]] = base_lfc[i, gi[target]]
    roundtrip = realize(pa, candidate_lfc)
    np.savez_compressed(a.out / "A.npz", targets=targets, genes=genes,
                        lfc=candidate_lfc.astype(base_lfc.dtype, copy=False))
    for context in ("B", "C"):
        shutil.copyfile(a.base / f"{context}.npz", a.out / f"{context}.npz")
    bn = np.linalg.norm(base_effect[:, cols], axis=1)
    cn = np.linalg.norm(roundtrip[:, cols], axis=1)
    cosine = np.sum(base_effect[:, cols] * roundtrip[:, cols], axis=1) / np.maximum(bn * cn, 1e-12)
    outside = np.ones(len(genes), dtype=bool)
    outside[cols] = False
    own_change = np.array([candidate_lfc[i, gi[t]] - base_lfc[i, gi[t]]
                           for i, t in enumerate(targets)])
    error = np.abs(roundtrip - candidate_effect)
    worst = np.unravel_index(np.argmax(error), error.shape)
    report = {"base": str(a.base), "model": file_identity(a.model), "weight": a.weight,
              "delta_clip": a.delta_clip,
              "training_space": "Nadig Jurkat scored effect",
              "transport": "scored delta -> Nadig log2 multiplier -> context A scored delta",
              "target_centered_program": True, "model_genes": len(model_genes),
              "covered_targets": int(np.any(denominator[:, cols] > 0, axis=1).sum()),
              "roundtrip_max_abs": float(error.max()),
              "roundtrip_abs_quantiles": np.quantile(error, [.5, .9, .99, .999, 1]).tolist(),
              "roundtrip_worst": {"target": str(targets[worst[0]]), "gene": str(genes[worst[1]]),
                                    "desired": float(candidate_effect[worst]),
                                    "realized": float(roundtrip[worst])},
              "residual_clip_fraction": float(np.mean(np.abs(residual_lfc) > a.delta_clip)),
              "max_abs_coefficient_change": float(np.max(np.abs(candidate_lfc - base_lfc))),
              "max_abs_change_outside_model": float(np.max(np.abs(candidate_lfc[:, outside] - base_lfc[:, outside]))),
              "max_abs_own_target_change": float(np.max(np.abs(own_change))),
              "median_cosine_with_base": float(np.median(cosine)),
              "between_base": between(base_effect[:, cols]), "between_candidate": between(roundtrip[:, cols]),
              "contexts_BC": "byte-identical copies of the supplied base"}
    (a.out / "config.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
