"""Orientation-stability audit for a Song target-specific incumbent modifier.

This intentionally excludes every challenge target and all evaluation-target
genes.  It is a research benchmark only and never writes prediction files.
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from song_nadig_decoder import (DATA, incumbent_transfer, load_song, load_truth,
                                metrics, source_transfer, stable_part)
from vcc26.provenance import atomic_json, file_identity


def blend(base, addon, weight):
    bn = np.linalg.norm(base, axis=1, keepdims=True)
    an = np.linalg.norm(addon, axis=1, keepdims=True)
    direction = ((1 - weight) * base / np.maximum(bn, 1e-12)
                 + weight * addon / np.maximum(an, 1e-12))
    direction /= np.maximum(np.linalg.norm(direction, axis=1, keepdims=True), 1e-12)
    return direction * bn


def main(args):
    panel = set(pd.read_csv(DATA / "challenge2026/pert_counts.csv")
                .target_gene.astype(str))
    metadata = np.load(args.song / "metadata.npz", allow_pickle=True)
    song_targets = set(metadata["targets"].astype(str)) - {"non-targeting"}
    nadig = pd.read_csv(DATA / "atlas/nadig_jurkat/targets.csv")
    candidates = [t for t in nadig.target.astype(str)
                  if t != "non-targeting" and t in song_targets and t not in panel]
    eligible, genes, output_cols, ya, yb, screen = load_truth(
        candidates, panel, args.min_nadig_half)
    xa, xb, input_genes, cells = load_song(args.song, eligible, args.prior_cells)
    keep = (cells[0] >= args.min_song_half) & (cells[1] >= args.min_song_half)
    targets = np.asarray(eligible)[keep]
    xa, xb, ya, yb = xa[keep], xb[keep], ya[keep], yb[keep]
    parts = np.asarray([stable_part(t) for t in targets])
    validation, test = parts == "validation", parts == "test"
    sa, sb, mapped = source_transfer(
        xa, xb, input_genes, genes, output_cols,
        screen.control_proportions(np.arange(len(genes))))
    incumbent, _, source_coverage = incumbent_transfer(
        targets.tolist(), genes, output_cols, screen)
    report = {
        "design": {
            "challenge_targets": int(sum(t in panel for t in targets)),
            "targets": len(targets), "validation": int(validation.sum()),
            "test": int(test.sum()), "input_genes": len(input_genes),
            "mapped_input_genes": mapped, "output_genes": len(output_cols),
            "weights": args.weights,
            "selection": "none; fixed-grid stability audit",
            "song_halves": "disjoint guide+channel parity",
            "nadig_halves": "atlas cell halves",
            "output_exclusions": "challenge genes and all evaluation-target genes",
        },
        "source_coverage": source_coverage, "orientations": {},
        "identities": {
            "code": file_identity(__file__),
            "decoder_code": file_identity(Path(__file__).resolve().parents[1] / 'models' / 'song_nadig_decoder.py'),
            "song": file_identity(args.song / "complete.json"),
            "nadig": file_identity(DATA / "atlas/nadig_jurkat/complete.json"),
        },
    }
    for name, mask, addon, truth in (
        ("validation_A", validation, sa, ya),
        ("validation_B", validation, sb, yb),
        ("test_A", test, sa, ya), ("test_B", test, sb, yb),
    ):
        baseline = metrics(incumbent[mask], truth[mask])
        grid = []
        for weight in args.weights:
            result = metrics(blend(incumbent[mask], addon[mask], weight), truth[mask])
            grid.append({"weight": weight, **result,
                         **{f"delta_{key}": result[key] - baseline[key]
                            for key in ("C", "PDS", "target_centered_C",
                                        "target_centered_PDS")}})
        report["orientations"][name] = {"baseline": baseline, "grid": grid}
    stable = {}
    for weight in args.weights:
        if weight == 0:
            continue
        rows = [next(x for x in value["grid"] if x["weight"] == weight)
                for value in report["orientations"].values()]
        stable[str(weight)] = {
            key: all(row[key] > 0 for row in rows)
            for key in ("delta_C", "delta_PDS", "delta_target_centered_C",
                        "delta_target_centered_PDS")
        }
    report["stable_positive_all_four_orientation_splits"] = stable
    args.out.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(args.out, report)
    print(json.dumps(report, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--song", type=Path,
                        default=DATA / "atlas/song_jurkat_alltargets/b4c87cb20859")
    parser.add_argument("--out", type=Path,
                        default=DATA / "campaign/20261004/song_nadig_decoder/modifier_report.json")
    parser.add_argument("--min-song-half", type=int, default=5)
    parser.add_argument("--min-nadig-half", type=int, default=10)
    parser.add_argument("--prior-cells", type=float, default=5.0)
    parser.add_argument("--weights", type=float, nargs="+",
                        default=[0, .01, .02, .05, .1, .2])
    main(parser.parse_args())
