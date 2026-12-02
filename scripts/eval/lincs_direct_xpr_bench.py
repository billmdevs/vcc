"""Evaluate direct LINCS gene-overexpression signatures as inverse KO priors.

Only targets that overlap the active challenge are extracted.  Selection is
performed against independent public CRISPR screens; the hidden challenge
contexts are never used.  LINCS ``trt_xpr`` is overexpression, so both the raw
and sign-inverted directions are reported rather than silently treating it as
knockout data.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import json
from pathlib import Path

import h5py
import indexed_gzip
import numpy as np
import pandas as pd

from vcc26.atlas import Screen
from vcc26.challenge import axis, panel


RAW = DATA_ROOT / "raw/lincs_gse106127"
GCTX = RAW / "GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx.gz"
SIG = RAW / "GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz"
GENE = RAW / "GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz"
GENERIC = DATA_ROOT / "campaign/20261008/lincs_xpr_generics/generics.npz"
SCREENS = (
    "kolf2026", "nadig_hepg2", "nadig_jurkat", "orion_hct116",
    "orion_hek293t", "replogle_k562_essential", "replogle_k562_gwps",
    "replogle_rpe1", "tcell_rest", "tcell_stim8hr", "tcell_stim48hr",
    "telohaec_schnitzler", "vcc2025_h1", "vcc2025_h1_full",
    "viperturb_k562", "whitehead_h1",
)


def cosine(a, b):
    den = np.linalg.norm(a) * np.linalg.norm(b)
    return float(np.dot(a, b) / den) if den else 0.0


def extract(targets):
    meta = pd.read_csv(SIG, sep="\t")
    selected = meta[(meta.pert_type == "trt_xpr") & meta.pert_iname.isin(targets)].copy()
    raw = indexed_gzip.IndexedGzipFile(str(GCTX), index_file=str(GCTX) + ".gzidx")
    try:
        with h5py.File(raw, "r") as handle:
            all_col_ids = handle["0/META/COL/id"].asstr()[:]
            row_of = {signature: i for i, signature in enumerate(all_col_ids)}
            selected["matrix_row"] = selected.sig_id.map(row_of)
            if selected.matrix_row.isna().any():
                raise ValueError("selected LINCS signatures are absent from the GCTX")
            selected = selected.sort_values("matrix_row")
            rows = selected.matrix_row.to_numpy(dtype=int)
            col_ids = all_col_ids[rows]
            expected = selected.sig_id.to_numpy()
            if not np.array_equal(col_ids, expected):
                raise ValueError("LINCS matrix columns do not match signature metadata")
            gene_ids = handle["0/META/ROW/id"].asstr()[:]
            values = handle["0/DATA/0/matrix"][rows, :]
    finally:
        raw.close()
    genes = pd.read_csv(GENE, sep="\t").set_index("pr_gene_id")
    info = genes.loc[gene_ids.astype(int)]
    selected = selected.reset_index(drop=True)
    return selected, info.reset_index(drop=True), np.asarray(values, dtype=np.float64)


def align(info, values):
    names = axis().astype(str)
    lookup = {g: i for i, g in enumerate(names)}
    symbols = info.pr_gene_symbol.astype(str).to_numpy()
    source = np.array([i for i, g in enumerate(symbols) if g in lookup])
    destination = np.array([lookup[symbols[i]] for i in source])
    out = np.zeros((len(values), len(names)), dtype=np.float64)
    out[:, destination] = values[:, source]
    masks = {}
    for label, keep in (
        ("landmark", info.pr_is_lm.to_numpy() == 1),
        ("bing", info.pr_is_bing.to_numpy() == 1),
        ("all", np.ones(len(info), dtype=bool)),
    ):
        q = np.zeros(len(names), dtype=bool)
        take = source[keep[source]]
        q[[lookup[symbols[i]] for i in take]] = True
        masks[label] = q
    return names, out, masks


def consensus(meta, values, generic):
    records = {}
    for (target, cell), group in meta.groupby(["pert_iname", "cell_id"], sort=True):
        rows = group.index.to_numpy()
        raw = np.median(values[rows], axis=0)
        residual = raw - generic[cell]
        records[(target, cell)] = {"raw": raw, "residual": residual, "replicates": len(rows)}
    return records


def screen_truth(screen, target, gene_idx):
    full, variance = screen.effects([target], gene_idx)
    halves = screen.halves([target], gene_idx)
    controls = screen.control_halves(gene_idx)
    from vcc26.atlas import profile
    a = profile(halves[0]) - profile(controls[0])
    b = profile(halves[1]) - profile(controls[1])
    return full[0], variance[0], cosine(a[0], b[0])


def main(args):
    args.out.mkdir(parents=True, exist_ok=True)
    challenge_targets = set(map(str, panel()))
    meta, info, values = extract(challenge_targets)
    names, aligned, masks = align(info, values)
    overlap = sorted(set(meta.pert_iname) & challenge_targets)
    generic_npz = np.load(GENERIC)
    if not np.array_equal(generic_npz["genes"].astype(str), names):
        raise ValueError("stored LINCS generic axis differs from challenge axis")
    generic = {cell: row for cell, row in zip(generic_npz["cells"].astype(str), generic_npz["generic"])}
    records = consensus(meta, aligned, generic)

    evaluations = []
    for screen_name in SCREENS:
        screen = Screen.load(screen_name)
        available = [t for t in overlap if t in screen.row and screen.cells[t] >= args.min_cells]
        for target in available:
            own = names == target
            for mask_name, source_mask in masks.items():
                use = screen.measured & source_mask & ~own
                genes = np.flatnonzero(use)
                if len(genes) < 100:
                    continue
                truth, variance, half_cosine = screen_truth(screen, target, genes)
                for (record_target, cell), variants in records.items():
                    if record_target != target:
                        continue
                    for variant in ("raw", "residual"):
                        prediction = variants[variant][genes]
                        c = cosine(prediction, truth)
                        evaluations.append({
                            "screen": screen_name, "target": target, "cell": cell,
                            "mask": mask_name, "variant": variant,
                            "genes": len(genes), "cells": int(screen.cells[target]),
                            "half_cosine": half_cosine, "cosine_xpr": c,
                            "cosine_inverse": -c,
                        })

    frame = pd.DataFrame(evaluations)
    summary = []
    for keys, group in frame.groupby(["cell", "mask", "variant"], sort=True):
        cell, mask_name, variant = keys
        for direction, column in (("xpr", "cosine_xpr"), ("inverse", "cosine_inverse")):
            target_means = group.groupby("target")[column].mean()
            summary.append({
                "cell": cell, "mask": mask_name, "variant": variant,
                "direction": direction, "pairs": len(group),
                "screens": group.screen.nunique(), "targets": group.target.nunique(),
                "mean_cosine": float(group[column].mean()),
                "median_cosine": float(group[column].median()),
                "positive_fraction": float((group[column] > 0).mean()),
                "target_macro_cosine": float(target_means.mean()),
                "target_cosines": {k: float(v) for k, v in target_means.items()},
            })
    summary.sort(key=lambda x: x["mean_cosine"], reverse=True)
    extraction = {
        "perturbation_semantics": "trt_xpr gene overexpression; inverse is the KO hypothesis",
        "targets": overlap, "signatures": len(meta), "cells": sorted(meta.cell_id.unique()),
        "signatures_by_target": {k: int(v) for k, v in meta.groupby("pert_iname").size().items()},
    }
    report = {"extraction": extraction, "summary": summary, "evaluations": evaluations}
    (args.out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    np.savez_compressed(
        args.out / "direct_signatures.npz", targets=meta.pert_iname.to_numpy().astype(str),
        cells=meta.cell_id.to_numpy().astype(str), signatures=meta.sig_id.to_numpy().astype(str),
        genes=names, z=aligned.astype(np.float32),
        landmark=masks["landmark"], bing=masks["bing"],
    )
    print(json.dumps(extraction, indent=2))
    print(json.dumps(summary[:12], indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--min-cells", type=int, default=50)
    main(parser.parse_args())
