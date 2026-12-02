"""Optional all-target GSE249595 import on a reliability-restricted RNA axis.

The ordinary importer is challenge-panel aligned.  This extension aggregates
all ~18.6k guide targets so guide-half shrinkage can be tuned on non-challenge
targets.  To keep the asset bounded, its RNA axis is the paper's exact targeted
primer panel (Supplementary Table 2) plus Tier-2 genes admitted by the panel
pilot's independent-guide reliability diagnostic.

Outputs remain sparse and are not directly consumable by the submission builder.
No challenge truth, submission, or delivery queue is read or written.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import json
from pathlib import Path
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import sys

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable

import numpy as np
import scipy.sparse as sp

from import_song_jurkat import (ALL_CHANNELS, Archive, CONTROL, LABELS,
                                import_channel, parse_guide, read_features)
from vcc26.challenge import axis
from vcc26.provenance import atomic_json, complete, digest, file_identity


MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"


def primer_genes(workbook: Path):
    """Exact symbols from MOESM3 Supplementary Table 2, using only stdlib XML."""
    with ZipFile(workbook) as z:
        ns = {"m": MAIN, "r": REL}
        strings = []
        shared = ET.fromstring(z.read("xl/sharedStrings.xml"))
        for item in shared.findall("m:si", ns):
            strings.append("".join(node.text or "" for node in item.findall(".//m:t", ns)))
        book = ET.fromstring(z.read("xl/workbook.xml"))
        relations = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        targets = {node.attrib["Id"]: node.attrib["Target"] for node in relations}
        sheet = next(node for node in book.findall(".//m:sheet", ns)
                     if node.attrib["name"] == "Table_S2")
        target = "xl/" + targets[sheet.attrib[f"{{{REL}}}id"]].lstrip("/")
        tree = ET.fromstring(z.read(target))
        values = []
        started = False
        for row in tree.findall(".//m:row", ns):
            first = None
            for cell in row.findall("m:c", ns):
                if not cell.attrib.get("r", "").startswith("A"):
                    continue
                value = cell.find("m:v", ns)
                if value is not None:
                    first = value.text
                    if cell.attrib.get("t") == "s":
                        first = strings[int(first)]
                break
            if first == "symbol":
                started = True
            elif started and first and not str(first).startswith("*"):
                values.append(str(first))
    if not 350 <= len(values) <= 400 or len(set(values)) != len(values):
        raise ValueError(f"Unexpected targeted-primer panel: {len(values)} rows")
    return values


def all_targets(archive: Archive):
    labels = []
    for row in read_features(archive, 1, "guides"):
        target, _ = parse_guide(row[1])
        labels.append(target)
    unique = sorted(set(labels) - {CONTROL}) + [CONTROL]
    if not 18_000 <= len(unique) - 1 <= 19_000:
        raise ValueError(f"Unexpected guide target count: {len(unique) - 1}")
    return unique


def gene_axis(workbook: Path, pilot: Path, threshold: float):
    challenge_genes = axis()
    primer = set(primer_genes(workbook))
    z = np.load(pilot, allow_pickle=True)
    if z["genes"].astype(str).tolist() != challenge_genes.tolist():
        raise ValueError("Pilot reliability axis differs from current challenge axis")
    corr = z["gene_corr_activated_combined"]
    ntc = z["mask_activated_combined_ntc10"].astype(bool)
    tier2 = set(challenge_genes[ntc & np.isfinite(corr) & (corr >= threshold)]) - primer
    keep = np.array([(g in primer) or (g in tier2) for g in challenge_genes])
    genes = challenge_genes[keep]
    return genes, np.isin(genes, list(primer)), np.isin(genes, list(tier2)), primer, tier2


def finalize_sparse(work: Path, out: Path, targets, genes, primer_mask, tier2_mask,
                    config, source):
    out.mkdir(parents=True, exist_ok=True)
    shape = (len(LABELS) * len(targets), len(genes))
    sums_paths = []
    for half, channels in enumerate((range(1, 17, 2), range(2, 17, 2))):
        acc = sp.csr_matrix(shape, dtype=np.int64)
        for channel in channels:
            acc = acc + sp.load_npz(work / f"channel_{channel:02d}/sums.npz")
        path = out / f"sums_{'a' if half == 0 else 'b'}.npz"
        sp.save_npz(path, acc.tocsr(), compressed=True)
        sums_paths.append(path)
    cells = np.zeros((2, len(LABELS), len(targets)), dtype=np.int64)
    umis = np.zeros_like(cells)
    readout = np.zeros((len(LABELS), len(genes)), dtype=np.int64)
    for channel in ALL_CHANNELS:
        z = np.load(work / f"channel_{channel:02d}/stats.npz")
        half = (channel - 1) % 2
        cells[half] += z["cells"].reshape(len(LABELS), len(targets))
        umis[half] += z["umis"].reshape(len(LABELS), len(targets))
        readout += z["readout_umi"]
    np.savez_compressed(out / "metadata.npz", targets=np.asarray(targets), genes=genes,
                        labels=np.asarray(LABELS), cells=cells, umis=umis,
                        readout_umi=readout, primer_mask=primer_mask, tier2_mask=tier2_mask)
    coverage = {}
    for i, label in enumerate(LABELS):
        both = (cells[0, i, :-1] > 0) & (cells[1, i, :-1] > 0)
        coverage[label] = dict(targets_both_halves=int(both.sum()),
                               target_cells_a_q=np.quantile(cells[0, i, :-1], [.1, .5, .9]).tolist(),
                               target_cells_b_q=np.quantile(cells[1, i, :-1], [.1, .5, .9]).tolist(),
                               ntc_cells_a=int(cells[0, i, -1]), ntc_cells_b=int(cells[1, i, -1]))
    report = dict(targets=len(targets) - 1, genes=len(genes), primer_genes=int(primer_mask.sum()),
                  tier2_genes=int(tier2_mask.sum()), sparse_nonzero_a=int(sp.load_npz(sums_paths[0]).nnz),
                  sparse_nonzero_b=int(sp.load_npz(sums_paths[1]).nnz), coverage=coverage,
                  warning="High-MOI marginal target-vs-NTC-carrier statistics; activated labels remain separate")
    atomic_json(out / "audit.json", report)
    identity = dict(config=config, source=source, importer=file_identity(__file__),
                    base_importer=file_identity(Path(__file__).resolve().parents[1] / 'data' / 'import_song_jurkat.py'))
    complete(out / "complete.json", identity,
             [*sums_paths, out / "metadata.npz", out / "audit.json"], **report)
    print(json.dumps(dict(output=str(out), **report), indent=2, sort_keys=True), flush=True)


def main(args):
    source = args.source.resolve()
    archive = Archive(source)
    try:
        targets = all_targets(archive)
        genes, primer_mask, tier2_mask, primer, tier2 = gene_axis(
            args.workbook, args.pilot, args.tier2_corr)
        config = dict(min_rna_depth=args.min_rna_depth,
                      min_hash_dominance=args.min_hash_dominance,
                      min_guide_umi=args.min_guide_umi, tier2_corr=args.tier2_corr,
                      targets=len(targets) - 1, genes=genes.tolist(),
                      primer_workbook=file_identity(args.workbook), pilot=file_identity(args.pilot))
        run_id = digest(config)[:12]
        work = args.work / run_id
        out = args.out / run_id
        work.mkdir(parents=True, exist_ok=True)
        for channel in ALL_CHANNELS:
            import_channel(archive, channel, work, genes, targets, args.min_rna_depth,
                           args.min_hash_dominance, args.min_guide_umi)
    finally:
        archive.close()
    finalize_sparse(work, out, targets, genes, primer_mask, tier2_mask, config,
                    dict(path=str(source), geo="GSE249595", doi="10.1038/s41556-025-01626-9"))


if __name__ == "__main__":
    raw = DATA_ROOT / "raw/song2025_jurkat_gw"
    data = DATA_ROOT
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=raw / "extracted")
    p.add_argument("--workbook", type=Path, default=raw / "41556_2025_1626_MOESM3_ESM.xlsx")
    p.add_argument("--pilot", type=Path, default=data / "campaign/20261004/song_jurkat_crossfit/crossfit_effects_masks.npz")
    p.add_argument("--work", type=Path, default=data / "work/song_jurkat_alltargets")
    p.add_argument("--out", type=Path, default=data / "atlas/song_jurkat_alltargets")
    p.add_argument("--tier2-corr", type=float, default=.1)
    p.add_argument("--min-rna-depth", type=int, default=500)
    p.add_argument("--min-hash-dominance", type=float, default=.5)
    p.add_argument("--min-guide-umi", type=int, default=5)
    main(p.parse_args())
