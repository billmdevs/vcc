"""Leakage-safe Song TAP-seq -> Nadig Jurkat WTA decoder benchmark.

All 300 challenge targets are excluded before splitting.  Target names are split
by a stable SHA-256 hash.  Model selection uses the validation targets only and
the final metrics use never-seen test targets.  The two orientations also keep
Song's disjoint guide+channel halves and Nadig's atlas cell halves separate:

    Song A -> Nadig A (fit), Song B -> Nadig B (evaluate)
    Song B -> Nadig B (fit), Song A -> Nadig A (evaluate)

The primary input is the paper's exact primer panel.  The reliability-selected
Tier-2 axis is deliberately not used because its selection inspected both Song
halves.  Outputs are Nadig pooled effects on measured WTA genes after excluding
the challenge panel and every evaluation target gene, preventing a trivial cis
knockdown fingerprint from driving retrieval.

This is a research benchmark only.  It does not build or submit predictions.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.utils.extmath import randomized_svd

from vcc26.atlas import Screen, _log_ratio, profile, realize
from vcc26.pooled_fusion import TS, fuse, load_source
from vcc26.provenance import atomic_json, file_identity


DATA = DATA_ROOT
PROD_WEIGHTS = {
    "replogle_k562_gwps": 1.0,
    "viperturb_k562": 1.0,
    "orion_hct116": 2.0,
    "orion_hek293t": 2.0,
    "kolf2026": 0.5,
    "tcell_rest": 1.0,
    "tcell_stim8hr": 1.0,
    "tcell_stim48hr": 1.0,
}


def stable_part(target: str) -> str:
    bucket = int(hashlib.sha256(target.encode()).hexdigest()[:8], 16) % 10
    return "train" if bucket < 6 else ("validation" if bucket < 8 else "test")


def pds(pred: np.ndarray, truth: np.ndarray) -> float:
    if len(pred) < 2:
        return float("nan")
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    tn = truth / np.maximum(np.linalg.norm(truth, axis=1, keepdims=True), 1e-12)
    sim = pn @ tn.T
    diagonal = np.diag(sim)[:, None]
    rank = (sim > diagonal).sum(axis=1) + ((sim == diagonal).sum(axis=1) - 1) / 2
    return float(np.mean(1 - rank / (len(pred) - 1)))


def metrics(pred: np.ndarray, truth: np.ndarray) -> dict:
    den = np.linalg.norm(pred) * np.linalg.norm(truth)
    raw_c = float(np.sum(pred * truth) / den) if den > 0 else 0.0
    pc = pred - pred.mean(axis=0, keepdims=True)
    tc = truth - truth.mean(axis=0, keepdims=True)
    den = np.linalg.norm(pc) * np.linalg.norm(tc)
    centered_c = float(np.sum(pc * tc) / den) if den > 0 else 0.0
    return {
        "C": raw_c,
        "PDS": pds(pred, truth),
        "target_centered_C": centered_c,
        "target_centered_PDS": pds(pc, tc),
        "pred_rms": float(np.sqrt(np.mean(pred * pred))),
        "truth_rms": float(np.sqrt(np.mean(truth * truth))),
    }


def average_metrics(a: dict, b: dict) -> dict:
    return {k: float((a[k] + b[k]) / 2) for k in a}


def load_song(root: Path, targets: list[str], prior_cells: float):
    meta = np.load(root / "metadata.npz", allow_pickle=True)
    names = meta["targets"].astype(str).tolist()
    genes = meta["genes"].astype(str)
    primer = meta["primer_mask"].astype(bool)
    labels = meta["labels"].astype(str).tolist()
    untreated = labels.index("untreated")
    lookup = {t: i for i, t in enumerate(names)}
    target_rows = np.array([lookup[t] for t in targets])
    ntc = lookup["non-targeting"]
    cells = meta["cells"].astype(float)
    effects = []
    for half, suffix in enumerate(("a", "b")):
        sums = sp.load_npz(root / f"sums_{suffix}.npz")
        base = untreated * len(names)
        counts = sums[base + target_rows][:, primer].toarray().astype(float)
        control = sums[base + ntc][:, primer].toarray().ravel().astype(float)
        target_cells = cells[half, untreated, target_rows]
        control_cells = cells[half, untreated, ntc]
        effects.append(_log_ratio(counts, control, target_cells, control_cells, prior_cells))
    return effects[0], effects[1], genes[primer], cells[:, untreated, target_rows]


def load_truth(targets: list[str], challenge: set[str], min_nadig_half: int):
    screen = Screen.load("nadig_jurkat")
    genes = pd.read_csv(DATA / "challenge2026/gene_names.csv").iloc[:, 0].astype(str).to_numpy()
    table = screen.targets.set_index("target")
    eligible = [t for t in targets if table.loc[t, "cells_a"] >= min_nadig_half
                and table.loc[t, "cells_b"] >= min_nadig_half]
    # Exclude challenge genes and all evaluation target genes from the output.
    forbidden = challenge | set(eligible)
    keep = screen.measured.astype(bool) & ~np.isin(genes, list(forbidden))
    cols = np.flatnonzero(keep)
    sums = screen.halves(eligible, cols)
    control = screen.control_halves(cols)
    ya = profile(sums[0]) - profile(control[0])[None, :]
    yb = profile(sums[1]) - profile(control[1])[None, :]
    return eligible, genes, cols, ya, yb, screen


class Decoder:
    def __init__(self, xmean, xscale, ymean, weights, basis=None):
        self.xmean, self.xscale, self.ymean = xmean, xscale, ymean
        self.weights, self.basis = weights, basis

    def predict(self, x):
        z = ((x - self.xmean) / self.xscale) @ self.weights
        if self.basis is not None:
            z = z @ self.basis
        return z + self.ymean


def fit_decoder(x: np.ndarray, y: np.ndarray, alpha: float, rank: int | None,
                seed: int) -> Decoder:
    xm = x.mean(axis=0, keepdims=True)
    xs = x.std(axis=0, keepdims=True)
    xs[xs < 1e-6] = 1.0
    z = (x - xm) / xs
    ym = y.mean(axis=0, keepdims=True)
    yc = y - ym
    if rank is not None:
        rank = min(rank, len(x) - 1, x.shape[1], y.shape[1])
        _, _, basis = randomized_svd(yc, n_components=rank, n_iter=4,
                                     random_state=seed)
        response = yc @ basis.T
    else:
        basis = None
        response = yc
    gram = z.T @ z
    gram.flat[::len(gram) + 1] += alpha
    weights = np.linalg.solve(gram, z.T @ response)
    return Decoder(xm, xs, ym, weights, basis)


def paired_fit_eval(xa, xb, ya, yb, train, evaluation, alpha, rank, seed):
    ma = fit_decoder(xa[train], ya[train], alpha, rank, seed)
    mb = fit_decoder(xb[train], yb[train], alpha, rank, seed + 1)
    # Opposite held-out guide/channel and cell halves at evaluation time.
    pb = ma.predict(xb[evaluation])
    pa = mb.predict(xa[evaluation])
    ab = metrics(pb, yb[evaluation])
    ba = metrics(pa, ya[evaluation])
    stable = metrics(pa, pb)
    return average_metrics(ab, ba), {"Afit_Beval": ab, "Bfit_Aeval": ba,
                                      "prediction_half_stability": stable}, (pa, pb)


def source_transfer(xa, xb, input_genes, output_genes, output_cols, control_share):
    position = {g: i for i, g in enumerate(output_genes)}
    mapping = [(i, position[g]) for i, g in enumerate(input_genes) if g in position]
    out = []
    for x in (xa, xb):
        lfc = np.zeros((len(x), len(output_genes)), dtype=np.float64)
        for source_col, destination_col in mapping:
            lfc[:, destination_col] = x[:, source_col]
        out.append(realize(control_share, lfc)[:, output_cols])
    return out[0], out[1], len(mapping)


def incumbent_transfer(targets, genes, output_cols, nadig: Screen):
    sources = [load_source(name, targets, genes, center=True)
               for name in PROD_WEIGHTS]
    prediction, denominator = fuse(sources, PROD_WEIGHTS, len(targets), len(genes))
    base_share = nadig.control_proportions(np.arange(len(genes)))
    base = np.log1p(TS * base_share)
    prediction = np.maximum(base[None, :] + prediction, 0.0) - base[None, :]
    covered = denominator[:, output_cols].sum(axis=1) > 0
    return prediction[:, output_cols], covered, {
        name: int(len(source.rows)) for name, source in zip(PROD_WEIGHTS, sources)
    }


def main(args):
    started = time.time()
    panel = set(pd.read_csv(DATA / "challenge2026/pert_counts.csv").target_gene.astype(str))
    meta = np.load(args.song / "metadata.npz", allow_pickle=True)
    song_targets = set(meta["targets"].astype(str)) - {"non-targeting"}
    nadig_table = pd.read_csv(DATA / "atlas/nadig_jurkat/targets.csv")
    candidates = [t for t in nadig_table.target.astype(str)
                  if t != "non-targeting" and t in song_targets and t not in panel]
    eligible, genes, output_cols, ya, yb, nadig = load_truth(
        candidates, panel, args.min_nadig_half)
    xa, xb, input_genes, song_cells = load_song(args.song, eligible, args.prior_cells)
    keep_song = (song_cells[0] >= args.min_song_half) & (song_cells[1] >= args.min_song_half)
    targets = np.asarray(eligible)[keep_song]
    xa, xb, ya, yb = xa[keep_song], xb[keep_song], ya[keep_song], yb[keep_song]
    song_cells = song_cells[:, keep_song]
    parts = np.asarray([stable_part(t) for t in targets])
    train = parts == "train"
    validation = parts == "validation"
    test = parts == "test"
    if min(train.sum(), validation.sum(), test.sum()) < 100:
        raise ValueError("Hash split unexpectedly small")

    candidates_report = []
    for alpha in args.alphas:
        for rank in args.ranks:
            summary, detail, _ = paired_fit_eval(
                xa, xb, ya, yb, train, validation, alpha,
                None if rank == 0 else rank, args.seed)
            record = {"alpha": alpha, "rank": None if rank == 0 else rank,
                      "validation": summary, "orientations": detail}
            candidates_report.append(record)
            print(json.dumps({"model": [alpha, rank], **summary}), flush=True)
    # Select by target-specific direction, then retrieval, only on validation targets.
    selected = max(candidates_report,
                   key=lambda z: (z["validation"]["target_centered_C"],
                                  z["validation"]["target_centered_PDS"]))
    train_validation = train | validation
    rank = selected["rank"]
    test_summary, test_detail, ridge_predictions = paired_fit_eval(
        xa, xb, ya, yb, train_validation, test, selected["alpha"], rank, args.seed + 10)

    song_a, song_b, mapped = source_transfer(
        xa, xb, input_genes, genes, output_cols,
        nadig.control_proportions(np.arange(len(genes))))
    song_baseline = average_metrics(metrics(song_b[test], yb[test]),
                                    metrics(song_a[test], ya[test]))

    incumbent, covered, source_coverage = incumbent_transfer(targets.tolist(), genes,
                                                              output_cols, nadig)
    covered_test = test & covered
    # Keep the baseline on the same paired-half evaluation as the decoder and
    # direct Song arms; averaging truth halves first would unfairly denoise it.
    incumbent_test = average_metrics(metrics(incumbent[covered_test], ya[covered_test]),
                                     metrics(incumbent[covered_test], yb[covered_test]))

    zero = {"C": 0.0, "PDS": 0.5, "target_centered_C": 0.0,
            "target_centered_PDS": 0.5, "pred_rms": 0.0,
            "truth_rms": float(np.sqrt(np.mean((.5 * (ya[test] + yb[test])) ** 2)))}
    report = {
        "design": {
            "target_split": "sha256(target) mod 10: 0-5 train, 6-7 validation, 8-9 test",
            "challenge_targets_in_any_split": int(sum(t in panel for t in targets)),
            "input": "exact Supplementary Table 2 primer genes mapped to challenge axis",
            "tier2_used": False,
            "tier2_reason": "pilot Tier2 mask used correlation between both Song halves",
            "output_exclusions": "all 300 challenge genes and all eligible evaluation target genes",
            "orientations": ["Song A -> Nadig A fit; Song B -> Nadig B eval",
                             "Song B -> Nadig B fit; Song A -> Nadig A eval"],
            "nadig_halves": "atlas cell halves (not proven guide-disjoint)",
            "song_halves": "guide-parity and channel-parity disjoint",
        },
        "counts": {
            "candidates_before_cell_qc": len(candidates),
            "eligible": len(targets), "train": int(train.sum()),
            "validation": int(validation.sum()), "test": int(test.sum()),
            "input_primer_genes": len(input_genes), "output_genes": len(output_cols),
            "song_test_cells_a_q": np.quantile(song_cells[0, test], [.1, .5, .9]).tolist(),
            "song_test_cells_b_q": np.quantile(song_cells[1, test], [.1, .5, .9]).tolist(),
        },
        "selection": {"selected_alpha": selected["alpha"], "selected_rank": selected["rank"],
                      "validation": selected["validation"]},
        "test": {
            "zero": zero,
            "song_primer_source_transfer": {**song_baseline, "mapped_genes": mapped},
            "production_public_source_fusion": {**incumbent_test,
                                                 "targets": int(covered_test.sum()),
                                                 "source_coverage": source_coverage},
            "selected_decoder": test_summary,
            "selected_decoder_orientations": test_detail,
        },
        "all_validation_candidates": candidates_report,
        "identities": {
            "song": file_identity(args.song / "complete.json"),
            "nadig": file_identity(DATA / "atlas/nadig_jurkat/complete.json"),
            "challenge_panel": file_identity(DATA / "challenge2026/pert_counts.csv"),
            "code": file_identity(__file__),
        },
        "seconds": round(time.time() - started, 3),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    atomic_json(args.out, report)
    print(json.dumps(report, indent=2, sort_keys=True), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--song", type=Path,
                   default=DATA / "atlas/song_jurkat_alltargets/b4c87cb20859")
    p.add_argument("--out", type=Path,
                   default=DATA / "campaign/20261004/song_nadig_decoder/report.json")
    p.add_argument("--min-song-half", type=int, default=5)
    p.add_argument("--min-nadig-half", type=int, default=10)
    p.add_argument("--prior-cells", type=float, default=5.0)
    p.add_argument("--alphas", type=float, nargs="+", default=[10, 100, 1000, 10000])
    p.add_argument("--ranks", type=int, nargs="+", default=[0, 8, 16, 32, 64, 128],
                   help="0 is ordinary multi-output ridge")
    p.add_argument("--seed", type=int, default=249595)
    main(p.parse_args())
