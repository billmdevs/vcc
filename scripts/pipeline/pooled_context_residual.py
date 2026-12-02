"""Isolated GPU experiment: capped context interaction around the E pooled direction.

No generated cells, production effects, delivery queues, or submission artifacts are
created.  Training excludes the 300 validation targets and evaluation leaves the
entire truth cell-line family out of every source and model-fitting array.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pooled_eval import BASE_W, LINE, Truth, agreement, fuse, pds
from vcc26.pooled_context_residual import LowRankContextResidual, capped_update, unit_rows
from vcc26.pooled_fusion import TS, _delta

DATA = DATA_ROOT
ATLAS = DATA / "atlas"
SCREENS = [
    "replogle_k562_gwps", "viperturb_k562", "orion_hct116", "orion_hek293t",
    "kolf2026", "tcell_rest", "tcell_stim8hr", "tcell_stim48hr",
    "replogle_rpe1", "nadig_jurkat", "nadig_hepg2", "vcc2025_h1",
]
FAMILY = {**LINE, "replogle_rpe1": "RPE1", "nadig_jurkat": "JURKAT",
          "nadig_hepg2": "HEPG2"}
WEIGHT = {**BASE_W, "replogle_rpe1": 1.0, "nadig_jurkat": 1.0,
          "nadig_hepg2": 1.0, "vcc2025_h1": 1.0}


class SubsetAtlas:
    """Full-axis-normalized effects read only for a small fixed gene subset."""

    def __init__(self, name: str, cols: np.ndarray, min_cells: int = 50, prior: float = 1e5):
        self.name, self.cols, self.prior = name, np.asarray(cols), prior
        root = ATLAS / name
        self.sums = np.load(root / "sums.npy", mmap_mode="r")
        self.table = pd.read_csv(root / "targets.csv")
        self.names = self.table.target.astype(str).to_numpy()
        self.lookup = {t: i for i, t in enumerate(self.names)}
        self.usable = ((self.table.cells_a + self.table.cells_b).to_numpy() >= min_cells)
        self.usable &= self.names != "non-targeting"
        ntc = int(np.flatnonzero(self.names == "non-targeting")[0])
        full_control = np.asarray(self.sums[0, ntc], np.float64) + np.asarray(self.sums[1, ntc], np.float64)
        self.control = full_control[self.cols] / full_control.sum()
        self.context = np.log1p(TS * self.control).astype(np.float32)
        self.common = self._common()

    @property
    def target_set(self):
        return set(self.names[self.usable])

    def _effect(self, rows: np.ndarray) -> np.ndarray:
        a = np.asarray(self.sums[0, rows][:, self.cols], np.float64)
        b = np.asarray(self.sums[1, rows][:, self.cols], np.float64)
        umi = (self.table.umi_a + self.table.umi_b).to_numpy(np.float64)[rows]
        return _delta(a + b, umi, self.control, self.prior).astype(np.float32)

    def _common(self, chunk: int = 512) -> np.ndarray:
        rows = np.flatnonzero(self.usable)
        total = np.zeros(len(self.cols), np.float64)
        for start in range(0, len(rows), chunk):
            total += self._effect(rows[start:start + chunk]).sum(0)
        return (total / max(len(rows), 1)).astype(np.float32)

    def effects(self, targets: list[str], center: bool) -> tuple[np.ndarray, np.ndarray]:
        out = np.zeros((len(targets), len(self.cols)), np.float32)
        have = np.zeros(len(targets), bool)
        pairs = [(i, self.lookup[t]) for i, t in enumerate(targets)
                 if t in self.lookup and self.usable[self.lookup[t]]]
        if pairs:
            dst = np.array([p[0] for p in pairs]); src = np.array([p[1] for p in pairs])
            out[dst] = self._effect(src) - (self.common if center else 0.0)
            have[dst] = True
        return out, have


def stable_targets(candidates: set[str], limit: int, salt: str) -> list[str]:
    return sorted(candidates, key=lambda t: hashlib.sha256(f"{salt}:{t}".encode()).digest())[:limit]


def training_rows(atlases: dict[str, SubsetAtlas], held_family: str, banned: set[str],
                  max_targets: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[str]]:
    names = [n for n in SCREENS if FAMILY[n] != held_family]
    anchors, residuals, ids, used = [], [], [], []
    controls = np.stack([atlases[n].context for n in names])
    for cid, truth_name in enumerate(names):
        truth = atlases[truth_name]
        sources = [n for n in names if n != truth_name and FAMILY[n] != FAMILY[truth_name]]
        eligible = truth.target_set - banned
        eligible = {t for t in eligible if sum(t in atlases[n].target_set for n in sources) >= 2}
        targets = stable_targets(eligible, max_targets, f"context-residual:{truth_name}")
        if not targets:
            continue
        y, hy = truth.effects(targets, center=False)
        num = np.zeros_like(y); den = np.zeros((len(targets), 1), np.float32)
        for src_name in sources:
            x, hx = atlases[src_name].effects(targets, center=True)
            w = float(WEIGHT[src_name])
            num += w * x
            den += w * hx[:, None]
        x = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
        base = truth.context
        x = np.maximum(base[None, :] + x, 0.0) - base[None, :]
        xu, xn = unit_rows(x); yu, yn = unit_rows(y)
        live = hy & (xn > 0) & (yn > 0)
        anchors.append(xu[live]); residuals.append((yu - xu)[live])
        ids.append(np.full(live.sum(), cid, np.int64)); used.append(f"{truth_name}:{int(live.sum())}")
    return np.vstack(anchors), np.vstack(residuals), controls, np.concatenate(ids), used


def e_anchor(t: Truth, boost: float = 8.0) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    src = t.sources(True)
    fused, _ = fuse(src, BASE_W, len(t.panel), len(t.axis))
    agr = np.nan_to_num(agreement(src, len(t.panel))[t.T.rows], nan=0.0)
    f = np.maximum(t.base[None, :] + fused[t.T.rows], 0.0) - t.base[None, :]
    i = t.inc
    ni, nf = np.linalg.norm(i, axis=1), np.linalg.norm(f, axis=1)
    live = (ni > 0) & (nf > 0)
    u = 0.65 * i / np.maximum(ni, 1e-12)[:, None] + 0.35 * f / np.maximum(nf, 1e-12)[:, None]
    u /= np.maximum(np.linalg.norm(u, axis=1), 1e-12)[:, None]
    amp = nf ** 0.5 * np.clip(agr, 0.02, None) * (1 + 2 * t.ess)
    d = u * amp[:, None]
    m = t.cis & (d < 0)
    d[m] *= boost
    return d[:, t.keep][live].astype(np.float32), live, d[live].astype(np.float32)


def score(pred: np.ndarray, ta: np.ndarray, tb: np.ndarray) -> tuple[float, float]:
    truth = 0.5 * (ta + tb)
    signal = max(float((ta * tb).sum()), 1e-12)
    c = float((pred * truth).sum() / np.sqrt(max(float((pred * pred).sum()) * signal, 1e-12)))
    return c, pds(pred, truth)


def main(args):
    started = time.time()
    import torch
    device = "cuda" if torch.cuda.is_available() else "cpu"
    axis = pd.read_csv(DATA / "challenge2026/gene_names.csv").iloc[:, 0].astype(str).to_numpy()
    panel = set(pd.read_csv(DATA / "challenge2026/pert_counts.csv").target_gene.astype(str))
    measured = np.logical_and.reduce([np.load(ATLAS / n / "measured.npy").astype(bool) for n in SCREENS])
    measured &= ~np.isin(axis, list(panel))
    cols = np.flatnonzero(measured)
    print(f"device={device} shared_genes={len(cols)} screens={len(SCREENS)}", flush=True)
    atlases = {n: SubsetAtlas(n, cols, args.min_cells) for n in SCREENS}
    rows = []
    for truth_name in args.truths.split(","):
        truth_name = truth_name.strip()
        held_family = FAMILY[truth_name]
        x, r, controls, ids, used = training_rows(atlases, held_family, panel, args.max_targets)
        print(f"{truth_name}: train={len(x)} {used}", flush=True)
        model = LowRankContextResidual.fit(x, r, controls, ids, anchor_rank=args.rank,
                                           residual_rank=args.rank, context_rank=args.context_rank,
                                           penalty=args.penalty, members=args.members,
                                           seed=args.seed, device=device)
        truth = Truth(truth_name)
        base, live, base_full = e_anchor(truth)
        ta, tb = truth.ta[live], truth.tb[live]
        eval_cols = measured[truth.keep]
        anchor_input, _ = unit_rows(base_full[:, measured])
        control = atlases[truth_name].context
        residual, snr, ood = model.predict(anchor_input, control, interaction=True, device=device)
        blind, blind_snr, _ = model.predict(anchor_input, control, interaction=False, device=device)
        base_score = score(base, ta, tb)
        for cap in args.caps:
            candidate = base.copy()
            residual_keep = truth.keep[measured]
            candidate[:, eval_cols] = capped_update(base[:, eval_cols], residual[:, residual_keep], cap, snr * ood)
            blind_candidate = base.copy()
            blind_candidate[:, eval_cols] = capped_update(base[:, eval_cols], blind[:, residual_keep], cap, blind_snr)
            cand_score, blind_score = score(candidate, ta, tb), score(blind_candidate, ta, tb)
            rec = {"truth": truth_name, "cap": cap, "targets": int(live.sum()),
                   "train_rows": len(x), "train_contexts": used, "genes": len(cols),
                   "device": device, "ood_gate": ood, "snr_mean": float(snr.mean()),
                   "snr_p10": float(np.quantile(snr, .1)),
                   "baseline": {"C": base_score[0], "pds": base_score[1]},
                   "contextual": {"C": cand_score[0], "pds": cand_score[1]},
                   "blind": {"C": blind_score[0], "pds": blind_score[1]}}
            rows.append(rec)
            print(f"  cap={cap:.2f} ood={ood:.3f} snr={snr.mean():.3f} "
                  f"base={base_score[0]:.4f}/{base_score[1]:.4f} "
                  f"ctx={cand_score[0]:.4f}/{cand_score[1]:.4f} "
                  f"blind={blind_score[0]:.4f}/{blind_score[1]:.4f}", flush=True)
    report = {"status": "complete", "experiment": "pooled-only capped context residual",
              "production_connected": False, "submission": False, "seed": args.seed,
              "rank": args.rank, "context_rank": args.context_rank, "penalty": args.penalty,
              "members": args.members, "max_targets_per_context": args.max_targets,
              "min_cells": args.min_cells, "gene_mask": "intersection of all screens minus validation panel genes",
              "results": rows, "elapsed_seconds": time.time() - started}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, indent=2))
    print(f"wrote {args.out}", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--truths", default="vcc2025_h1,orion_hct116,orion_hek293t,viperturb_k562")
    p.add_argument("--out", type=Path,
                   default=DATA / "campaign/20261004/pooled_context_residual/results.json")
    p.add_argument("--rank", type=int, default=24)
    p.add_argument("--context-rank", type=int, default=4)
    p.add_argument("--penalty", type=float, default=0.1)
    p.add_argument("--members", type=int, default=3)
    p.add_argument("--max-targets", type=int, default=384)
    p.add_argument("--min-cells", type=int, default=50)
    p.add_argument("--caps", type=float, nargs="+", default=(0.05, 0.10, 0.20))
    p.add_argument("--seed", type=int, default=20261004)
    main(p.parse_args())
