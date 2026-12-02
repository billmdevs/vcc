"""Compare source subsets/common-mode fractions in pooled LOSO effect space.

Every truth cell-line family is excluded from the predictors.  The incumbent
direction is the same held-out HybridPredictor used by ``blend_heldout.py``;
source deltas receive the production re-expression, split-half shrinkage, and
expression-aware weighting before unit-direction blending.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from vcc26.hybrid import HybridPredictor
from vcc26.pooled_fusion import Source, TS, fuse, load_source, reexpress, se_shrink


DATA = DATA_ROOT
LINE = {
    "viperturb_k562": "K562", "replogle_k562_gwps": "K562",
    "orion_hct116": "HCT116", "orion_hek293t": "HEK293T",
    "kolf2026": "iPSC", "tcell_rest": "T", "tcell_stim8hr": "T",
    "tcell_stim48hr": "T",
}
CORPUS_LINE = {
    "replogle_k562_gwps": "K562", "xatlas_hct116": "HCT116",
    "xatlas_hek293t": "HEK293T",
}
ARMS = {
    "production": {
        "replogle_k562_gwps": 1, "viperturb_k562": 1,
        "orion_hct116": 2, "orion_hek293t": 2, "kolf2026": 0.5,
        "tcell_rest": 1, "tcell_stim8hr": 1, "tcell_stim48hr": 1,
    },
    "equal_all": {name: 1 for name in LINE},
    "strong3": {
        "replogle_k562_gwps": 1, "orion_hct116": 1,
        "orion_hek293t": 1,
    },
    "strong4": {
        "replogle_k562_gwps": 1, "viperturb_k562": 1,
        "orion_hct116": 1, "orion_hek293t": 1,
    },
    "gwps4": {
        "replogle_k562_gwps": 4, "viperturb_k562": 1,
        "orion_hct116": 2, "orion_hek293t": 2, "kolf2026": 0.5,
        "tcell_rest": 1, "tcell_stim8hr": 1, "tcell_stim48hr": 1,
    },
    "orion": {"orion_hct116": 1, "orion_hek293t": 1},
    "no_t_no_ipsc": {
        "replogle_k562_gwps": 1, "viperturb_k562": 1,
        "orion_hct116": 2, "orion_hek293t": 2,
    },
}


def pds(pred: np.ndarray, truth: np.ndarray) -> float:
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    tn = truth / np.maximum(np.linalg.norm(truth, axis=1, keepdims=True), 1e-12)
    sim = pn @ tn.T
    diag = np.diag(sim)[:, None]
    rank = (sim > diag).sum(1) + ((sim == diag).sum(1) - 1) / 2
    return float(np.mean(1 - rank / (len(pred) - 1)))


def interpolate(centered: Source, raw: Source, fraction: float) -> Source:
    out = Source(**{key: getattr(centered, key) for key in centered.__dataclass_fields__})
    for attr in ("d", "da", "db"):
        value = ((1 - fraction) * getattr(centered, attr).astype(np.float64)
                 + fraction * getattr(raw, attr).astype(np.float64))
        setattr(out, attr, value.astype(np.float32))
    return out


def incumbent(truth: Source, line: str, targets: np.ndarray) -> np.ndarray:
    config = json.loads((DATA / "submissions/20260929_cap_grade/effects/config.json").read_text())
    config = config.get("identity", {}).get("config", config)
    config = dict(config)
    config["corpora"] = [name for name in config.get(
        "corpora", ["replogle_k562_gwps", "xatlas_hct116"]
    ) if CORPUS_LINE.get(name) != line]
    if line == "T":
        config["mix"] = 0.0
    lfc = HybridPredictor(config).predict(list(targets), truth.control)
    lfc = np.clip(lfc * float(config.get("scale", 1.0)),
                  -float(config.get("trans_cap", 8.0)),
                  float(config.get("trans_cap", 8.0)))
    q = truth.control[None, :] * np.exp2(lfc)
    q /= q.sum(axis=1, keepdims=True)
    base = np.log1p(TS * truth.control)
    return np.log1p(TS * q) - base[None, :]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truths", default="orion_hct116,orion_hek293t,viperturb_k562,tcell_rest,kolf2026")
    parser.add_argument("--common", default="0,0.25,0.5,0.75,1")
    parser.add_argument("--lams", default="0.2,0.35,0.5,0.65,0.8,1")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    common_grid = [float(value) for value in args.common.split(",")]
    lams = [float(value) for value in args.lams.split(",")]
    panel = pd.read_csv(DATA / "challenge2026/pert_counts.csv").target_gene.astype(str).to_numpy()
    genes = pd.read_csv(DATA / "challenge2026/gene_names.csv").iloc[:, 0].astype(str).to_numpy()
    panel_mask = np.isin(genes, panel)
    records = []

    for truth_name in args.truths.split(","):
        truth = load_source(truth_name, panel, genes, center=False)
        line = LINE[truth_name]
        truth_targets = panel[truth.rows]
        inc = incumbent(truth, line, truth_targets)
        keep = truth.measured & ~panel_mask
        ta, tb = truth.da[:, keep].astype(np.float64), truth.db[:, keep].astype(np.float64)
        target_truth = 0.5 * (ta + tb)
        true_energy = float((ta * tb).sum())
        raw = {}
        centered = {}
        allowed_names = [name for name in LINE if LINE[name] != line]
        for name in allowed_names:
            raw[name] = load_source(name, panel, genes, center=False)
            centered[name] = load_source(name, panel, genes, center=True)
        base = np.log1p(TS * truth.control)
        for fraction in common_grid:
            prepared = {}
            for name in allowed_names:
                source = interpolate(centered[name], raw[name], fraction)
                source = reexpress(source, truth.control, "sens")
                prepared[name] = se_shrink(source, 1.5)
            for arm, configured in ARMS.items():
                weights = {name: weight for name, weight in configured.items()
                           if name in prepared}
                if not weights:
                    continue
                fused, _ = fuse([prepared[name] for name in weights], weights,
                                len(panel), len(genes), expr_gamma=1.0)
                effect = np.maximum(base[None, :] + fused[truth.rows], 0.0) - base[None, :]
                I, F = inc[:, keep], effect[:, keep]
                n_i = np.linalg.norm(I, axis=1, keepdims=True)
                n_f = np.linalg.norm(F, axis=1, keepdims=True)
                covered = n_f[:, 0] > 0
                for lam in lams:
                    unit = ((1 - lam) * I / np.maximum(n_i, 1e-12)
                            + lam * F / np.maximum(n_f, 1e-12))
                    unit /= np.maximum(np.linalg.norm(unit, axis=1, keepdims=True), 1e-12)
                    amplitude = np.where(covered[:, None], n_f, n_i)
                    prediction = unit * amplitude
                    numerator = float((prediction * target_truth).sum())
                    denom = np.sqrt(max(float((prediction * prediction).sum()) * true_energy, 1e-30))
                    record = {
                        "truth": truth_name, "line": line, "n": len(truth.rows),
                        "common": fraction, "arm": arm, "lam": lam,
                        "C": numerator / denom if true_energy > 0 else None,
                        "pds": pds(prediction, target_truth),
                        "covered": int(covered.sum()),
                    }
                    records.append(record)
                    print(json.dumps(record), flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(records, indent=1) + "\n")


if __name__ == "__main__":
    main()
