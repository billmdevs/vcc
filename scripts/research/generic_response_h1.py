"""Build and audit context-wide response candidates on the public H1 fixture.

This is deliberately separate from the production/final pipeline.  It answers one
question: can a generic response learned without the H1 fixture's 97 scored targets
improve the existing per-cell head when it is added softly rather than replacing
target-specific signs (the failure mode of S7)?

Outputs:
  * ``report.json``: source similarities and official-table sign diagnostics;
  * ``generics.npz``: every predicted generic on the H1 gene axis;
  * ``effects/*.npz``: immutable H1 effect arms for ``emission_probe.py``.

The ``oracle_disjoint`` vector uses the 203 public VCC-2025 H1 targets outside the
97-target fixture.  It is an upper-bound diagnostic only and is labelled accordingly.
All promotable candidates use other studies or control cells only.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import glob
import json

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

from vcc26.pooled_fusion import ATLAS, SPACE, load_source


DATA = DATA_ROOT
CHALLENGE_AXIS = DATA / "challenge2026/gene_names.csv"
FIXTURE = DATA / "campaign/20260909/fixtures/H1-8b792aeda4504351"
BASE_EFFECTS = DATA / "campaign/20261006/l1opt_h1/se2cpca_l1opt.npz"
DE_GLOB = DATA / "campaign/20261006/cclamp_h1/arms/x20_a12-*/score/de_real.parquet"

TRAIN_SOURCES = (
    "replogle_k562_gwps",
    "viperturb_k562",
    "orion_hct116",
    "orion_hek293t",
    "kolf2026",
    "tcell_rest",
    "tcell_stim8hr",
    "tcell_stim48hr",
    "nadig_jurkat",
    "nadig_hepg2",
    "replogle_rpe1",
    "telohaec_schnitzler",
    "whitehead_h1",
)


def control_share(x) -> np.ndarray:
    total = np.asarray(sp.csr_matrix(x).sum(axis=0)).ravel().astype(np.float64)
    return total / total.sum()


def to_fixture_axis(v: np.ndarray, challenge_genes: np.ndarray, fixture_genes: np.ndarray) -> np.ndarray:
    pos = {g: i for i, g in enumerate(challenge_genes)}
    out = np.zeros(len(fixture_genes), dtype=np.float64)
    src = np.array([pos.get(g, -1) for g in fixture_genes], dtype=np.int64)
    keep = src >= 0
    out[keep] = v[src[keep]]
    return out


def corr(a: np.ndarray, b: np.ndarray, mask: np.ndarray) -> float:
    x, y = a[mask], b[mask]
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return 0.0
    return float(np.corrcoef(x, y)[0, 1])


def disjoint_h1_common(panel: set[str], genes: np.ndarray, *, eps_cpm: float = 5.0,
                       prior: float = 1e5, chunk: int = 256) -> np.ndarray:
    """Mean H1 response from public targets outside the scored H1 fixture."""
    root = ATLAS / "vcc2025_h1_full"
    sums = np.load(root / "sums.npy", mmap_mode="r")
    table = pd.read_csv(root / "targets.csv")
    names = table.target.astype(str).to_numpy()
    cells = (table.cells_a + table.cells_b).to_numpy()
    umis = (table.umi_a + table.umi_b).to_numpy(dtype=np.float64)
    measured = np.load(root / "measured.npy").astype(bool)
    nt = np.flatnonzero(names == "non-targeting")
    if len(nt) != 1:
        raise ValueError("vcc2025_h1_full: expected one non-targeting row")
    control = np.asarray(sums[0, nt[0]], dtype=np.float64) + np.asarray(sums[1, nt[0]], dtype=np.float64)
    control /= control.sum()
    idx = np.flatnonzero((cells >= 20) & (names != "non-targeting") & ~np.isin(names, list(panel)))
    total = np.zeros(len(genes), dtype=np.float64)
    eps = eps_cpm * 1e-6
    for start in range(0, len(idx), chunk):
        rows = idx[start:start + chunk]
        both = np.asarray(sums[0, rows], dtype=np.float64) + np.asarray(sums[1, rows], dtype=np.float64)
        q = (both + prior * control[None, :]) / (umis[rows, None] + prior)
        total += np.log2((q + eps) / (control[None, :] + eps)).sum(axis=0)
    out = total / max(len(idx), 1)
    out[~measured] = 0.0
    return out


def gene_regressions(x: np.ndarray, y: np.ndarray, xt: np.ndarray, measured: np.ndarray,
                     ridge_fraction: float) -> tuple[np.ndarray, np.ndarray, float]:
    """Gene fixed effects plus expression-dependent response slopes.

    ``global`` shares one slope across genes.  ``per_gene`` shrinks each gene's
    slope toward that global slope by ``ridge_fraction`` times its observed
    expression variance.  Missing source genes are excluded entry-by-entry.
    """
    w = measured.astype(np.float64)
    n = np.maximum(w.sum(axis=0), 1.0)
    mx = (w * x).sum(axis=0) / n
    my = (w * y).sum(axis=0) / n
    xc = (x - mx[None, :]) * w
    yc = (y - my[None, :]) * w
    cov = (xc * yc).sum(axis=0)
    var = (xc * xc).sum(axis=0)
    global_beta = float(cov.sum() / max(var.sum(), 1e-12))
    beta = (cov + ridge_fraction * var * global_beta) / np.maximum((1.0 + ridge_fraction) * var, 1e-12)
    beta = np.clip(beta, -2.0, 2.0)
    dx = np.clip(xt - mx, -4.0, 4.0)
    global_pred = my + global_beta * dx
    per_gene = my + beta * dx
    live = measured.any(axis=0)
    return np.where(live, global_pred, 0.0), np.where(live, per_gene, 0.0), global_beta


def de_sign_accuracy(de: pl.DataFrame, targets: np.ndarray, genes: np.ndarray,
                     score: np.ndarray) -> dict[str, float]:
    ti = {t: i for i, t in enumerate(targets)}
    gi = {g: i for i, g in enumerate(genes)}
    frame = de.filter(
        (pl.col("p_adj") < 0.05)
        & (pl.col("feature") != pl.col("target"))
        & pl.col("target").is_in(targets.tolist())
        & pl.col("feature").is_in(genes.tolist())
    ).select("target", "feature", "log2_fold_change")
    t = np.array([ti[v] for v in frame["target"].to_list()], dtype=np.int64)
    g = np.array([gi[v] for v in frame["feature"].to_list()], dtype=np.int64)
    truth = frame["log2_fold_change"].to_numpy()
    pred = score[t, g]
    ok = (pred != 0) & np.isfinite(pred) & np.isfinite(truth)
    by_target = []
    for r in np.unique(t):
        z = ok & (t == r)
        if z.any():
            by_target.append(np.mean(np.sign(pred[z]) == np.sign(truth[z])))
    return {
        "n": int(ok.sum()),
        "micro": float(np.mean(np.sign(pred[ok]) == np.sign(truth[ok]))),
        "macro": float(np.mean(by_target)),
    }


def normalize(v: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(v)
    return v / n if n > 0 else v.copy()


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--lambdas", default="0.05,0.1,0.2,0.35,0.5")
    p.add_argument("--sources", default=",".join(TRAIN_SOURCES))
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    effects_dir = a.out / "effects"
    effects_dir.mkdir(exist_ok=True)

    with np.load(BASE_EFFECTS) as f:
        base = {k: f[k] for k in f.files}
    targets = base["targets"].astype(str)
    genes = base["genes"].astype(str)
    challenge_genes = pd.read_csv(CHALLENGE_AXIS).iloc[:, 0].astype(str).to_numpy()
    visible = ad.read_h5ad(FIXTURE / "visible.h5ad")
    target_control = control_share(visible.X)
    if not np.array_equal(visible.var_names.astype(str), genes):
        raise ValueError("H1 visible-control axis differs from base effects")
    del visible

    old_space = dict(SPACE)
    SPACE.update(kind="ratio", eps_cpm=5.0)
    names = [s for s in a.sources.split(",") if s]
    sources = [load_source(s, targets, challenge_genes, center=True) for s in names]
    SPACE.update(old_space)

    source_generic = {s.name: to_fixture_axis(s.common.astype(np.float64), challenge_genes, genes) for s in sources}
    source_control = {s.name: to_fixture_axis(s.control.astype(np.float64), challenge_genes, genes) for s in sources}
    source_measured = {s.name: to_fixture_axis(s.measured.astype(np.float64), challenge_genes, genes) > 0 for s in sources}
    log_target = np.log1p(1e6 * target_control)
    similarity = {}
    for s in sources:
        m = source_measured[s.name] & (target_control > 0) & (source_control[s.name] > 0)
        similarity[s.name] = corr(log_target, np.log1p(1e6 * source_control[s.name]), m)

    y = np.stack([source_generic[n] for n in names])
    x = np.stack([np.log1p(1e6 * source_control[n]) for n in names])
    measured = np.stack([source_measured[n] for n in names])
    # Similarity weighting stays positive but does not let a small correlation difference dominate.
    sim = np.array([similarity[n] for n in names], dtype=np.float64)
    simw = np.exp(8.0 * (sim - sim.max()))
    simw /= simw.sum()
    sim_generic = np.sum(y * simw[:, None], axis=0)
    robust_generic = np.nanmedian(np.where(measured, y, np.nan), axis=0)
    robust_generic = np.nan_to_num(robust_generic)
    global_reg, gene_reg, global_beta = gene_regressions(x, y, log_target, measured, ridge_fraction=2.0)

    generics = {
        "whitehead_h1": source_generic["whitehead_h1"],
        "kolf2026": source_generic["kolf2026"],
        "similarity_weighted": sim_generic,
        "robust_median": robust_generic,
        "global_expression_regression": global_reg,
        "per_gene_expression_regression": gene_reg,
        "oracle_disjoint": to_fixture_axis(disjoint_h1_common(set(targets), challenge_genes), challenge_genes, genes),
    }
    de_path = sorted(glob.glob(str(DE_GLOB)))[0]
    de = pl.read_parquet(de_path)
    base_call = base.get("call_lfc", base["lfc"]).astype(np.float64)
    report: dict[str, object] = {
        "fixture": str(FIXTURE),
        "base_effects": str(BASE_EFFECTS),
        "de_table": de_path,
        "sources": names,
        "control_similarity": similarity,
        "similarity_weights": dict(zip(names, simw.tolist())),
        "global_expression_slope": global_beta,
        "base_sign": de_sign_accuracy(de, targets, genes, base_call),
        "generics": {},
        "warning": "oracle_disjoint is an H1 upper bound and is not promotable",
    }
    lambdas = [float(v) for v in a.lambdas.split(",") if v]
    for name, generic in generics.items():
        g = normalize(generic)
        generic_rows = np.broadcast_to(g, base_call.shape)
        item: dict[str, object] = {
            "norm": float(np.linalg.norm(generic)),
            "generic_sign": de_sign_accuracy(de, targets, genes, generic_rows),
            "blends": {},
        }
        for lam in lambdas:
            row_norm = np.linalg.norm(base_call, axis=1, keepdims=True)
            call = base_call + lam * row_norm * g[None, :]
            # Direction-only mean arm preserves S5's L1-optimal magnitudes while allowing
            # the softly blended evidence to correct signs and call ordering.
            lfc = np.sign(call) * np.abs(base["lfc"].astype(np.float64))
            tag = f"{name}_l{lam:g}".replace(".", "p")
            np.savez_compressed(effects_dir / f"{tag}.npz", **{
                **{k: v for k, v in base.items() if k not in {"lfc", "call_lfc"}},
                "lfc": lfc,
                "call_lfc": call,
            })
            item["blends"][str(lam)] = de_sign_accuracy(de, targets, genes, call)
        report["generics"][name] = item

    np.savez_compressed(a.out / "generics.npz", targets=targets, genes=genes, **generics)
    (a.out / "report.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1), flush=True)


if __name__ == "__main__":
    main()
