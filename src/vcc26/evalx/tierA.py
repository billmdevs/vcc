"""Tier-A exact scorer: drive cell-eval2's competition flow via its CLI.

Flow (identical to how the platform scores):
  1. baseline arm     : cell-eval2 baseline  -> the 0-end of every scale
  2. real bundle      : cell-eval2 prep-real-bundle -> both scale ends + manifest
  3. user run         : cell-eval2 run       -> aggregate metrics for a prediction
  4. scaled score     : cell-eval2 score     -> the six scaled metrics + overall

We shell out rather than import so results carry the same code path, caching and
validation as official scoring. All heavy outputs live under a workdir (not git).
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import csv
import json
import math
import time
from importlib.metadata import version
from vcc26.provenance import cache_valid, complete, file_identity
import subprocess
import sys
from pathlib import Path

VCC_PRESET = "vcc2026"
SIX = [
    "pds_cosine",
    "expr_mse_unbiased_capped_norm",
    "de_wilcoxon_lfc_nmae",
    "de_wilcoxon_direction_fidelity_yield_raw",
    "de_wilcoxon_direction_reach_raw",
    "de_wilcoxon_sig_jaccard",
]
SHORT = {
    "pds_cosine": "pds",
    "expr_mse_unbiased_capped_norm": "mse",
    "de_wilcoxon_lfc_nmae": "nmae",
    "de_wilcoxon_direction_fidelity_yield_raw": "fid",
    "de_wilcoxon_direction_reach_raw": "reach",
    "de_wilcoxon_sig_jaccard": "jac",
}


def _cli() -> str:
    exe = Path(sys.executable).parent / "cell-eval2"
    return str(exe) if exe.exists() else "cell-eval2"


# 10-31: the scorer runs on the GPU (cupy, ~6 GB per run); concurrent campaign jobs ran it out of memory. Every scorer
# subprocess takes this machine-wide lock first, so runs queue instead of failing. Results are unchanged (timing only).
GPU_SCORE_LOCK = DATA_ROOT / ".gpu_score.lock"


def _run(args: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    import fcntl
    with open(GPU_SCORE_LOCK, "w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return _run_locked(args, cwd)


def _run_locked(args: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
    started = time.time()
    print(f"[scorer] {args[0]} started", flush=True)
    if "-o" in args:
        output = Path(args[args.index("-o") + 1])
        # Bundle creation atomically replaces its output directory, so logs must
        # live outside that directory to survive a successful --force rebuild.
        logdir = output.parent / "_logs"
        logdir.mkdir(parents=True, exist_ok=True)
        logpath = logdir / f"{output.name}-{args[0]}.log"
        with logpath.open("w") as log:
            raw = subprocess.run([_cli(), *args], stdout=log, stderr=subprocess.STDOUT, text=True, cwd=cwd)
        tail = logpath.read_text()[-6000:]
        proc = subprocess.CompletedProcess(raw.args, raw.returncode, tail, "")
    else:
        proc = subprocess.run([_cli(), *args], capture_output=True, text=True, cwd=cwd)
    print(f"[scorer] {args[0]} completed rc={proc.returncode} in {time.time()-started:.0f}s", flush=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"cell-eval2 {args[0]} failed rc={proc.returncode}\n"
            f"stdout:\n{proc.stdout[-4000:]}\nstderr:\n{proc.stderr[-4000:]}"
        )
    return proc


def _common(pert_col: str, control: str) -> list[str]:
    return ["--preset", VCC_PRESET, "--pert-col", pert_col, "--control", control]


def build_bundle(
    real_h5ad: str | Path,
    workdir: str | Path,
    *,
    pert_col: str = "target_gene",
    control: str = "non-targeting",
    bundle_id: str | None = None,
    force: bool = False,
    cache_real: str | Path | None = None,
    baseline_emit: str = "tile",
) -> Path:
    """Build competition-style mean-response anchors, preserving older comparators.

    The official published baseline assigns identical mean-response cells. The
    generic helper defaults to dispersed emission, which produces different
    metric weights and must be requested explicitly for diagnostic comparisons.
    """
    if baseline_emit not in {"tile", "dispersed"}:
        raise ValueError(baseline_emit)
    workdir = Path(workdir) / ("baseline_" + baseline_emit)
    workdir.mkdir(parents=True, exist_ok=True)
    baseline_dir = workdir / "baseline"
    baseline_arm = workdir / "baseline_arm.h5ad"
    bundle_dir = workdir / "bundle"

    identity = {"real": file_identity(real_h5ad), "preset": VCC_PRESET,
                "pert_col": pert_col, "control": control, "version": version("cell-eval2"),
                "wrapper": file_identity(__file__)["sha256"], "baseline_emit": baseline_emit}
    common = _common(pert_col, control)
    if cache_real:
        common += ["--cache-real", str(cache_real)]
    marker = bundle_dir / "vcc26_complete.json"
    if not force and cache_valid(marker, identity):
        return bundle_dir
    # No filename-only reuse: an incomplete or mismatched bundle is rebuilt.
    _run(["baseline", "-ar", str(real_h5ad), "-o", str(baseline_dir),
          "--save-pred", str(baseline_arm), "--emit", baseline_emit] + common)
    args = ["prep-real-bundle", "--real", str(real_h5ad), "--baseline", str(baseline_arm),
            "-o", str(bundle_dir), "--force"] + common
    if bundle_id:
        args += ["--id", bundle_id]
    _run(args)
    outputs = [x for x in bundle_dir.iterdir() if x.is_file() and x.name != marker.name and x.suffix != ".log"]
    complete(marker, identity, outputs)
    return bundle_dir


def run_pred(
    pred_h5ad: str | Path,
    real_h5ad: str | Path,
    outdir: str | Path,
    *,
    pert_col: str = "target_gene",
    control: str = "non-targeting",
    cache_real: str | Path | None = None,
    write_degenes: bool = False,
) -> Path:
    """Score a prediction against the reference; returns the run outdir."""
    outdir = Path(outdir)
    args = ["run", "-ap", str(pred_h5ad), "-ar", str(real_h5ad), "-o", str(outdir)] + _common(pert_col, control)
    if cache_real:
        args += ["--cache-real", str(cache_real)]
    if write_degenes:
        args += ["--write-degenes"]
    _run(args)
    return outdir


def scale_scores(run_dir: str | Path, bundle_dir: str | Path, out_csv: str | Path) -> dict:
    """Place a run's aggregates on the bundle's competition scale."""
    run_dir, out_csv = Path(run_dir), Path(out_csv)
    agg = run_dir / "agg_results.csv"
    if not agg.exists():
        cands = sorted(run_dir.glob("*agg*.csv"))
        if not cands:
            raise FileNotFoundError(f"no aggregate csv under {run_dir}")
        agg = cands[0]
    _run(
        [
            "score",
            "--user-agg", str(agg),
            "--real-bundle", str(bundle_dir),
            "-o", str(out_csv),
        ]
    )
    return parse_scaled(out_csv)


def parse_scaled(out_csv: str | Path) -> dict:
    """Parse the score CSV into {metric_short: scaled, ..., overall}.

    Column `from_replicate` is the competition scale: 0 = context-mean baseline,
    1 = split-half replicate. The `avg_score` row is the Overall (mean of the six).
    """
    rows = list(csv.DictReader(open(out_csv)))
    result: dict[str, float] = {}
    for r in rows:
        name = r.get("metric", "")
        raw = r.get("from_replicate", "")
        if raw in ("", None):
            continue
        try:
            val = float(raw)
        except ValueError:
            continue
        if name in SHORT:
            result[SHORT[name]] = val
        elif name == "avg_score":
            result["overall"] = val
    expected = set(SHORT.values()) | {"overall"}
    if set(result) != expected or not all(math.isfinite(x) for x in result.values()):
        raise ValueError(f"Incomplete or nonfinite official score: {result}")
    if abs(result["overall"] - sum(result[k] for k in SHORT.values()) / 6) > 1e-6:
        raise ValueError("Overall does not equal the mean of all six scaled metrics")
    return result


def score_prediction(
    pred_h5ad: str | Path,
    real_h5ad: str | Path,
    workdir: str | Path,
    *,
    pert_col: str = "target_gene",
    control: str = "non-targeting",
    tag: str = "run",
) -> dict:
    """One-call convenience: ensure bundle, run, scale. Returns scaled dict."""
    workdir = Path(workdir)
    bundle = build_bundle(real_h5ad, workdir, pert_col=pert_col, control=control)
    run_dir = run_pred(
        pred_h5ad, real_h5ad, workdir / f"run_{tag}", pert_col=pert_col, control=control
    )
    return scale_scores(run_dir, bundle, workdir / f"score_{tag}.csv")
