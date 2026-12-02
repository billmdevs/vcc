"""Dress rehearsal: predict H1-2025 zero-shot from other contexts' signatures.

LOCO discipline: H1's own signatures are NEVER read; only its NT controls (the same
information we get for challenge contexts) plus K562/RPE1(/GWPS) reference signatures.

Memory-disciplined: one candidate at a time (generate -> write -> free -> score), int32
counts, unbuffered prints. Reuses an existing pred_<tag>.h5ad unless --force.

Run: uv run python scripts/eval/rehearsal_h1.py --tags zero,v0
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
import gc
import time
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

from vcc26.backbone.v0 import v0_lfc_for_target
from vcc26.engine.generate import assemble_prediction, generate_cells
from vcc26.evalx.tierA import build_bundle, run_pred, scale_scores

H1 = str(DATA_ROOT / "raw/vcc2025/adata_Training.h5ad")
WORK = (DATA_ROOT / "loco/h1_2025")  # overridable via --real/--work


def log(*a):
    print(*a, flush=True)


def build_candidate(tag, targets, ctrl_csr, gene_names, ctrl_cpm, corpora, n_cells, seed, shrink=0.7, max_genes=3000):
    rng = np.random.default_rng(seed)
    frontier_m = None
    if tag.startswith("v1"):
        from vcc26.backbone.v1 import v1_lfc_for_target
        from vcc26.engine.frontier import estimate_frontier, frontier_fn

        t_f = time.time()
        centers, front = estimate_frontier(ctrl_csr, n_cells=n_cells, rng=np.random.default_rng(7))
        frontier_m = frontier_fn(centers, front)
        log(f"  [{tag}] frontier ({time.time()-t_f:.0f}s): " +
            ", ".join(f"cpm~{10**c:.0f}:{f}" for c, f in zip(centers, front)))
    blocks = {}
    covered = 0
    t1 = time.time()
    for k, tgt in enumerate(targets):
        if tag == "zero":
            lfc = np.zeros(gene_names.shape[0])
        elif tag.startswith("v1"):
            lfc, _info = v1_lfc_for_target(tgt, corpora, gene_names, ctrl_cpm, frontier_m)
            covered += int(np.any(lfc != 0))
        else:
            lfc = v0_lfc_for_target(tgt, corpora, gene_names, ctrl_cpm, shrink=shrink, max_genes=max_genes)
            covered += int(np.any(lfc != 0))
        blocks[tgt] = generate_cells(ctrl_csr, lfc, n_cells=n_cells, rng=rng)
        if (k + 1) % 50 == 0:
            log(f"  [{tag}] {k+1}/{len(targets)} ({time.time()-t1:.0f}s)")
    if tag != "zero":
        log(f"  [{tag}] coverage: {covered}/{len(targets)} targets with transferred signal")
    # Local-scoring bridge (spec §7): the platform concatenates the held-out real controls
    # onto uploaded predictions; mirror that here so validate_pair sees the control group.
    # (control_source=real means metrics read the real side's controls regardless.)
    blocks = dict(blocks)
    blocks["non-targeting"] = ctrl_csr
    pred = assemble_prediction(blocks, gene_names)
    return pred


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--corpora", default="replogle_k562_essential,replogle_rpe1")
    p.add_argument("--tags", default="zero,v0")
    p.add_argument("--n-cells", type=int, default=400)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--force", action="store_true")
    p.add_argument("--shrink", type=float, default=0.7)
    p.add_argument("--max-genes", type=int, default=3000)
    p.add_argument("--real", default=H1)
    p.add_argument("--work", default=str(WORK))
    p.add_argument("--legacy-shared-controls", action="store_true", help="Explicitly reproduce historical, biased diagnostics only")
    a = p.parse_args()
    if not a.legacy_shared_controls:
        p.error("This historical rehearsal reuses evaluation controls. Run `vcc26 campaign` for disjoint-batch, content-addressed evaluation. Historical reproduction requires --legacy-shared-controls.")
    log("WARNING: historical shared-control diagnostic; not valid for candidate promotion")
    corpora = a.corpora.split(",")
    tags = a.tags.split(",")

    t0 = time.time()
    real_path, work = a.real, Path(a.work)
    adata = ad.read_h5ad(real_path)
    labels = adata.obs["target_gene"].astype(str)
    targets = sorted(set(labels) - {"non-targeting"})
    ctrl = adata[(labels == "non-targeting").to_numpy()]
    ctrl_csr = sp.csr_matrix(ctrl.X).astype(np.int32)
    gene_names = adata.var_names.to_numpy().astype(str)
    rs = np.asarray(ctrl_csr.sum(axis=1, dtype=np.int64)).ravel()
    ctrl_cpm = np.asarray(ctrl_csr.multiply(1e6 / rs[:, None]).mean(axis=0)).ravel()
    del adata, ctrl
    gc.collect()
    log(f"H1: {len(targets)} targets, {ctrl_csr.shape[0]} NT cells ({time.time()-t0:.0f}s)")

    bundle = build_bundle(real_path, work, bundle_id=work.name)
    results = {}
    for tag in tags:
        f = work / f"pred_{tag}.h5ad"
        if a.force or not f.exists():
            pred = build_candidate(
                tag, targets, ctrl_csr, gene_names, ctrl_cpm, corpora, a.n_cells, a.seed,
                shrink=a.shrink, max_genes=a.max_genes,
            )
            pred.write_h5ad(f)
            del pred
            gc.collect()
            log(f"  [{tag}] wrote {f.name}")
        else:
            log(f"  [{tag}] reusing existing {f.name}")
        run_dir = run_pred(f, real_path, work / f"run_{tag}")
        res = scale_scores(run_dir, bundle, work / f"score_{tag}.csv")
        results[tag] = res
        log(f"[{tag}] scaled: {({k: round(v, 4) for k, v in res.items()})}")
        gc.collect()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
