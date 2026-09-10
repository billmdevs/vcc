"""Construct held-out-batch fixtures; prediction sees only visible controls."""
from __future__ import annotations
import gc
import json
from pathlib import Path
import anndata as ad
import numpy as np
import scipy.sparse as sp
from vcc26.provenance import atomic_json, cache_valid, complete, digest, file_identity, stable_seed


def split_rows(obs, *, pert_col="target_gene", control="non-targeting", batch_col="batch", seed=20260909):
    labels = obs[pert_col].astype(str).to_numpy()
    ctrl = labels == control
    if ctrl.sum() < 4:
        raise ValueError("At least four measured controls are required")
    if not obs.index.is_unique:
        raise ValueError("Source cell identifiers must be unique")
    if batch_col in obs and obs.loc[ctrl, batch_col].nunique() >= 2:
        if obs[batch_col].isna().any():
            raise ValueError("Missing batch labels cannot define held-out batches")
        batch = obs[batch_col].astype(str).to_numpy()
        groups = sorted(set(batch[ctrl]))
        rng = np.random.default_rng(seed)
        rng.shuffle(groups)
        input_groups = groups[:len(groups)//2]
        eval_groups = groups[len(groups)//2:]
        visible = np.flatnonzero(ctrl & np.isin(batch, input_groups))
        evaluate = np.flatnonzero(np.isin(batch, eval_groups))
        split = {"mode": "held_out_batch", "batch_column": batch_col,
                 "visible_batches": input_groups, "evaluation_batches": eval_groups}
    else:
        controls = np.flatnonzero(ctrl)
        controls = np.random.default_rng(seed).permutation(controls)
        visible = np.sort(controls[:len(controls)//2])
        evaluate = np.sort(np.concatenate([np.flatnonzero(~ctrl), controls[len(controls)//2:]]))
        split = {"mode": "disjoint_control_cells", "limitation": "No usable independent batch labels"}
    if set(visible) & set(evaluate):
        raise AssertionError("Visible controls overlap evaluation data")
    return visible, evaluate, split


def _take(a, rows, pert_col):
    b = a[np.sort(rows)].to_memory()
    x = sp.csr_matrix(b.X)
    if not np.isfinite(x.data).all() or (x.data < 0).any() or not np.equal(x.data, np.floor(x.data)).all():
        raise ValueError("Fixture source must contain raw, finite, nonnegative integer counts")
    b.X = x.astype(np.int32)
    b.obs["target_gene"] = b.obs[pert_col].astype("category")
    return b


def create_fixture(source: str | Path, work: str | Path, context: str, *, pert_col="target_gene",
                   batch_col="batch", seed=20260909, cells_per_target=400,
                   max_controls=18400, max_targets=0, target_depth=20000) -> Path:
    identity = {"source": file_identity(source), "context": context, "pert_col": pert_col,
                "batch_col": batch_col, "seed": seed, "cells_per_target": cells_per_target,
                "max_controls": max_controls, "max_targets": max_targets, "target_depth": target_depth,
                "implementation": file_identity(__file__)["sha256"]}
    root = Path(work) / "fixtures" / (context + "-" + digest(identity)[:16])
    root.mkdir(parents=True, exist_ok=True)
    marker = root / "complete.json"
    if cache_valid(marker, identity):
        return root
    print(f"[{context}] preparing independent fixture", flush=True)
    a = ad.read_h5ad(source, backed="r")
    try:
        visible_rows, eval_rows, split = split_rows(a.obs, pert_col=pert_col, batch_col=batch_col, seed=seed)
        labels = a.obs[pert_col].astype(str).to_numpy()
        groups, counts = np.unique(labels[eval_rows], return_counts=True)
        targets = sorted(g for g, n in zip(groups, counts) if g != "non-targeting" and n >= cells_per_target)
        targets = [g for g in targets if g in a.var_names]
        if max_targets and len(targets) > max_targets:
            targets = sorted(sorted(targets, key=lambda g: stable_seed(seed, context, "panel", g))[:max_targets])
        if len(targets) < 3:
            raise ValueError(f"Only {len(targets)} eligible targets with genuine {cells_per_target}-cell reference")
        def sample(rows, n, role):
            if len(rows) <= n:
                return np.sort(rows)
            return np.sort(np.random.default_rng(stable_seed(seed, context, role)).choice(rows, n, replace=False))
        visible_rows = sample(visible_rows, max_controls, "visible")
        real_rows = [sample(eval_rows[labels[eval_rows] == "non-targeting"], max_controls, "score-control")]
        for target in targets:
            real_rows.append(sample(eval_rows[labels[eval_rows] == target], cells_per_target, target))
        real_rows = np.sort(np.concatenate(real_rows))
        visible = _take(a, visible_rows, pert_col)
        real = _take(a, real_rows, pert_col)
        if set(visible.obs_names) & set(real.obs_names):
            raise AssertionError("Fixture cell overlap")
        depth = np.asarray(visible.X.sum(axis=1)).ravel()
        if np.any(depth <= 0):
            raise ValueError("Empty visible-control cells")
        thinning = min(1.0, target_depth / float(np.median(depth)))
        for role, data in [("visible", visible), ("evaluation", real)]:
            rng = np.random.default_rng(stable_seed(seed, context, "thin", role))
            data.X.data = rng.binomial(data.X.data, thinning).astype(np.int32)
            data.X.eliminate_zeros()
            data.obs["context"] = context
            tmp = root / (role + ".partial.h5ad")
            data.write_h5ad(tmp)
            tmp.replace(root / (role + ".h5ad"))
        manifest = {"identity": identity, "split": split, "context": context, "targets": targets,
                    "n_visible_controls": len(visible), "n_scoring_controls": int((real.obs.target_gene.astype(str)=="non-targeting").sum()),
                    "n_targets": len(targets), "n_genes": a.n_vars,
                    "cells_per_target": cells_per_target, "thinning_from_visible_only": thinning,
                    "visible_median_umi": float(np.median(np.asarray(visible.X.sum(axis=1)))),
                    "evaluation_median_umi": float(np.median(np.asarray(real.X.sum(axis=1)))),
                    "source_target_counts_in_evaluation_batches": dict(zip(groups.tolist(), counts.tolist())),
                    "visible_cell_ids_sha256": digest(visible.obs_names.tolist()),
                    "evaluation_cell_ids_sha256": digest(real.obs_names.tolist()),
                    "control_overlap": 0}
        atomic_json(root / "manifest.json", manifest)
        complete(marker, identity, [root/"visible.h5ad", root/"evaluation.h5ad", root/"manifest.json"])
        print(f"[{context}] {len(targets)} targets; controls {len(visible)} visible / {manifest['n_scoring_controls']} scoring; {split['mode']}", flush=True)
    finally:
        a.file.close()
    del visible, real
    gc.collect()
    return root
