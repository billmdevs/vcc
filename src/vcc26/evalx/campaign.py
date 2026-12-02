"""Execute E00/E01 and controlled extensions with durable provenance."""
from __future__ import annotations
from vcc26.paths import DATA_ROOT
import argparse
import csv
import gc
import json
import time
from pathlib import Path
from importlib.metadata import version
import anndata as ad
import numpy as np
import polars as pl
import scipy.sparse as sp
from vcc26.provenance import atomic_json, cache_valid, complete, digest, file_identity, source_identity, stable_seed
from vcc26.evalx.fixtures import create_fixture
from vcc26.evalx.tierA import build_bundle, run_pred, scale_scores
from vcc26.engine.generate import generate_cells, assemble_prediction
from vcc26.engine.calibrated import CalibratedGenerator
from vcc26.backbone.library import TransferLibrary, assert_held_out

DATA = DATA_ROOT
SOURCES = {
    "H1": (DATA/"raw/vcc2025/adata_Training.h5ad", "target_gene"),
    "RPE1": (DATA/"raw/replogle/ReplogleWeissman2022_rpe1.h5ad", "gene"),
    "K562": (DATA/"raw/replogle/ReplogleWeissman2022_K562_gwps.h5ad", "gene"),
}


def implementation_identity():
    root = Path(__file__).resolve().parents[1]
    paths = [root/p for p in ["provenance.py", "backbone/library.py", "engine/generate.py",
             "engine/calibrated.py", "evalx/fixtures.py", "evalx/tierA.py", "evalx/campaign.py"]]
    import cell_eval2
    scoring = Path(cell_eval2.__file__).parent
    return {"code": source_identity(paths), "scorer_version": version("cell-eval2"),
            "scorer_code": source_identity(scoring.rglob("*.py")),
            "scorer_preset": file_identity(scoring/"configs/vcc2026.yaml")}


def candidate_grid(corpora, suite):
    base = {"corpora": corpora, "generator": "bootstrap", "seed": 0,
            "mode": "transfer", "max_genes": 0}
    if suite == "e01":
        result = [{**base, "tag": "zero", "mode": "zero", "require_significance": True, "shrink": 0.0},
                  {**base, "tag": "legacy_v0", "require_significance": True, "shrink": 0.7, "max_genes": 3000}]
        for sig in [True, False]:
            for shrink in [0.5, 0.7, 0.9]:
                result.append({**base, "tag": f"{'sig' if sig else 'full'}_s{shrink}",
                               "require_significance": sig, "shrink": shrink})
        return result
    raise ValueError(suite)


def bridge_controls(pred_path, real_path, out_path):
    # Prediction code has already returned; only this scorer adapter sees evaluation controls.
    real = ad.read_h5ad(real_path, backed="r")
    try:
        mask = real.obs.target_gene.astype(str).to_numpy() == "non-targeting"
        control = real[mask].to_memory()
    finally:
        real.file.close()
    pred = ad.read_h5ad(pred_path)
    if (pred.obs.target_gene.astype(str) == "non-targeting").any():
        raise ValueError("Unbridged prediction contains controls")
    if set(pred.obs_names) & set(control.obs_names):
        raise ValueError("Prediction/reference identifiers overlap")
    if list(pred.var_names) != list(control.var_names):
        raise ValueError("Prediction/reference axes differ")
    full = ad.concat([pred, control], join="inner", merge="same")
    full = full[:, pred.var_names].copy()
    full.write_h5ad(out_path)
    del full, pred, control
    gc.collect()


def generate_prediction(visible_path, targets, context, config, library, out_path):
    visible = ad.read_h5ad(visible_path)
    genes = visible.var_names.to_numpy().astype(str)
    controls = sp.csr_matrix(visible.X, dtype=np.int32)
    if not (visible.obs.target_gene.astype(str) == "non-targeting").all():
        raise ValueError("Prediction inputs contain perturbed cells")
    totals = np.asarray(controls.sum(axis=1)).ravel()
    cpm = np.asarray(controls.multiply(1e6/totals[:,None]).mean(axis=0)).ravel()
    engine = CalibratedGenerator(controls) if config["generator"] == "calibrated" else None
    blocks, diagnostics = {}, []
    effects = np.zeros((len(targets), len(genes)), np.float32)
    for i, target in enumerate(targets):
        lfc = np.zeros(len(genes)) if config["mode"] == "zero" else library.predict(
            target, genes, cpm, shrink=config["shrink"], require_significance=config["require_significance"],
            max_genes=config["max_genes"], top_k=config.get("top_k", 0),
            tail_damp=config.get("tail_damp", 1.0),
            evidence_weight=config.get("evidence_weight", 0.0),
            target_half_sat=config.get("target_half_sat", 0.0))
        rng = np.random.default_rng(stable_seed(config["seed"], context, target))
        cells = engine.generate(lfc, rng=rng) if engine else generate_cells(controls, lfc, rng=rng)
        blocks[target] = cells
        effects[i] = lfc
        diagnostics.append({"target": target, "nonzero_effects": int(np.count_nonzero(lfc)),
                            "mean_umi": float(cells.sum()/400), "stored_entries": cells.nnz})
    pred = assemble_prediction(blocks, genes, context=context)
    pred.obs_names = ["prediction_"+context+"_"+str(i) for i in range(len(pred))]
    pred.write_h5ad(out_path)
    np.savez_compressed(out_path.with_suffix(".effects.npz"), targets=np.array(targets), genes=genes, lfc=effects)
    atomic_json(out_path.with_suffix(".diagnostics.json"), diagnostics)
    del blocks, pred, visible, controls, engine
    gc.collect()


def de_diagnostics(run_dir):
    frames = []
    for side in ["pred", "real"]:
        p = run_dir/f"de_{side}.parquet"
        if not p.exists():
            continue
        f = pl.read_parquet(p)
        # The official scorer emits feature; curated source libraries use gene.
        gene_column = "feature" if "feature" in f.columns else "gene"
        f = f.filter(pl.col("target") != pl.col(gene_column))
        counts = f.group_by("target").agg((pl.col("p_adj") < .05).sum().alias(f"{side}_n_sig"))
        frames.append(counts)
    if len(frames) != 2:
        raise ValueError("Official scorer did not emit both DE tables")
    merged = frames[0].join(frames[1], on="target", how="full", coalesce=True)
    merged.write_csv(run_dir/"de_counts.csv")
    return {"median_pred_n_sig": float(merged["pred_n_sig"].median()),
            "median_real_n_sig": float(merged["real_n_sig"].median()),
            "zero_call_targets": int((merged["pred_n_sig"] == 0).sum())}


def run_campaign(context="H1", *, work=DATA/"campaign/20260909", corpora=None,
                 configs=None, max_targets=0, fixture=None, seed=20260909):
    work = Path(work)
    sig_dir = DATA/"signatures"
    corpora = corpora or ["replogle_k562_gwps"]
    if fixture is None:
        source, pert_col = SOURCES[context]
        fixture = create_fixture(source, work, context, pert_col=pert_col, max_targets=max_targets, seed=seed)
    fixture = Path(fixture)
    metadata = json.loads((fixture/"manifest.json").read_text())
    if metadata["context"] != context:
        raise ValueError("Fixture context mismatch")
    targets = metadata["targets"]
    configs = configs or candidate_grid(corpora, "e01")
    for c in configs:
        assert_held_out(c["corpora"], context)
    code = implementation_identity()
    # Model/diagnostic edits must not rebuild unchanged real-data anchors.
    scoring_identity = {k: v for k, v in code.items() if k != "code"}
    evaluation = work/"evaluation"/(fixture.name+"-"+digest(scoring_identity)[0:12])
    snapshot = work/"source_snapshots"/digest(code)
    for filename, expected in code["code"].items():
        content = Path(filename).read_bytes()
        import hashlib
        if hashlib.sha256(content).hexdigest() != expected:
            raise RuntimeError("Source changed while preparing experiment snapshot")
        relative = Path(filename).relative_to(Path(__file__).resolve().parents[2])
        archived = snapshot/"src"/relative
        archived.parent.mkdir(parents=True, exist_ok=True)
        archived.write_bytes(content)
    atomic_json(snapshot/"implementation.json", code)
    real_path = fixture/"evaluation.h5ad"
    if not evaluation.exists():
        # Migrate already-completed anchors from the earlier over-specific cache key.
        # Exact scorer source/config identity must match; build_bundle separately
        # verifies the real-data hash and every completed output before reuse.
        for previous in sorted((work/"evaluation").glob(fixture.name+"-*")):
            info = previous/"implementation.json"
            if not info.exists() or not (previous/"bundle/vcc26_complete.json").exists():
                continue
            previous_code = json.loads(info.read_text())
            if {k:v for k,v in previous_code.items() if k != "code"} == scoring_identity:
                evaluation.symlink_to(previous.resolve(), target_is_directory=True)
                break
    real_cache = evaluation/"real_cache"
    bundle = build_bundle(real_path, evaluation, bundle_id=fixture.name, cache_real=real_cache)
    atomic_json(evaluation/"implementation.json", code)
    libraries, records = {}, []
    for config in configs:
        started = time.time()
        sources = [file_identity(sig_dir/f"{c}.de.parquet") for c in config["corpora"]]
        identity = {"config": config, "fixture": file_identity(fixture/"complete.json"), "sources": sources, "implementation": code}
        run_id = digest(identity)[:20]
        out = work/"candidates"/context/(config["tag"]+"-"+run_id)
        out.mkdir(parents=True, exist_ok=True)
        marker = out/"complete.json"
        if cache_valid(marker, identity):
            record = json.loads((out/"result.json").read_text())
            records.append(record)
            print(f"[{context}/{config['tag']}] cached {record['overall']:+.5f}", flush=True)
            continue
        atomic_json(out/"identity.json", identity)
        pred = out/"prediction.h5ad"
        pred_identity = {"identity": identity, "stage": "prediction"}
        if not cache_valid(out/"prediction.complete.json", pred_identity):
            weights = config.get("corpus_weights") or {}
            key = (tuple(config["corpora"]), tuple(sorted(weights.items())))
            if key not in libraries:
                print(f"[{context}] loading evidence {key}", flush=True)
                libraries[key] = TransferLibrary(config["corpora"], targets, sig_dir,
                                                 held_out=context, corpus_weights=weights)
            print(f"[{context}/{config['tag']}] generating", flush=True)
            generate_prediction(fixture/"visible.h5ad", targets, context, config, libraries[key], pred)
            complete(out/"prediction.complete.json", pred_identity,
                     [pred, pred.with_suffix('.effects.npz'), pred.with_suffix('.diagnostics.json')])
        bridged = out/"scoring_prediction.h5ad"
        bridge_controls(pred, real_path, bridged)
        run_dir = run_pred(bridged, real_path, out/"score", cache_real=real_cache, write_degenes=True)
        scores = scale_scores(run_dir, bundle, out/"scaled.csv")
        diag = de_diagnostics(run_dir)
        record = {"context": context, "tag": config["tag"], "run_id": run_id,
                  **scores, **diag, "seconds": time.time()-started, "n_targets": len(targets),
                  "directory": str(out), "config": config}
        atomic_json(out/"result.json", record)
        complete(marker, identity, [out/"result.json", out/"scaled.csv", run_dir/"de_counts.csv", pred])
        records.append(record)
        atomic_json(work/f"results_{context}.json", records)
        print(f"RESULT {context} {config['tag']} " + json.dumps({k: round(scores[k],5) for k in scores}) + " " + json.dumps(diag), flush=True)
        gc.collect()
    atomic_json(work/f"results_{context}.json", records)
    return records


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--context", choices=list(SOURCES), default="H1")
    p.add_argument("--work", default=str(DATA/"campaign/20260909"))
    p.add_argument("--corpora", default="replogle_k562_gwps")
    p.add_argument("--max-targets", type=int, default=0)
    p.add_argument("--configs", help="JSON file containing candidate configurations")
    p.add_argument("--fixture", help="Existing fixture path")
    a = p.parse_args()
    configs = json.loads(Path(a.configs).read_text()) if a.configs else None
    run_campaign(a.context, work=a.work, corpora=a.corpora.split(','), max_targets=a.max_targets,
                 configs=configs, fixture=a.fixture)

if __name__ == "__main__":
    main()
