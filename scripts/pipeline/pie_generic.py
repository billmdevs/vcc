"""PIE's context-wide response for each context of the active bundle: controls -> PIE -> mean predicted lfc per gene.

Held out on screens PIE never saw, the gene's mean predicted lfc over the queried panel (the context's generic response)
called the direction of real DE genes at 0.71 / 0.57 / 0.62 against our 0.53 / 0.51 / 0.52 (journal 10-07); PIE's
target-specific part and its pooled delta carry no signal, so only this vector is kept. Steps, all from released controls:
  1. `pie_controls.py` writes CP10k + log1p control cells per context and the query (every panel target, every context);
     a context is named after its DepMap line when PIE's context text knows that line, otherwise left anonymous (masked);
  2. `pie_reduce_ncbi.py` installs the panel's rows of the ncbi_text source (the full file is 43 GB);
  3. `pie prep controls_only=true` and `pie infer` (the replogle_xdataset checkpoint) in PIE's own environment;
  4. writes <out>/generic.npz: genes (challenge axis), '<ctx>_generic' (NaN where PIE has no gene), '<ctx>_targets'.
PIE is Arc's model under its non-commercial licence (Bill's decision, 10-07: use it, disclose it).

    python scripts/pipeline/pie_generic.py <out_dir> [--names A:jurkat,B:,C:]
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd

from vcc26 import challenge

DATA = DATA_ROOT
PIE_PY = DATA / 'envs/pie/bin/python'
PIE_BIN = DATA / 'envs/pie/bin/pie'
RUN_DIR = DATA / 'pie_runs/replogle_xdataset'
PIE_CONTEXTS = {'JURKAT': 'jurkat', 'K562': 'k562', 'HEPG2': 'hepg2', 'RPE1': 'rpe1', 'HTERTRPE1': 'rpe1',
                'HCT116': 'hct116', 'HEK293T': 'hek293t'}
REPO = Path(__file__).resolve().parents[2]


def env():
    e = os.environ.copy()
    e.update(PIE_DATA_ROOT=str(DATA / 'pie_data'), PIE_RUNS_ROOT=str(DATA / 'pie_runs'), PIE_CACHE_DIR=str(DATA / 'pie_cache'))
    return e


def run(cmd, cwd=None):
    print('$ ' + ' '.join(str(c) for c in cmd), flush=True)
    out = subprocess.run([str(c) for c in cmd], cwd=cwd, env=env())
    if out.returncode:
        raise SystemExit(f'step failed ({out.returncode}): {cmd[0]}')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('out', type=Path)
    p.add_argument('--names', default='', help="context:PIE-name pairs (empty name = anonymous), e.g. A:jurkat,B:,C:")
    p.add_argument('--lines', default='', help="context:DepMap-line pairs; a line PIE knows gives the context its name")
    p.add_argument('--keep-cache', action='store_true',
                   help="keep PIE's evidence cache (~22 GB, rebuilt in ~6 min) instead of freeing it for the build")
    a = p.parse_args()
    a.out = a.out.resolve()
    a.out.mkdir(parents=True, exist_ok=True)
    contexts = list(challenge.contexts())
    names = {c: f'ctx{c.lower()}' for c in contexts}
    for item in filter(None, a.lines.split(',')):
        c, _, line = item.partition(':')
        key = line.upper().replace('-', '').replace(' ', '')
        if key in PIE_CONTEXTS:
            names[c] = PIE_CONTEXTS[key]
    for item in filter(None, a.names.split(',')):
        c, _, n = item.partition(':')
        names[c] = n or f'ctx{c.lower()}'
    targets = pd.read_csv(challenge.CHALLENGE / 'pert_counts.csv').target_gene.astype(str).unique().tolist()
    (a.out / 'keys.txt').write_text('\n'.join(sorted(targets)) + '\n')
    run([sys.executable, REPO / 'scripts/pipeline/pie_controls.py', a.out, '--dataset', 'vccbundle']
        + sum((['--context', f'{names[c]}=challenge:{c}'] for c in contexts), []))
    run([PIE_PY, REPO / 'scripts/data/pie_reduce_ncbi.py', a.out / 'keys.txt'])
    # PIE predicts only genes its gene_text source knows; restrict the axis to them
    gt = next((DATA / 'pie_data/hf/datasets/arcinstitute/pie_sources').glob('*/gene_text'), None)
    if gt is not None:
        known = set(json.loads((gt / 'meta.json').read_text())['keys'])
        genes = [g for g in (a.out / 'genes.txt').read_text().split() if g in known]
        (a.out / 'genes.txt').write_text('\n'.join(genes) + '\n')
    run([PIE_BIN, 'prep', 'dataset=arc_vcc_25', 'name=vccbundle', 'controls_only=true', 'h5ad=controls.h5ad',
         'output_dir=prep', 'genes=genes.txt', 'overwrite=true'], cwd=a.out)
    run([PIE_BIN, 'infer', 'experiment_name=replogle_xdataset', f'run_dir={RUN_DIR}', 'ckpt=best_auprc', 'rows_kind=query',
         'rows_path=query.json', f'preprocessed_dirs=[{a.out / "prep"}]', f'output_path={a.out / "pred.parquet"}',
         'overwrite=true'], cwd=a.out)
    import pyarrow.parquet as pq
    tbl = pq.read_table(a.out / 'pred.parquet')
    meta = json.loads(tbl.schema.metadata[b'pie'])
    df = tbl.to_pandas()
    axis = challenge.axis()
    out = {'genes': np.asarray(axis, dtype=str)}
    record = {'names': names, 'contexts': {}}
    for c in contexts:
        sub = df[df.context == names[c]]
        genes = meta['genes'][sub.dataset.iloc[0]]
        gi = {g: i for i, g in enumerate(genes)}
        col = np.array([gi.get(g, -1) for g in axis])
        L = np.stack([np.asarray(v, dtype=np.float64) for v in sub.lfc_pred])
        gen = np.full(len(axis), np.nan)
        gen[col >= 0] = L.mean(axis=0)[col[col >= 0]]
        out[f'{c}_generic'] = gen
        out[f'{c}_targets'] = sub.perturbation.astype(str).to_numpy().astype(str)
        record['contexts'][c] = {'pie_name': names[c], 'rows': int(len(sub)), 'genes': int(np.isfinite(gen).sum()),
                                 'frac_positive': float(np.nanmean(gen > 0))}
    np.savez_compressed(a.out / 'generic.npz', **out)
    if not a.keep_cache:
        import shutil
        shutil.rmtree(DATA / 'pie_cache/evidence', ignore_errors=True)
    (a.out / 'generic.json').write_text(json.dumps(record, indent=1))
    print(json.dumps(record), flush=True)


if __name__ == '__main__':
    main()
