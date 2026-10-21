"""Inspect a released bundle BEFORE building the final (10-21; Codex's checklist + the NB depth finding).

Reads only the released control cells and the target list (model inputs). For the bundle at VCC_CHALLENGE_DIR:
  1. gene axis: identical to the reference axis, name for name (the pipeline also stops on this);
  2. per context: control count, library-size quantiles and CV -- NB at the fixed 20,000 depth over-emits
     significance where real depths differ (HepG2 median 12k: ~2,500 spurious genes per zero-effect group; A/B/C
     ~20k: 2.5-7) -- and the zero-effect DE test of NB / nb_lib / bootstrap on two disjoint halves of the context's
     own controls (`nb_diagnosis.py --challenge-context`);
  3. identity: DepMap and atlas top-3 with the margin to the runner-up, and whether the top DepMap line is the same
     on two random halves of the controls (a single top correlation is not a confidence estimate);
  4. panel coverage: per target, how many corpus screens, incumbent corpora and per-cell head sources cover it.

    VCC_CHALLENGE_DIR=<bundle> python scripts/final_inspect.py --out <dir> [--null-test]
"""
from __future__ import annotations

from pathlib import Path
import argparse
import csv
import json
import subprocess
import sys

import numpy as np
import polars as pl
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vcc26 import challenge  # noqa: E402

DATA = Path.home() / 'vcc-data'
REF_AXIS = DATA / 'challenge2026/gene_names.csv'
DEPMAP = DATA / 'raw/depmap'


def depmap_matrix():
    import pandas as pd
    frame = pl.read_csv(DEPMAP / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv')
    ids = frame[frame.columns[0]].to_list()
    symbols = np.array([c.split(' (')[0] for c in frame.columns[1:]])
    values = np.nan_to_num(frame.select(frame.columns[1:]).to_numpy().astype(np.float64), nan=0.0)
    models = pd.read_csv(DEPMAP / 'Model.csv')
    name = dict(zip(models['ModelID'].astype(str), models['StrippedCellLineName'].astype(str)))
    disease = dict(zip(models['ModelID'].astype(str), models['OncotreePrimaryDisease'].astype(str)))
    return ids, symbols, values, name, disease


def profile(counts):
    total = np.asarray(counts.sum(axis=0)).ravel()
    return np.log1p(1e6 * total / total.sum())


def main():
    from identify_contexts import correlate
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--null-test', action='store_true', help='run the zero-effect NB / nb_lib / bootstrap DE test')
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    report = {'bundle': str(challenge.CHALLENGE), 'contexts': list(challenge.contexts())}
    axis = challenge.axis().astype(str)
    with open(REF_AXIS) as fh:
        ref = [row['gene_name'] for row in csv.DictReader(fh)]
    report['gene_axis'] = {'n': len(axis), 'identical_to_reference': list(axis) == ref,
                           'shared_with_reference': len(set(axis) & set(ref))}
    print('gene axis:', report['gene_axis'], flush=True)

    ids, symbols, values, name, disease = depmap_matrix()
    rng = np.random.default_rng(0)
    report['per_context'] = {}
    for ctx in challenge.contexts():
        C = challenge.controls(ctx).astype(np.float64).tocsr()
        lib = np.asarray(C.sum(axis=1)).ravel()
        q = np.quantile(lib, [0.05, 0.25, 0.5, 0.75, 0.95])
        rec = {'controls': int(C.shape[0]), 'umi_quantiles_p5_p25_p50_p75_p95': [float(x) for x in q],
               'umi_cv': float(lib.std() / lib.mean())}
        whole = correlate(profile(C), values, axis, symbols)
        order = np.argsort(-whole)[:3]
        rec['depmap_top3'] = [{'line': name.get(ids[i], '?'), 'model': ids[i], 'r': float(whole[i]),
                               'disease': disease.get(ids[i], '')} for i in order]
        rec['depmap_margin_to_runner_up'] = float(whole[order[0]] - whole[order[1]])
        halves = []
        perm = rng.permutation(C.shape[0])
        for part in (perm[: C.shape[0] // 2], perm[C.shape[0] // 2:]):
            s = correlate(profile(C[part]), values, axis, symbols)
            top = int(np.argmax(s))
            halves.append({'line': name.get(ids[top], '?'), 'r': float(s[top])})
        rec['depmap_top_on_halves'] = halves
        rec['depmap_top_stable'] = halves[0]['line'] == halves[1]['line'] == rec['depmap_top3'][0]['line']
        report['per_context'][ctx] = rec
        print(ctx, json.dumps(rec), flush=True)

    # panel coverage by the sources the pipeline can use
    from xcontext_gate import Corpus
    from cell_blend_effects import WEIGHTS
    c = Corpus(DATA / 'corpus_xctx')
    panel = challenge.panel()
    inc_targets = {}
    for corpus in ('replogle_k562_gwps', 'xatlas_hct116'):
        inc_targets[corpus] = set(pl.scan_parquet(DATA / f'signatures/{corpus}.de.parquet').select('target')
                                  .unique().collect()['target'].to_list())
    from vcc26.atlas import ATLAS
    import pandas as pd
    head_sources = {}
    for n in WEIGHTS:
        tf = ATLAS / n / 'targets.csv'
        if tf.exists():
            head_sources[n] = set(pd.read_csv(tf).target.astype(str))
    rows = []
    for t in panel:
        rows.append({'target': t,
                     'corpus_screens': sum(t in c.rows(s) for s in c.screens),
                     'incumbent_corpora': sum(t in v for v in inc_targets.values()),
                     'cell_head_sources': sum(t in v for v in head_sources.values())})
    cov = pl.DataFrame(rows)
    cov.write_csv(a.out / 'panel_coverage.csv')
    report['panel_coverage'] = {
        'targets': len(panel),
        'no_incumbent_corpus (per-cell head is zero)': int((cov['incumbent_corpora'] == 0).sum()),
        'corpus_screens_quantiles_p10_p50_p90': [float(x) for x in np.quantile(cov['corpus_screens'], [0.1, 0.5, 0.9])],
        'corpus_screens_le_2': int((cov['corpus_screens'] <= 2).sum()),
        'cell_head_sources_zero': int((cov['cell_head_sources'] == 0).sum())}
    print('panel coverage:', report['panel_coverage'], flush=True)
    (a.out / 'inspect.json').write_text(json.dumps(report, indent=1))
    if a.null_test:
        for ctx in challenge.contexts():
            subprocess.run([sys.executable, str(Path(__file__).parent / 'nb_diagnosis.py'), '--challenge-context', ctx,
                            '--seeds', '0,1', '--generators', 'nb,bootstrap,nb_lib', '--out',
                            str(a.out / f'null_{ctx}.json')], check=True)
    print('wrote', a.out / 'inspect.json')


if __name__ == '__main__':
    main()
