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

Generator suitability is judged from the zero-effect DE counts (unintended significant genes per 400-cell group,
generator vs bootstrap on the context's own controls) and the full depth distributions -- never from the median
depth alone (Bill, 10-21) -- AND, once the build has made the heads, from production emission of those heads
(`nb_diagnosis.py --challenge-context X --with-s3 --run-dir <build> --generators bootstrap,nb,nb_lib`): on A/B/C the
zero-effect test flagged nb_lib on B (412-661 genes vs NB 158-236) while in production emission nb_lib had FEWER
unintended significant genes than NB on all three contexts (B 468-550 vs 581-628).

    VCC_CHALLENGE_DIR=<bundle> python scripts/pipeline/final_inspect.py --out <dir>        # zero-effect tests ON by default
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import csv
import json
import subprocess
import sys

import numpy as np
import polars as pl
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402

DATA = DATA_ROOT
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


class FastCorrelate:
    """`identify_contexts.correlate` with its gene matching and variable-gene choice computed ONCE per reference
    (the original rebuilds a set of ~19k names for every gene on every call: ~30 s per call). Same arithmetic."""

    def __init__(self, reference, names, reference_names, top=4000):
        ref_set = set(reference_names)
        shared = [g for g in names if g in ref_set]
        left = {g: i for i, g in enumerate(names)}
        right = {g: i for i, g in enumerate(reference_names)}
        self.cols = np.array([left[g] for g in shared])
        r = reference[:, np.array([right[g] for g in shared])]
        self.variable = np.argsort(-r.std(axis=0))[:top]
        b = r[:, self.variable]
        self.b = b - b.mean(axis=1, keepdims=True)
        self.bn = np.maximum(np.linalg.norm(self.b, axis=1), 1e-12)

    def __call__(self, profile):
        a = profile[self.cols][self.variable]
        a = a - a.mean()
        return (self.b @ a) / (np.linalg.norm(a) * self.bn)


def profile(counts):
    total = np.asarray(counts.sum(axis=0)).ravel()
    return np.log1p(1e6 * total / total.sum())


def main():
    from identify_contexts import correlate
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--no-null-test', action='store_true',
                   help='skip the zero-effect NB / nb_lib / bootstrap DE test (on by default for the release)')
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
        pct = np.arange(0, 101, 5)
        edges = np.logspace(np.log10(max(lib.min(), 1.0)), np.log10(lib.max() + 1.0), 25)
        hist, _ = np.histogram(lib, bins=edges)
        rec = {'controls': int(C.shape[0]), 'umi_quantiles_p5_p25_p50_p75_p95': [float(x) for x in q],
               'umi_percentiles_0_to_100_step5': [float(x) for x in np.percentile(lib, pct)],
               'umi_log_histogram': {'edges': [float(x) for x in edges], 'counts': [int(x) for x in hist]},
               'umi_cv': float(lib.std() / lib.mean()), 'log_umi_sd': float(np.log(lib).std()),
               'genes_detected_per_cell_median': float(np.median(np.diff(C.indptr)))}
        if 'fast' not in locals():
            fast = FastCorrelate(values, axis, symbols)
            check = correlate(profile(C), values, axis, symbols)          # once: the fast path must equal the original
            if not np.allclose(fast(profile(C)), check, atol=1e-12):
                raise SystemExit('FastCorrelate differs from identify_contexts.correlate')
        whole = fast(profile(C))
        order = np.argsort(-whole)[:3]
        rec['depmap_top3'] = [{'line': name.get(ids[i], '?'), 'model': ids[i], 'r': float(whole[i]),
                               'disease': disease.get(ids[i], '')} for i in order]
        rec['depmap_margin_to_runner_up'] = float(whole[order[0]] - whole[order[1]])
        halves = []
        for _ in range(5):                                   # five random splits into two halves
            perm = rng.permutation(C.shape[0])
            for part in (perm[: C.shape[0] // 2], perm[C.shape[0] // 2:]):
                s = fast(profile(C[part]))
                o = np.argsort(-s)[:2]
                halves.append({'line': name.get(ids[o[0]], '?'), 'r': float(s[o[0]]),
                               'runner_up': name.get(ids[o[1]], '?'), 'margin': float(s[o[0]] - s[o[1]])})
        rec['depmap_top_on_half_samples'] = halves
        rec['depmap_top_stable_share'] = float(np.mean([h['line'] == rec['depmap_top3'][0]['line'] for h in halves]))
        rec['depmap_top_stable'] = rec['depmap_top_stable_share'] == 1.0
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
        'cell_head_sources_zero': int((cov['cell_head_sources'] == 0).sum()),
        'low_coverage_targets (<= 2 corpus screens or no incumbent corpus)':
            cov.filter((pl.col('corpus_screens') <= 2) | (pl.col('incumbent_corpora') == 0))['target'].to_list()}
    print('panel coverage:', report['panel_coverage'], flush=True)
    (a.out / 'inspect.json').write_text(json.dumps(report, indent=1))
    if not a.no_null_test:
        for ctx in challenge.contexts():
            subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1] / 'pipeline' / 'nb_diagnosis.py'), '--challenge-context', ctx,
                            '--seeds', '0,1,2', '--generators', 'nb,bootstrap,nb_lib', '--out',
                            str(a.out / f'null_{ctx}.json')], check=True)
        summary = {}
        for ctx in challenge.contexts():
            agg = {}
            for r in json.loads((a.out / f'null_{ctx}.json').read_text()):
                agg.setdefault(f"{r['generator']}/{r['stage']}", []).append(r['median_n_sig'])
            summary[ctx] = agg
        report['zero_effect_unintended_DE_median_per_group_by_seed'] = summary
        (a.out / 'inspect.json').write_text(json.dumps(report, indent=1))
        print('zero-effect unintended DE (median significant genes per 400-cell group, seeds):', json.dumps(summary))
    print('wrote', a.out / 'inspect.json')


if __name__ == '__main__':
    main()
