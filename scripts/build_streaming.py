"""Disk-bounded full build: one context at a time, pooled alpha calibrated in memory, appended to a single H5AD.

The ordinary builder holds every context part AND the concatenated file on disk (~31 GB). Here each context's cells are
built in memory, its spread-to-claim ratio B / claim is measured on those cells exactly as `measure_claim.py` does (claim
capped at the mean jackknife of 40 random 400-cell control groups, seed 7), the pooled alpha is corrected once if the ratio
misses the target by more than the tolerance, and the block is written (first context) or appended in place
(`build_s10_streaming.append_block`). Peak disk is the final file (~16.5 GB).

    python scripts/build_streaming.py <out.h5ad> --cell-dir D --bulk-dir D --alpha A:1.36,B:1.40,C:1.45 \
        [--carrier-spread 0.3] [--base bootstrap] [--target 0.92]
"""
from pathlib import Path
import argparse
import gc
import json
import time

import numpy as np
import scipy.sparse as sp

from build_from_effects import build_context, load_effects
from build_s10_streaming import append_block, inspect, validate
from cell_eval2.metrics.delta import _across_pert_budget, _row_weights
from cell_eval2.moments import jackknife_correction
from cell_eval2.prep import pseudobulk_bulk_lognorm_with_moments
from vcc26 import challenge
from vcc26.provenance import file_identity

TS = 5e4


def claim_ratio(block, context):
    perts, means, mom = pseudobulk_bulk_lognorm_with_moments(block, 'target_gene', bulk_target_sum=TS)
    perts = np.asarray(perts).astype(str)
    genes = np.asarray(block.var_names).astype(str)
    gi = {g: i for i, g in enumerate(genes)}
    cols = {k: gi[t] for k, t in enumerate(perts) if t in gi}
    w = _row_weights(len(perts), len(genes), cols)
    jk = np.asarray(mom.jk, dtype=np.float64)
    B = float(_across_pert_budget(np.asarray(means, dtype=np.float64), cols, w))
    counts = challenge.controls(context)
    counts = sp.csr_matrix(counts, dtype=np.float64)
    rng = np.random.default_rng(7)
    sel = np.concatenate([rng.choice(counts.shape[0], 400, replace=False) for _ in range(40)])
    cap = float(np.mean(jackknife_correction(counts[sel], np.repeat(np.arange(40), 400), 40, TS)))
    claim = float((w * np.minimum(jk, cap)).sum())
    return {'B': B, 'claim_capped': claim, 'B_over_claim': B / claim,
            'claim_over_cap': claim / float((w * cap).sum()), 'jk_median': float(np.median(jk)),
            'frac_targets_below_cap': float(np.mean(jk < cap)), 'cap': cap}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('out', type=Path)
    p.add_argument('--cell-dir', type=Path, required=True)
    p.add_argument('--bulk-dir', type=Path, required=True, help='UNSCALED pooled effects (alpha applied here)')
    p.add_argument('--alpha', required=True, help='starting per-context pooled alpha, e.g. A:1.36,B:1.40,C:1.45')
    p.add_argument('--target', type=float, default=0.92)
    p.add_argument('--tolerance', type=float, default=0.008)
    p.add_argument('--carrier-spread', type=float, default=0.0)
    p.add_argument('--base', choices=['bootstrap', 'nb', 'nb_lib'], default='bootstrap')
    p.add_argument('--calls', type=int, default=12000)
    p.add_argument('--call-priority-dir', type=Path, default=None,
                   help='<ctx>.npz with `priority` (targets x genes): order within each call set by it first')
    p.add_argument('--call-cpm-alpha', type=float, default=0.0,
                   help='if > 0, choose and order each target\'s calls by |call_lfc| x CPM^alpha (Wilcoxon power)')
    p.add_argument('--contexts', default='')
    a = p.parse_args()
    alpha = {k: float(v) for k, v in (x.split(':') for x in a.alpha.split(','))}
    genes = challenge.axis().astype(str)
    targets = list(challenge.panel())
    contexts = list(a.contexts) if a.contexts else list(challenge.contexts())
    report = {'emitter': dict(engine='emit', seed=0, calls=a.calls, push=0.6, grade=0.9, carriers=16,
                              carrier_depth=1_000_000, carrier_exempt=20, base=a.base, carrier_spread=a.carrier_spread,
                              call_cpm_alpha=a.call_cpm_alpha),
              'target': a.target, 'contexts': {}, 'inputs': {}}
    obs = None
    for i, ctx in enumerate(contexts):
        started = time.time()
        cell = a.cell_dir / f'{ctx}.npz'
        lfc = load_effects(cell, targets, genes)
        with np.load(cell) as f:
            call = load_effects(cell, targets, genes, key='call_lfc') if 'call_lfc' in f.files else None
        bulk = load_effects(a.bulk_dir / f'{ctx}.npz', targets, genes)
        prio = load_effects(a.call_priority_dir / f'{ctx}.npz', targets, genes, key='priority') \
            if a.call_priority_dir else None
        report['inputs'][ctx] = {'cell': file_identity(cell), 'bulk': file_identity(a.bulk_dir / f'{ctx}.npz')}
        rounds = []
        for rnd in range(2):
            block = build_context(ctx, lfc, targets, genes, 'emit', 0, calls=a.calls, push=0.6, grade=0.9,
                                  bulk_lfc=bulk * alpha[ctx], carriers=16, carrier_depth=1_000_000, base=a.base,
                                  carrier_exempt=20, call_lfc=call, carrier_spread=a.carrier_spread,
                                  call_cpm_alpha=a.call_cpm_alpha, call_priority=prio)
            m = claim_ratio(block, ctx)
            m['alpha'] = alpha[ctx]
            rounds.append(m)
            print(ctx, f'round {rnd}', json.dumps({k: round(v, 4) for k, v in m.items()}), flush=True)
            if abs(m['B_over_claim'] - a.target) <= a.tolerance or rnd == 1:
                break
            alpha[ctx] = alpha[ctx] * float(np.sqrt(a.target / m['B_over_claim']))
            del block
            gc.collect()
        if float(block.X.max()) > 1_000_000:
            raise ValueError(f'{ctx}: a cell exceeds the count cap')
        if i == 0:
            block.write_h5ad(a.out)
            obs, present = inspect(a.out, targets, genes)
        else:
            obs = append_block(a.out, block, obs, targets, list(challenge.contexts()))
        report['contexts'][ctx] = {'alpha': alpha[ctx], 'rounds': rounds, 'seconds': round(time.time() - started)}
        del block
        gc.collect()
        print(f'WROTE {ctx}', flush=True)
    report['validate'] = validate(a.out, targets, genes, contexts)
    a.out.with_suffix('.build.json').write_text(json.dumps(report, indent=1))
    print(json.dumps(report['validate']), flush=True)


if __name__ == '__main__':
    main()
