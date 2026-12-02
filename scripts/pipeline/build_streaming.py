"""Disk-bounded full build: one context at a time, pooled alpha calibrated in memory, appended to a single H5AD.

The ordinary builder holds every context part AND the concatenated file on disk (~31 GB). Here each context's cells are
built in memory, its spread-to-claim ratio B / claim is measured on those cells exactly as `measure_claim.py` does (claim
capped at the mean jackknife of 40 random 400-cell control groups, seed 7), the pooled alpha is corrected once if the ratio
misses the target by more than the tolerance, and the block is written (first context) or appended in place
(`build_s10_streaming.append_block`). Peak disk is the final file (~16.5 GB).

    python scripts/pipeline/build_streaming.py <out.h5ad> --cell-dir D --bulk-dir D --alpha A:1.36,B:1.40,C:1.45 \
        [--carrier-spread 0.3] [--base bootstrap] [--target 0.92]
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import gc
import json
import os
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
    # Fewer than 400 controls (fixture bundles only, 10-31: GSE294098 has 188 visible): draw with replacement. With
    # >= 400 (every challenge context) the call and its random stream are unchanged.
    small = counts.shape[0] < 400
    sel = np.concatenate([rng.choice(counts.shape[0], 400, replace=small) for _ in range(40)])
    cap = float(np.mean(jackknife_correction(counts[sel], np.repeat(np.arange(40), 400), 40, TS)))
    claim = float((w * np.minimum(jk, cap)).sum())
    return {'B': B, 'claim_capped': claim, 'B_over_claim': B / claim,
            'claim_over_cap': claim / float((w * cap).sum()), 'jk_median': float(np.median(jk)),
            'frac_targets_below_cap': float(np.mean(jk < cap)), 'cap': cap}


CIS_PROFILE = [(0.5, 0.17), (1, 0.53), (2, 0.75), (10, 0.85), (50, 0.92)]   # blend_bulk_abc.H1FLEX_PROFILE


def cis_repair_mask(ctx, bulk, targets, genes, max_kb=50):
    """(mask, emitted log2) for erased cis-neighbour entries: exact 0 in the bulk, control share > 0, within max_kb of
    the row target's TSS (own gene excluded). Emitted log2 = log2(fraction remaining) of the H1 Flex profile."""
    import anndata as ad
    import pandas as pd
    import scipy.sparse as sp
    X = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X)
    vn = list(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad', backed='r').var_names.astype(str))
    if vn != list(genes):
        raise ValueError(f'{ctx}: control gene axis differs from the challenge axis')
    share = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    ann = pd.read_csv(DATA_ROOT / 'raw/annotation/ensembl110_genes.tsv', sep='\t')
    ann = ann.drop_duplicates('gene_name').set_index('gene_name')
    chrom = ann.chrom.astype(str).reindex(genes).to_numpy()
    tss = ann.tss.reindex(genes).to_numpy(dtype=np.float64)
    mask = np.zeros(bulk.shape, dtype=bool)
    val = np.zeros(bulk.shape)
    for r, t in enumerate(targets):
        if t not in ann.index:
            continue
        d = np.abs(tss - float(ann.at[t, 'tss']))
        near = np.flatnonzero((chrom == str(ann.at[t, 'chrom'])) & np.isfinite(d) & (d <= max_kb * 1000)
                              & (genes != t) & (share > 0) & (bulk[r] == 0.0))
        lo = 0.0
        f = np.ones(len(near))
        for edge, frac in CIS_PROFILE:
            m = (d[near] > lo * 1000 - 1e-9) & (d[near] <= edge * 1000)
            f[m] = frac
            lo = edge
        mask[r, near] = True
        val[r, near] = np.log2(f)
    return mask, val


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
    p.add_argument('--carriers', type=int, default=16,
                   help='carrier cells per target (16 = every challenge build; 10-31: more only for shallow fixtures)')
    # 10-31 (Bill): a candidate must END inside the tolerance; the shipped two-round loop could stop outside it.
    # 11-01 (Bill): hard convergence is now the default, after the first HFF build pair silently shipped at
    # B/claim 1.16 from a missing alpha_start. --no-require-tolerance restores the shipped lenient behaviour, which
    # is the only way to reproduce a pre-11-01 build that ended outside tolerance; a build that converged is
    # byte-identical either way. --max-rounds still defaults to the shipped 2, so nothing silently re-calibrates.
    p.add_argument('--max-rounds', type=int, default=2, help='calibration rounds per context (shipped: 2)')
    p.add_argument('--seed', type=int, default=0, help='emission seed (shipped: 0; fixtures pair seeds across arms)')
    p.add_argument('--require-tolerance', action=argparse.BooleanOptionalAction, default=True,
                   help='fail unless every context ends with |B/claim - target| <= tolerance (default: on)')
    # 11-02 (O5, JOURNAL 2026-11-02 06:13Z): blend_bulk_abc saves bulk lfc = log2(qq / share) with -inf -> 0, so an
    # entry predicted past zero expression is emitted as NO change -- on cis neighbours that erases the strongest
    # CRISPRi knockdowns (63-67% of expressed <1 kb neighbours in f23cf). With --cis-repair those entries (exact 0 in
    # the bulk, control share > 0, within 50 kb of the row's target) are emitted at the H1 Flex spreading profile
    # instead (fraction remaining 0.17 / 0.53 / 0.75 / 0.85 / 0.92 at <= 0.5 / 1 / 2 / 10 / 50 kb), independent of
    # alpha. Off (the default) is every shipped build, byte for byte.
    p.add_argument('--cis-repair', action='store_true',
                   help='emit erased cis-neighbour entries at the H1 Flex spreading profile (O5); off = shipped')
    # 11-02 (O8, JOURNAL 2026-11-02 07:07Z): in D/E/F one row per context (SLC30A1) has a metallothionein gaining 17-34%
    # of the row's mass in the emitted profile (every board-scored A/B/C row <= 0.7%), and the shift it forces on every
    # other gene is baked into the blend stage's normalised lfc. --mass-cap d caps any gene's mass gain at d per row of
    # the emitted profile and renormalises the rest (`pooled_mass_cap.mass_cap_rows`); rows below d are untouched.
    p.add_argument('--mass-cap', type=float, default=0.0,
                   help='cap any single gene\'s gain of a row\'s emitted pooled mass at this share (O8); 0 = shipped')
    # 11-02 (O9, JOURNAL 2026-11-02 07:18Z): with --mass-cap-evidence a runaway gain is capped only when its emitted log2 fold
    # exceeds by > 1 the largest fold any covering corpus source measured for that (target, gene).
    p.add_argument('--mass-cap-evidence', action='store_true',
                   help='gate --mass-cap on source evidence (O9): supported gains are never capped')
    a = p.parse_args()
    if a.max_rounds < 1:
        raise SystemExit('--max-rounds must be >= 1')
    alpha = {k: float(v) for k, v in (x.split(':') for x in a.alpha.split(','))}
    genes = challenge.axis().astype(str)
    targets = list(challenge.panel())
    contexts = list(a.contexts) if a.contexts else list(challenge.contexts())
    report = {'emitter': dict(engine='emit', seed=a.seed, calls=a.calls, push=0.6, grade=0.9, carriers=a.carriers,
                              carrier_depth=1_000_000, carrier_exempt=20, base=a.base, carrier_spread=a.carrier_spread,
                              call_cpm_alpha=a.call_cpm_alpha),
              'target': a.target, 'tolerance': a.tolerance, 'max_rounds': a.max_rounds,
              'require_tolerance': a.require_tolerance, 'contexts': {}, 'inputs': {}}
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
        repair = None
        if a.cis_repair:
            repair = cis_repair_mask(ctx, bulk, targets, genes)
            report.setdefault('cis_repair', {})[ctx] = {'entries': int(repair[0].sum()),
                                                       'rows': int(repair[0].any(axis=1).sum())}
            print(ctx, 'cis repair:', json.dumps(report['cis_repair'][ctx]), flush=True)
        if a.call_priority_dir:
            report['inputs'][ctx]['priority'] = file_identity(a.call_priority_dir / f'{ctx}.npz')
        share, fmax = None, None
        if a.mass_cap > 0 and a.mass_cap_evidence:
            from pooled_mass_cap import source_max_fold
            from panel_screen_v3 import BREADTH
            from xcontext_gate import Corpus
            corp = Corpus(Path(os.environ.get('VCC_CORPUS_DIR', str(DATA_ROOT / 'corpus_xctx'))))
            cn = {'viperturb_k562': 'viperturb_k562_filtered'}
            srcs = sorted({cn.get(n, n) for n in BREADTH} & set(corp.screens))
            fmax = source_max_fold(corp, srcs, targets, len(genes))
            report.setdefault('mass_cap_evidence', {})[ctx] = {'sources': srcs}
        if a.mass_cap > 0:
            import anndata as ad
            ctl = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X)
            share = np.asarray(ctl.sum(axis=0)).ravel().astype(np.float64)
            share /= share.sum()
            del ctl
        rounds = []
        for rnd in range(a.max_rounds):
            emit_bulk = bulk * alpha[ctx] if repair is None else np.where(repair[0], repair[1], bulk * alpha[ctx])
            if a.mass_cap > 0:
                from pooled_mass_cap import evidence_allow, mass_cap_rows
                emit_bulk = np.clip(emit_bulk, -8.0, 8.0)
                allow = evidence_allow(emit_bulk, fmax, 1.0) if fmax is not None else None
                emit_bulk, touched = mass_cap_rows(emit_bulk, share, a.mass_cap, allow=allow)
                report.setdefault('mass_cap', {})[ctx] = {'dmax': a.mass_cap, 'rows': [targets[i] for i in touched]}
                print(ctx, f'round {rnd} mass cap {a.mass_cap}: rows touched', [targets[i] for i in touched], flush=True)
            block = build_context(ctx, lfc, targets, genes, 'emit', a.seed, calls=a.calls, push=0.6, grade=0.9,
                                  bulk_lfc=emit_bulk,
                                  carriers=a.carriers, carrier_depth=1_000_000, base=a.base,
                                  carrier_exempt=20, call_lfc=call, carrier_spread=a.carrier_spread,
                                  call_cpm_alpha=a.call_cpm_alpha, call_priority=prio)
            m = claim_ratio(block, ctx)
            m['alpha'] = alpha[ctx]
            rounds.append(m)
            print(ctx, f'round {rnd}', json.dumps({k: round(v, 4) for k, v in m.items()}), flush=True)
            if abs(m['B_over_claim'] - a.target) <= a.tolerance or rnd == a.max_rounds - 1:
                break
            alpha[ctx] = alpha[ctx] * float(np.sqrt(a.target / m['B_over_claim']))
            del block
            gc.collect()
        final = rounds[-1]['B_over_claim']
        if a.require_tolerance and abs(final - a.target) > a.tolerance:
            # alpha[ctx] is the alpha the final round was built from, so this is the loop's own update rule
            # applied once more: the start value that would have converged. Printing it makes recovery mechanical
            # instead of hand-computed (10-31: the 2.0008 that fixed the HFF arms was derived this way).
            raise SystemExit(f'{ctx}: B/claim {final:.4f} is outside {a.target} +/- {a.tolerance} after '
                             f'{len(rounds)} round(s); nothing more is written. Re-run with '
                             f'--alpha {ctx}:{alpha[ctx] * float(np.sqrt(a.target / final)):.4f} '
                             f'(or raise --max-rounds).')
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
