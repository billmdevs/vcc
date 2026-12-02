"""Where does the NB generator's excess significance on HepG2 come from? (10-21, bounded diagnosis, Bill's design)

DC1 found NB emitting a median 5,094 significant genes per target on the HepG2 fixture against bootstrap's 1,686
(calls 3,647), while on H1 and A/B/C it emits slightly FEWER than bootstrap. The HepG2 fixture splits visible and
scoring controls by GEM batch; that is one candidate cause, not an assumed one.

Design (per seed): the evaluation-batch controls are split at random into two disjoint halves -- one is the SCORING
pool, the other the same-batch FITTING pool; an equal number of visible-batch controls is the held-out-batch fitting
pool. Both generators are fitted on the same pool (same genes, same cell count) and scored against the same scoring
pool with the official scorer's DE settings (cell_eval2 `compute_de`, Wilcoxon, per-perturbation FDR, CPM >= 5
filter). Stages, each adding one step of production's emitter:
  S0raw  zero effect, raw base draw only (NB gamma-Poisson at the emitter depth / bootstrap rows put on that depth)
  S0     zero effect through `_base_cells` (global rescale, mean matching to the control profile, rounding)
  S1     mean matching to a real predicted profile (DC1's HepG2 head), no calls
  S2     + significance tilting of the production call set (grade 0.9, push 0.6)
  S3     + carriers (16, spread 0.3) = production emission
Reported per stage: significant genes per group (all / inside the call set / outside = unintended), on the genes
tested in every arm of that seed and regime; for the zero-effect stages also library sizes, per-gene zero fractions
and mean log-CPM against the scoring pool.

    python scripts/pipeline/nb_diagnosis.py --seeds 0,1,2 --out <json>
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys
import time
import zlib

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26.emit import CPM, Emitter, round_columns  # noqa: E402

DATA = DATA_ROOT
FX = DATA / 'campaign/20260911/fixtures/hepg2_100'
HEADS = DATA / 'campaign/20261021/de_cal/HEPG2/heads.npz'
N_NULL_GROUPS = 8
N_CELLS = 400


def load_controls():
    vis = ad.read_h5ad(FX / 'visible.h5ad')
    ev = ad.read_h5ad(FX / 'evaluation.h5ad')
    genes = vis.var_names.to_numpy().astype(str)
    assert list(ev.var_names) == list(genes)
    ctrl = (ev.obs['target_gene'].astype(str) == 'non-targeting').to_numpy()
    V = sp.csr_matrix(vis.X, dtype=np.float64)
    E = sp.csr_matrix(ev.X[ctrl], dtype=np.float64)
    return genes, V, E, vis.obs['gem_group'].astype(str).to_numpy(), ev.obs['gem_group'].astype(str).to_numpy()[ctrl]


def raw_base(em, n, rng, depth_model=None):
    """The base draw alone, before rescale / mean matching (integers)."""
    if em.base == 'nb_lib' and depth_model is None:
        depth_model = lognormal_depth(em.totals)
    if em.base in ('nb', 'nb_lib'):
        mu = em.depth * em.nb_mean
        if depth_model is not None:
            mu = depth_model(n, rng)[:, None] * em.nb_mean[None, :]
        else:
            mu = np.broadcast_to(mu[None, :], (n, mu.size))
        phi = em.nb_phi
        gamma = np.ones((n, phi.size))
        over = phi > 0
        shape = 1.0 / phi[over]
        gamma[:, over] = rng.gamma(shape, 1.0 / shape, size=(n, int(over.sum())))
        return rng.poisson(mu * gamma).astype(np.float64)
    rows = rng.choice(em.cpm.shape[0], size=n, replace=em.cpm.shape[0] < n)
    return np.round(np.array(em.cpm[rows], dtype=np.float64) * em.depth / CPM)


def production_calls(h, i, tested, power, n_calls):
    """build_from_effects.build_context's call vector for target row i (selection, signs, priority order)."""
    row = h['call_lfc'][i].astype(np.float64)
    ranked = np.where(tested, np.abs(row), 0.0) * power
    top = np.argpartition(-ranked, min(n_calls, ranked.size - 1))[:n_calls]
    top = top[ranked[top] > 0]
    chosen = np.zeros(row.size)
    chosen[top] = np.sign(row[top]) * ranked[top]
    pr = h['priority'][i][top].astype(np.float64)
    key = np.lexsort((-np.abs(chosen[top]), -pr))
    rank = np.empty(len(top))
    rank[key] = np.arange(len(top), 0, -1, dtype=np.float64)
    chosen[top] = np.sign(chosen[top]) * rank
    return chosen


def de_counts(groups, score_counts, genes, call_sets=None):
    """Official-settings DE of every generated group against the scoring pool -> per-group significant counts."""
    from cell_eval2.de_compute import compute_de
    names = list(groups)
    X = sp.vstack([sp.csr_matrix(groups[g]) for g in names] + [sp.csr_matrix(score_counts)]).tocsr().astype(np.float32)
    labels = np.concatenate([np.repeat(names, [groups[g].shape[0] for g in names]),
                             np.repeat('non-targeting', score_counts.shape[0])])
    adata = ad.AnnData(X=X, obs=pd.DataFrame({'target_gene': pd.Categorical(labels)},
                                            index=[f'c{i}' for i in range(X.shape[0])]),
                       var=pd.DataFrame(index=genes))
    de = compute_de(adata, backend='auto', groupby='target_gene', reference='non-targeting', mean_calc='arithmetic',
                    epsilon=1e-9, input_type='counts', target_sum=1e6, clip_value=None, filter_gene_min_cpm_cell=5.0,
                    fdr_scope='per_pert', device='cuda')
    if 'gene' in de.columns and 'feature' not in de.columns:
        de = de.rename({'gene': 'feature'})
    return de


def summarize_de(de, genes, keep_genes, call_sets=None):
    gpos = {g: i for i, g in enumerate(genes)}
    out = {}
    de = de.filter(pl.col('feature').is_in(list(keep_genes)))
    for (t,), sub in de.group_by(['target']):
        sig = sub.filter(pl.col('p_adj') < 0.05)
        n = sig.height
        rec = {'n_sig': n, 'n_up': int((sig['log2_fold_change'] > 0).sum())}
        if call_sets is not None and t in call_sets:
            cs = call_sets[t]
            idx = np.array([gpos[g] for g in sig['feature'].to_list()], dtype=int)
            inside = cs[idx] != 0 if idx.size else np.zeros(0, dtype=bool)
            rec['n_sig_in_calls'] = int(inside.sum())
            rec['n_sig_outside_calls'] = int((~inside).sum())
            rec['n_calls'] = int((cs[[gpos[g] for g in keep_genes if g in gpos]] != 0).sum())
        out[str(t)] = rec
    return out


def distribution_stats(gen, fit, score):
    """Library sizes, per-gene zero fractions and mean log1p-CPM of generated cells vs the scoring pool."""
    def per_cell(X):
        X = sp.csr_matrix(X)
        lib = np.asarray(X.sum(axis=1)).ravel()
        zero = 1.0 - np.asarray((X > 0).mean(axis=0)).ravel()
        cpm = sp.diags(1e6 / np.maximum(lib, 1)) @ X
        logm = np.asarray(cpm.log1p().mean(axis=0)).ravel()
        mean_cpm = np.asarray(cpm.mean(axis=0)).ravel()
        return lib, zero, logm, mean_cpm
    lg, zg, mg, cg = per_cell(gen)
    lf, zf, mf, cf = per_cell(fit)
    ls, zs, ms, cs = per_cell(score)
    expressed = cs > 5.0
    dec = np.quantile(np.log1p(cs[expressed]), [0, 0.25, 0.5, 0.75, 1.0])
    bins = np.clip(np.digitize(np.log1p(cs), dec[1:-1]), 0, 3)
    q = lambda v: [float(x) for x in np.quantile(v, [0.05, 0.25, 0.5, 0.75, 0.95])]
    return {'lib_gen': q(lg), 'lib_fit': q(lf), 'lib_score': q(ls),
            'lib_cv': {'gen': float(lg.std() / lg.mean()), 'fit': float(lf.std() / lf.mean()), 'score': float(ls.std() / ls.mean())},
            'zero_frac_diff_gen_minus_score': {f'cpm_quartile{b}': float((zg - zs)[expressed & (bins == b)].mean())
                                                for b in range(4)},
            'zero_frac_diff_fit_minus_score': {f'cpm_quartile{b}': float((zf - zs)[expressed & (bins == b)].mean())
                                                for b in range(4)},
            'mean_abs_zero_frac_diff': {'gen': float(np.abs(zg - zs)[expressed].mean()),
                                        'fit': float(np.abs(zf - zs)[expressed].mean())},
            'mean_logcpm_diff_gen_minus_score': float((mg - ms)[expressed].mean()),
            'mean_logcpm_diff_fit_minus_score': float((mf - ms)[expressed].mean())}


def lognormal_depth(totals):
    """A fitted (parametric) library-size model: log-normal with the pool's log mean and sd. No cell's value is reused."""
    lt = np.log(totals)
    mu, sd = float(lt.mean()), float(lt.std())
    return lambda n, rng: np.exp(rng.normal(mu, sd, size=n))


def kde_depth(totals):
    """(diagnostic, 10-21) A non-parametric depth model: a Gaussian kernel density over log library size, Silverman
    bandwidth -- any shape (B's left-skew), and no cell's total is reused exactly."""
    lt = np.log(totals)
    h = 1.06 * lt.std() * lt.size ** (-0.2)
    return lambda n, rng: np.exp(lt[rng.integers(0, lt.size, size=n)] + rng.normal(0.0, h, size=n))


def make_em(gen, fit):
    """An Emitter for generator `gen`; 'nb_kde' (diagnostic) = nb_lib with the KDE depth model instead of log-normal."""
    base = {'nb': 'nb', 'bootstrap': 'bootstrap', 'nb_lib': 'nb_lib', 'nb_kde': 'nb_lib'}[gen]
    em = Emitter.from_counts(sp.csr_matrix(fit, dtype=np.int32), push=0.6, grade=0.9, base=base, carrier_spread=0.3)
    if gen == 'nb_kde':
        sampler = kde_depth(em.totals)

        def base_cells(target, calls, n, rng):
            # same as Emitter._base_cells for 'nb_lib' except the depth draw: NB at KDE depths, then the common depth
            v = raw_base(em, n, rng, sampler)
            v *= em.depth / np.maximum(v.sum(axis=1, keepdims=True), 1.0)
            return _finish_base(em, v, target, calls, n)
        em._base_cells = base_cells
        em._raw_sampler = sampler
    return em


def challenge_heads(ctx, n_targets, run_dir=None):
    """Production inputs for a released context: per-cell head, bulk x alpha, call priority. Default: r21a's
    (A/B/C); with `run_dir` (a `final_pipeline.py` run, e.g. the real D/E/F build) that run's finished head (dc2/cell,
    else shr/cell, else cell), unscaled bulk times its last calibrated alpha, and its call priority."""
    if run_dir is None:
        alpha = {'A': 1.4029, 'B': 1.4491, 'C': 1.4960}[ctx]
        cell_dir = DATA / 'campaign/20261019/shr_jz/cell'
        bulk_dir = DATA / 'campaign/20261021/r21_v7/bulk'
        prio_dir = DATA / 'campaign/20261019/joint_z_shrjz'
    else:
        run_dir = Path(run_dir)
        rec = json.loads((run_dir / 'pipeline.json').read_text())
        alpha = float(rec['alpha_rounds'][-1]['alpha'][ctx])
        cell_dir = next(d for d in (run_dir / 'dc2/cell', run_dir / 'shr/cell', run_dir / 'cell') if (d / f'{ctx}.npz').exists())
        bulk_dir = run_dir / 'bulk'
        prio_dir = run_dir / 'call_priority'
    cell = np.load(cell_dir / f'{ctx}.npz')
    bulk = np.load(bulk_dir / f'{ctx}.npz')
    prio = np.load(prio_dir / f'{ctx}.npz')
    t = cell['targets'].astype(str)
    assert (bulk['targets'].astype(str) == t).all() and (prio['targets'].astype(str) == t).all()
    k = slice(0, n_targets)
    return (t[k], cell['lfc'][k].astype(np.float64), cell['call_lfc'][k].astype(np.float64),
            bulk['lfc'][k].astype(np.float64) * alpha, prio['priority'][k].astype(np.float64))


def run_challenge(a):
    """Zero-effect stages (S0raw, S0) and, with --with-s3, production emission of r21a's heads (S3), on a challenge
    context's RELEASED controls split into two disjoint random halves (fit / score)."""
    from vcc26 import challenge
    genes = challenge.axis().astype(str)
    C = challenge.controls(a.challenge_context).astype(np.float64).tocsr()
    heads = challenge_heads(a.challenge_context, a.targets if a.targets > 0 else 300, a.run_dir) if a.with_s3 else None
    results = []
    stages = ('S0raw', 'S0', 'S3') if a.with_s3 else ('S0raw', 'S0')
    for seed in map(int, a.seeds.split(',')):
        rs = np.random.default_rng(2000 + seed)
        perm = rs.permutation(C.shape[0])
        n = min(a.pool, C.shape[0] // 2)
        fit, score = C[perm[:n]], C[perm[n:2 * n]]
        per = {}
        for gen in a.generators.split(','):
            em = make_em(gen, fit)
            for stage in stages:
                rng = np.random.default_rng([seed, zlib.crc32(f'{a.challenge_context}/{gen}/{stage}'.encode())])
                target = em.proportions * em.depth * N_CELLS
                calls = {}
                if stage == 'S3':
                    t_, lfc, call_lfc, bulk, prio = heads
                    cpm_fit = np.asarray((sp.diags(1e6 / np.maximum(np.asarray(fit.sum(axis=1)).ravel(), 1)) @ fit)
                                         .mean(axis=0)).ravel()
                    h = {'call_lfc': call_lfc, 'priority': prio}
                    groups = {}
                    for i, tname in enumerate(t_):
                        chosen = production_calls(h, i, cpm_fit > 5.0, cpm_fit ** 0.35, 4000)
                        calls[tname] = chosen
                        groups[tname] = em.generate(lfc[i], chosen, n_cells=N_CELLS, rng=rng, bulk_lfc=bulk[i],
                                                    carriers=16, carrier_depth=1_000_000, carrier_exempt=20)
                elif stage == 'S0raw':
                    sampler = getattr(em, '_raw_sampler', None)
                    groups = {f'null{gi}': raw_base(em, N_CELLS, rng, sampler) for gi in range(N_NULL_GROUPS)}
                else:
                    groups = {f'null{gi}': em._base_cells(target, None, N_CELLS, rng) for gi in range(N_NULL_GROUPS)}
                de = de_counts(groups, score, genes)
                per[(gen, stage)] = (de, groups, calls, set(de['feature'].unique().to_list()))
                print(f'  {a.challenge_context} seed {seed} {gen:9s} {stage}', flush=True)
        keep = set.intersection(*[v[3] for v in per.values()])
        for (gen, stage), (de, groups, calls, _) in per.items():
            vals = list(summarize_de(de, genes, keep, calls if calls else None).values())
            rec = {'context': a.challenge_context, 'seed': seed, 'pool': n, 'generator': gen, 'stage': stage,
                   'genes_tested': len(keep), 'median_n_sig': float(np.median([v['n_sig'] for v in vals])),
                   'median_up_share': float(np.median([v['n_up'] / max(v['n_sig'], 1) for v in vals]))}
            if calls:
                rec['median_sig_in_calls'] = float(np.median([v['n_sig_in_calls'] for v in vals]))
                rec['median_sig_outside_calls'] = float(np.median([v['n_sig_outside_calls'] for v in vals]))
            if stage != 'S3':
                rec['dist'] = distribution_stats(sp.vstack([sp.csr_matrix(g) for g in groups.values()]), fit, score)
            results.append(rec)
            print('RESULT ' + json.dumps({k: v for k, v in rec.items() if k != 'dist'}), flush=True)
        a.out.write_text(json.dumps(results, indent=1))


def run(a):
    if a.challenge_context:
        return run_challenge(a)
    genes, V, E, gv, ge = load_controls()
    h = dict(np.load(HEADS))
    assert (h['genes'].astype(str) == genes).all()
    targets = h['targets'].astype(str)
    use = np.arange(len(targets)) if a.targets <= 0 else np.arange(min(a.targets, len(targets)))
    gens = a.generators.split(',')
    stages = a.stages.split(',')
    results = []
    for seed in map(int, a.seeds.split(',')):
        rs = np.random.default_rng(1000 + seed)
        perm = rs.permutation(E.shape[0])
        half = E.shape[0] // 2
        fitE, scoreE = E[perm[:half]], E[perm[half:2 * half]]
        fitV = V[rs.choice(V.shape[0], size=half, replace=False)]
        for regime, fit in (('same_batch', fitE), ('held_out_batch', fitV)):
            per_regime = {}
            keep = None
            for gen in gens:
                base = 'nb' if gen.startswith('nb') else 'bootstrap'
                em = Emitter.from_counts(sp.csr_matrix(fit, dtype=np.int32), push=0.6, grade=0.9, base=base,
                                         carrier_spread=0.3)
                depth_model = lognormal_depth(em.totals) if gen == 'nb_lib' else None
                cpm_fit = np.asarray((sp.diags(1e6 / np.maximum(np.asarray(fit.sum(axis=1)).ravel(), 1)) @ fit).mean(axis=0)).ravel()
                tested = cpm_fit > 5.0
                power = cpm_fit ** 0.35
                n_calls = int(round(4000 * tested.sum() / 9_892.0))    # DC1's rule: 4,000 x tested / A/B/C mean tested
                for stage in stages:
                    t0 = time.time()
                    rng = np.random.default_rng([seed, zlib.crc32(f'{regime}/{gen}/{stage}'.encode())])
                    groups, calls = {}, {}
                    if stage in ('S0raw', 'S0'):
                        target = em.proportions * em.depth * N_CELLS
                        for gi in range(N_NULL_GROUPS):
                            if stage == 'S0raw':
                                groups[f'null{gi}'] = raw_base(em, N_CELLS, rng, depth_model)
                            else:
                                groups[f'null{gi}'] = base_cells(em, target, None, N_CELLS, rng, depth_model)
                    else:
                        for i in use:
                            t = targets[i]
                            lfc = h['L_base'][i].astype(np.float64)
                            chosen = production_calls(h, i, tested, power, n_calls) if stage in ('S2', 'S3') else None
                            if stage == 'S3':
                                groups[t] = generate_with_carriers(em, lfc, chosen, h['bulk_lfc'][i].astype(np.float64),
                                                                   rng, depth_model)
                            else:
                                q = em.proportions * np.exp2(np.clip(lfc, -8, 8))
                                q /= q.sum()
                                groups[t] = base_cells(em, q * em.depth * N_CELLS, chosen, N_CELLS, rng, depth_model)
                            if chosen is not None:
                                calls[t] = chosen
                    de = de_counts(groups, scoreE, genes)
                    tested_here = set(de['feature'].unique().to_list())
                    per_regime[(gen, stage)] = (de, groups, calls, tested_here)
                    print(f'  seed {seed} {regime:15s} {gen:9s} {stage:5s} emitted+DE {time.time() - t0:.0f}s', flush=True)
            # matched gene coverage: genes tested in every arm of this seed and regime
            keep = set.intersection(*[v[3] for v in per_regime.values()])
            for (gen, stage), (de, groups, calls, _) in per_regime.items():
                summ = summarize_de(de, genes, keep, calls if calls else None)
                vals = list(summ.values())
                rec = {'seed': seed, 'regime': regime, 'generator': gen, 'stage': stage, 'genes_tested': len(keep),
                       'groups': len(vals),
                       'median_n_sig': float(np.median([v['n_sig'] for v in vals])),
                       'median_up_share': float(np.median([v['n_up'] / max(v['n_sig'], 1) for v in vals]))}
                if calls:
                    rec['median_sig_in_calls'] = float(np.median([v['n_sig_in_calls'] for v in vals]))
                    rec['median_sig_outside_calls'] = float(np.median([v['n_sig_outside_calls'] for v in vals]))
                    rec['median_calls'] = float(np.median([v['n_calls'] for v in vals]))
                if stage in ('S0raw', 'S0'):
                    gen_all = sp.vstack([sp.csr_matrix(g) for g in groups.values()])
                    rec['dist'] = distribution_stats(gen_all, fit, scoreE)
                results.append(rec)
                print('RESULT ' + json.dumps({k: v for k, v in rec.items() if k != 'dist'}), flush=True)
            a.out.write_text(json.dumps(results, indent=1))
    return results


def base_cells(em, target, calls, n, rng, depth_model=None):
    """`Emitter._base_cells`, with an optional per-cell depth model for the NB draw (the candidate repair)."""
    if em.base == 'nb' and depth_model is not None:
        v = raw_base(em, n, rng, depth_model)
        return _finish_base(em, v, target, calls, n)
    return em._base_cells(target, calls, n, rng)


def _finish_base(em, v, target, calls, n):
    """The rest of `_base_cells` after the draw (identical code path)."""
    from vcc26.emit import bulk_tilt, match_mean
    v = v * (target.sum() / max(float(v.sum()), 1e-12))
    k = max(1, int(round(em.tail * n)))
    v = match_mean(v, target, k)
    if calls is not None:
        calls = np.asarray(calls, dtype=np.float64)
        beta = np.sign(calls) * em.push
        if em.grade > 0.0:
            chosen = np.nonzero(calls)[0]
            if chosen.size:
                order = np.argsort(-np.abs(calls[chosen]), kind='stable')
                position = np.empty(chosen.size, dtype=np.float64)
                position[order] = np.arange(chosen.size, dtype=np.float64)
                beta[chosen] *= 1.0 - em.grade * (position / max(chosen.size - 1, 1))
        if np.any(beta):
            v = bulk_tilt(v, beta, k)
            v = match_mean(v, target, k)
    return round_columns(v, np.round(target).astype(np.int64))


def generate_with_carriers(em, lfc, calls, bulk_lfc, rng, depth_model=None):
    """Production emission (16 carriers, spread 0.3, exempt 20); with a depth model the NB base draw uses it."""
    if depth_model is None or em.base != 'nb':
        return em.generate(lfc, calls, n_cells=N_CELLS, rng=rng, bulk_lfc=bulk_lfc, carriers=16,
                           carrier_depth=1_000_000, carrier_exempt=20)
    original = em._base_cells

    def patched(target, calls_, n, rng_):
        return _finish_base(em, raw_base(em, n, rng_, depth_model), target, calls_, n)
    em._base_cells = patched
    try:
        return em.generate(lfc, calls, n_cells=N_CELLS, rng=rng, bulk_lfc=bulk_lfc, carriers=16,
                           carrier_depth=1_000_000, carrier_exempt=20)
    finally:
        em._base_cells = original


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--seeds', default='0,1,2')
    p.add_argument('--generators', default='nb,bootstrap')
    p.add_argument('--stages', default='S0raw,S0,S1,S2,S3')
    p.add_argument('--targets', type=int, default=21, help='HepG2 targets used for S1-S3 (0 = all 42)')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--challenge-context', default='', help='zero-effect test on this released context instead (A/B/C)')
    p.add_argument('--pool', type=int, default=2000, help='--challenge-context: cells per fit / score half')
    p.add_argument('--with-s3', action='store_true', help="--challenge-context: also emit production heads (S3)")
    p.add_argument('--run-dir', type=Path, default=None,
                   help='--with-s3: take the heads from this final_pipeline run (the real D/E/F build) instead of r21a')
    a = p.parse_args()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    run(a)
    print('wrote', a.out)


if __name__ == '__main__':
    main()
