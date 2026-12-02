"""H1 end to end: does `Emitter(z_order=True)` raise reach? (bar 2 of the 10-20 reach fix)

The 10-19 H1 study replayed an intended call ORDER straight into the member formulas (`de_ranking_replay.members`), so
it never saw that the emitted cells' p-values follow gene density rather than that order. Here nothing is replayed:
the same H1 per-cell head, calls and priority as production's rule (top 4,000 tested genes by |call_lfc| x CPM^0.35,
ordered by joint public evidence clipped at +-6, grade 0.9, push 0.6, 16 carriers, carrier spread 0.3, bootstrap
base) are emitted from the fixture's VISIBLE controls, once as shipped and once with z_order; the scorer's own
`compute_de` (gpudge) then tests them against the fixture's held-out SCORING controls, and cell_eval2's official
functions score fid / reach / jac / nmae against H1's real DE table. Only the emission differs between the arms.

    python scripts/eval/h1_reach_emission_check.py --out <json>
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from percell_finish import H1_HEAD  # noqa: E402
from vcc26.emit import Emitter  # noqa: E402
from vcc26.provenance import stable_seed  # noqa: E402

DATA = DATA_ROOT
FIXTURE = DATA / 'campaign/20260909/fixtures/H1-fb06efce8856f773'      # same evaluation cells as H1-8b792aeda4504351
REAL = DATA / 'campaign/20261006/cclamp_h1/arms/x20_a12-49935e9f5d77/score/de_real.parquet'
CONSENSUS = DATA / 'campaign/20261019/h1_consensus.npz'
# board anchors (baseline b, replicate r) for reading raw members on the board's scale
ANCHOR = {'fid': (0.51259, 0.80912), 'reach': (0.07875, 0.96620), 'jac': (0.03032, 0.40478), 'nmae': (1.00117, 0.39196)}


def emit(arm, head, controls, prio, tested, power):
    em = Emitter.from_counts(controls, push=0.6, grade=0.9, base='bootstrap', carrier_spread=0.3,
                             z_order=(arm in ('zorder', 'w2')))
    targets = head['targets'].astype(str)
    blocks, stats = [], []
    t0 = time.time()
    for i, t in enumerate(targets):
        call = head['call_lfc'][i].astype(np.float64)
        if 'callscore' in head:      # W3: an alternative call-selection score (already restricted to tested genes)
            ranked = np.where(tested, head['callscore'][i].astype(np.float64), 0.0)
        else:
            ranked = np.where(tested, np.abs(call), 0.0) * power
        top = np.argpartition(-ranked, 4000)[:4000]
        top = top[ranked[top] > 0]
        chosen = np.zeros(call.size)
        chosen[top] = np.sign(call[top]) * ranked[top]
        key = np.lexsort((-np.abs(chosen[top]), -prio[i][top]))
        rank = np.empty(len(top))
        rank[key] = np.arange(len(top), 0, -1, dtype=np.float64)
        chosen[top] = np.sign(chosen[top]) * rank
        rng = np.random.default_rng(stable_seed(0, 'H1', t))
        blocks.append(em.generate(head['lfc'][i].astype(np.float64), chosen, n_cells=400, rng=rng,
                                  bulk_lfc=head['bulk_lfc'][i].astype(np.float64), carriers=16,
                                  carrier_depth=1_000_000, carrier_exempt=20))
        if arm == 'zorder':
            stats.append(dict(em.last_z_order))
        if (i + 1) % 25 == 0:
            print(f'  [{arm}] {i + 1}/{len(targets)} targets, {time.time() - t0:.0f}s', flush=True)
    x = sp.vstack(blocks).tocsr()
    obs = pd.DataFrame({'target_gene': np.repeat(targets, 400)}, index=[f'{arm}_{j}' for j in range(x.shape[0])])
    return ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=head['genes'].astype(str))), stats


def score(pred, scoring_ctrl, de_real, targets):
    from cell_eval2.de import prepare_de, resolve_target_genes
    from cell_eval2.de_compute import compute_de
    from cell_eval2.metrics.de import de_lfc_nmae, de_sig_jaccard
    from cell_eval2.metrics.direction import de_direction_fidelity_yield_raw, de_direction_reach
    comb = ad.concat([pred, scoring_ctrl], join='outer')
    comb.obs['target_gene'] = pd.Categorical(comb.obs['target_gene'].astype(str))
    de = compute_de(comb, backend='auto', groupby='target_gene', reference='non-targeting', mean_calc='arithmetic',
                    epsilon=1e-9, input_type='counts', target_sum=1e6, clip_value=None,
                    filter_gene_min_cpm_cell=5.0, fdr_scope='per_pert', device='cuda')
    if 'gene' in de.columns and 'feature' not in de.columns:
        de = de.rename({'gene': 'feature'})
    res = resolve_target_genes(de_real, list(targets))
    prepared = prepare_de(de, de_real, control='non-targeting', sort_by='abs_log2_fold_change', p_adj_threshold=0.05,
                          nan_lfc_policy='mask', min_abs_log2fc=0.0, target_resolution=res)

    def mean(d):
        v = [x for x in (d.values() if isinstance(d, dict) else [d]) if x is not None and np.isfinite(x)]
        return float(np.mean(v)) if v else float('nan')
    out = {'fid': mean(de_direction_fidelity_yield_raw(prepared)),
           'reach': mean(de_direction_reach(prepared, universe='adjudicated', corrected=False)),
           'jac': mean(de_sig_jaccard(prepared)), 'nmae': mean(de_lfc_nmae(prepared)),
           'n_sig_pred_median': float(de.filter(pl.col('p_adj') < 0.05).group_by('target').len()['len'].median())}
    for m, (b, r) in ANCHOR.items():
        out[f'{m}_scaled'] = (out[m] - b) / (r - b)
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--arms', default='shipped,zorder')
    p.add_argument('--priority-file', type=Path, default=None,
                   help="W2: the model's P(sign right) on the H1 head (`w2_sign_confidence.py h1`), used by arms "
                        "'w2' (with z_order) and 'w2grade' (shipped emission)")
    p.add_argument('--head', type=Path, default=None,
                   help='an alternative H1 head npz (targets, genes, lfc, call_lfc, bulk_lfc[, priority]); with a '
                        "'priority' array it replaces the joint-evidence priority for the non-W2 arms")
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    head = dict(np.load(a.head if a.head is not None else H1_HEAD))
    targets, genes = head['targets'].astype(str), head['genes'].astype(str)
    cons = np.load(CONSENSUS)
    assert (cons['targets'].astype(str) == targets).all() and (cons['genes'].astype(str) == genes).all()
    prio = np.clip(cons['stouffer'].astype(np.float64), -6.0, 6.0)
    if 'priority' in head:
        prio = head['priority'].astype(np.float64)
    visible = ad.read_h5ad(FIXTURE / 'visible.h5ad')
    assert list(visible.var_names) == list(genes), 'fixture axis differs from the H1 head'
    controls = sp.csr_matrix(visible.X, dtype=np.int32)
    del visible
    lib = np.asarray(controls.sum(axis=1)).ravel().astype(np.float64)
    cpm = np.asarray(controls.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
    tested, power = cpm > 5.0, cpm ** 0.35
    ev = ad.read_h5ad(FIXTURE / 'evaluation.h5ad', backed='r')
    mask = ev.obs['target_gene'].astype(str).to_numpy() == 'non-targeting'
    scoring_ctrl = ev[mask].to_memory()
    ev.file.close()
    scoring_ctrl.obs = pd.DataFrame({'target_gene': ['non-targeting'] * scoring_ctrl.n_obs}, index=scoring_ctrl.obs_names)
    de_real = pl.read_parquet(REAL)
    results = {}
    w2prio = None
    if a.priority_file is not None:
        f = np.load(a.priority_file)
        assert (f['targets'].astype(str) == targets).all() and (f['genes'].astype(str) == genes).all()
        w2prio = f['priority'].astype(np.float64)
    for arm in a.arms.split(','):
        use = w2prio if arm.startswith('w2') else prio
        if use is None:
            raise SystemExit(f'arm {arm} needs --priority-file')
        pred, stats = emit(arm, head, controls, use, tested, power)
        results[arm] = score(pred, scoring_ctrl, de_real, targets)
        if stats:
            results[arm]['z_order'] = {k: float(np.median([s[k] for s in stats])) for k in stats[0]}
        print(arm, json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in results[arm].items()}),
              flush=True)
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(results, indent=1))
    if 'shipped' in results:
        s = results['shipped']
        for arm in [x for x in results if x != 'shipped']:
            z = results[arm]
            print(f'\n{arm} - shipped (raw):', {m: round(z[m] - s[m], 5) for m in ('fid', 'reach', 'jac', 'nmae')})
            print(f'{arm} - shipped (board scale):', {m: round(z[f'{m}_scaled'] - s[f'{m}_scaled'], 5)
                                                     for m in ('fid', 'reach', 'jac', 'nmae')})
    print('wrote', a.out)


if __name__ == '__main__':
    main()
