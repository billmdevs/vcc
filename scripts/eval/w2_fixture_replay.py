"""O2 (ranking 2026-11-02 05:54Z): W2 sign confidence as the call ORDER, replayed on the final-phase fixtures.

W2's GBM is trained on the six corpus destinations' tables (`campaign/20261021/w2/*.parquet`); no final-phase
fixture is in the corpus, so every fixture is leak-free for the model. For each fixture the PRODUCTION head the
production-path harness built (its dc2/cell lfc and its call priority) is scored at the fixture's own reference DE
genes (scorer real_cache, own gene excluded, adj-p < 0.05, finite non-zero lfc):
  * sign accuracy, top-decile purity and replayed raw reach (official rule: walk the reference DE genes in our order,
    deepest prefix with purity >= 0.9, / n_ref; targets averaged) for three orders -- production priority, W2
    P(correct), and the oracle order of the same signs (bound);
  * the scorer's REALISED reach for the arm (results.csv) for comparison: a replay assumes our significance follows
    our order, which the realisation audit says it does only weakly (Spearman ~0.4).
Read-only. Features follow `w2_sign_confidence.features` with V = the production head (as W2-b did on H1).
    w2_fixture_replay.py <out.json>
"""
from __future__ import annotations

from pathlib import Path
import csv
import glob
import json
import sys

import anndata as ad
import numpy as np
import polars as pl
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_v3 import BREADTH  # noqa: E402
from w2_sign_confidence import FEATURES, DEST_TABLE, control_stats, evidence, features, kstar  # noqa: E402
from xcontext_gate import Corpus  # noqa: E402

W2 = Path.home() / 'vcc-data/campaign/20261021/w2'
PP = Path.home() / 'vcc-data/campaign/20261031/prodpath'
AS = Path.home() / 'vcc-data/campaign/20261101/prodpath_astro'
# (name, fixture dir, head run dir, arm whose scorer output is the realised reach)
FIXTURES = [('M13A', PP / 'M13A', PP / 'M13A/runs/P0', PP / 'M13A/runs/P5'),
            ('M13B', PP / 'M13B', PP / 'M13B/runs/P0', PP / 'M13B/runs/P5'),
            ('FIB', PP / 'FIB', PP / 'FIB/runs/P1', PP / 'FIB/runs/P10'),
            ('THPR1', PP / 'THPR1', PP / 'THPR1/runs/P0', PP / 'THPR1/runs/P5'),
            ('THPR2', PP / 'THPR2', PP / 'THPR2/runs/P0', PP / 'THPR2/runs/P5'),
            ('ASTRO', AS / 'both/pp', AS / 'both/pp/runs/A0', AS / 'both/pp/runs/A0_s0')]
CORPUS_NAME = {'viperturb_k562': 'viperturb_k562_filtered'}


def reach_replay(y, key):
    o = np.argsort(-key, kind='stable')
    return kstar(y[o]) / len(y)


def main():
    import lightgbm as lgb
    out = Path(sys.argv[1])
    c = Corpus(Path.home() / 'vcc-data/corpus_xctx')
    axis = challenge.axis()
    tabs = [pl.read_parquet(W2 / f'{d}.parquet') for d in DEST_TABLE if (W2 / f'{d}.parquet').exists()]
    tr = pl.concat(tabs)
    X, y = tr.select(FEATURES).to_numpy(), tr['y'].to_numpy()
    w = 1.0 / tr['n_conf'].to_numpy()
    gbm = lgb.LGBMClassifier(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31,
                             min_child_samples=200, colsample_bytree=0.8, verbose=-1).fit(X, y, sample_weight=w)
    print(f'W2 GBM trained on {len(tabs)} corpus tables, {tr.height} rows', flush=True)
    sources = sorted({CORPUS_NAME.get(n, n) for n in BREADTH} & set(c.screens))
    genes = np.arange(len(axis))
    res = {}
    for name, fx, head_dir, arm_dir in FIXTURES:
        cell_npz = sorted(glob.glob(str(head_dir / 'dc2/cell/*.npz')))
        if not cell_npz:
            print(name, 'no head'); continue
        cell = np.load(cell_npz[0]); ctx = Path(cell_npz[0]).stem
        pr = np.load(head_dir / 'call_priority' / f'{ctx}.npz')
        assert (cell['genes'].astype(str) == axis).all()
        targets = list(cell['targets'].astype(str))
        V = cell['lfc'].astype(np.float64)
        prio = pr['priority'].astype(np.float64)
        vis = ad.read_h5ad(fx / 'fixture/visible.h5ad')
        vn = list(vis.var_names.astype(str))
        X = sp.csr_matrix(vis.X)
        if vn != list(axis):                      # reindex to the challenge axis (absent genes = 0 counts)
            pos = {g: i for i, g in enumerate(axis)}
            cols = np.array([pos.get(g, -1) for g in vn])
            ok = cols >= 0
            X = X[:, np.flatnonzero(ok)].tocoo()
            X = sp.csr_matrix((X.data, (X.row, cols[ok][X.col])), shape=(X.shape[0], len(axis)))
            print(f'   controls reindexed: {int(ok.sum())} of {len(vn)} genes on the axis', flush=True)
        log_cpm, nonzero, cpm = control_stats(X, genes)
        print(f'\n{name} ({ctx}): {len(targets)} targets; evidence from {len(sources)} corpus sources', flush=True)
        ev = evidence(c, sources, targets, genes)
        cis1k = neighbours(targets, axis, 1_000)
        cis10k = neighbours(targets, axis, 10_000)
        tab = sorted(glob.glob(str(fx / 'scorer/real_cache/de_wilcoxon_table-*.parquet')))[0]
        de = pl.read_parquet(tab)
        gcol = 'feature' if 'feature' in de.columns else 'gene'
        lcol = [k for k in de.columns if 'fold' in k.lower() or k.lower() in ('lfc', 'log2fc', 'logfc')][0]
        de = de.filter((pl.col('target') != pl.col(gcol)) & (pl.col('p_adj') < 0.05)
                       & pl.col(lcol).is_finite() & (pl.col(lcol) != 0))
        ti = {t: i for i, t in enumerate(targets)}
        gi = {g: i for i, g in enumerate(axis)}
        de = de.filter(pl.col('target').is_in(targets))
        rt = np.array([ti[t] for t in de['target'].to_list()])
        rg = np.array([gi.get(g, -1) for g in de[gcol].to_list()])
        keep = rg >= 0
        rt, rg, lr = rt[keep], rg[keep], de[lcol].to_numpy()[keep]
        f = features(V, ev, log_cpm, nonzero, cis1k, cis10k, rt, rg)
        Xf = np.column_stack([f[k] for k in FEATURES])
        p = gbm.predict_proba(Xf)[:, 1]
        yy = (np.sign(V[rt, rg]) == np.sign(lr)) & (V[rt, rg] != 0)
        per = {'prio': [], 'w2': [], 'oracle': [], 'acc': [], 'top_prio': [], 'top_w2': [], 'n': []}
        for t in np.unique(rt):
            m = rt == t
            yt = yy[m]
            per['n'].append(int(m.sum())); per['acc'].append(float(yt.mean()))
            per['prio'].append(reach_replay(yt, prio[t, rg[m]]))
            per['w2'].append(reach_replay(yt, p[m]))
            per['oracle'].append(min(1.0, yt.sum() / (0.9 * len(yt))))
            k = max(1, int(round(0.1 * len(yt))))
            per['top_prio'].append(float(yt[np.argsort(-prio[t, rg[m]], kind='stable')[:k]].mean()))
            per['top_w2'].append(float(yt[np.argsort(-p[m], kind='stable')[:k]].mean()))
        realised = np.nan
        rcsv = arm_dir / 'scorework/score/results.csv'
        if not rcsv.exists():
            cand = sorted(glob.glob(str(arm_dir.parent / f'{arm_dir.name}.score.results.csv')))
            rcsv = Path(cand[0]) if cand else rcsv
        if rcsv.exists():
            vals = [float(r['value']) for r in csv.DictReader(open(rcsv))
                    if r['metric'] == 'de_wilcoxon_direction_reach_raw' and r['value'] not in ('', 'nan', 'NaN')]
            realised = float(np.mean(vals)) if vals else np.nan
        d = np.array(per['w2']) - np.array(per['prio'])
        res[name] = {'targets': len(per['n']), 'med_n_ref': float(np.median(per['n'])), 'sign_acc': float(np.mean(per['acc'])),
                     'reach_prio': float(np.mean(per['prio'])), 'reach_w2': float(np.mean(per['w2'])),
                     'reach_oracle': float(np.mean(per['oracle'])), 'top10_prio': float(np.mean(per['top_prio'])),
                     'top10_w2': float(np.mean(per['top_w2'])), 'w2_minus_prio': float(d.mean()),
                     'w2_better_targets': int((d > 0).sum()), 'w2_worse_targets': int((d < 0).sum()),
                     'auc_w2': float(_auc(p, yy)), 'auc_prio': float(_auc(prio[rt, rg], yy)),
                     'realised_reach_arm': realised}
        print(json.dumps(res[name]), flush=True)
    out.write_text(json.dumps(res, indent=1))
    print('wrote', out)


def _auc(score, y):
    from sklearn.metrics import roc_auc_score
    return roc_auc_score(y, score) if 0 < y.mean() < 1 else np.nan


if __name__ == '__main__':
    main()
