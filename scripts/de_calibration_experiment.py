"""DC1 (10-21): production-matched DE calibration -- where l1opt's sign confidence comes from.

Production sizes every per-cell DE entry with l1opt: |lfc| = kappa * q_tau(|real lfc| given DE, expression decile),
tau = (p - 0.5) / p, where p = P(our sign is right | the gene is DE) is read from a table FITTED ON THE H1 FIXTURE
(|c| decile x joint public-evidence bin). The final contexts are new cell lines, so that table is applied out of
sample there. Candidate: p from the W2 sign-confidence model -- LightGBM on public screens' official DE tables, trained
leak-free (the evaluated context's family/lab removed from the training destinations AND from every source, the 10-21
fold rebuild), mapped through an isotonic calibration fitted on out-of-fold predictions. Everything else is
production's rule and identical between the arms: the same raw head, signs, generic, call set, call order, bulk
channel, generator and seeds. Only the per-cell sizes differ.

Contexts, both with real held-out cells and the official six-member scorer (tier-A flow):
  H1     fixture H1-fb06efce8856f773, 150 targets, 400-cell references. The production table was fitted HERE, so the
         baseline is in-sample on H1 and the comparison is tilted toward it.
  HEPG2  fixture hepg2_100 (Nadig HepG2, held-out batches), 42 targets, 100 cells each, 9,024 genes. Independent for
         both arms: Nadig HepG2 and Nadig Jurkat (same study) are removed from every source and from W2's training.

The raw per-cell head is rebuilt for both contexts with production's construction (`export_effects` incumbent, then
`cell_blend_effects` mu 0.75 / se-shrink 2.0 with production's line boosts minus the evaluated screens, then
`percell_finish` control-PCA 100/0.5/0.2 on the fixture's visible controls). Arms: base_nb (production, NB generator =
the final default), cand_nb (W2 p), base_boot (production with bootstrap: the generator comparison on these contexts).

    python scripts/de_calibration_experiment.py tables     # W2 training tables for HEPG2 (Nadig removed)
    python scripts/de_calibration_experiment.py heads --ctx H1,HEPG2
    python scripts/de_calibration_experiment.py score --ctx H1,HEPG2 --arms base_nb,cand_nb,base_boot
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace
import argparse
import csv
import hashlib
import json
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from vcc26 import challenge  # noqa: E402
import vcc26.pooled_fusion as pf  # noqa: E402
from vcc26.pooled_fusion import fuse, load_source, se_shrink  # noqa: E402
from vcc26.provenance import stable_seed  # noqa: E402

DATA = Path.home() / 'vcc-data'
OUT = DATA / 'campaign/20261021/de_cal'
W2_OUT = DATA / 'campaign/20261021/w2'
PROD_EFFECTS_CFG = DATA / 'submissions/20260929_cap_grade/effects/config.json'
H1_GENERIC = DATA / 'campaign/20261008/codex_generic_h1/generics.npz'
CONTEXTS = {
    'H1': dict(fixture=DATA / 'campaign/20260909/fixtures/H1-fb06efce8856f773', held_out='H1',
               w2_test='vcc2025_h1_full',
               # production for an H1-like context: STEM_SOURCES boosts; the evaluated screen itself is dropped
               boosts={'kolf2026': 1.0, 'whitehead_h1': 4.0}, drop={'vcc2025_h1_full'},
               # the jz table was fitted with the H1 family excluded from the joint evidence: same here
               jz_exclude={'vcc2025_h1_full', 'whitehead_h1'},
               shr=('whitehead_h1', 0.5)),            # production: same-line generic at 0.5 (other-lab H1)
    'HEPG2': dict(fixture=DATA / 'campaign/20260911/fixtures/hepg2_100', held_out='hepg2',
                  w2_test=None,
                  # production would add nadig_hepg2 at 2 (DepMap line boost): dropped to keep the context independent
                  boosts={}, drop={'nadig_hepg2', 'nadig_jurkat'},
                  jz_exclude={'nadig_hepg2', 'nadig_jurkat'},
                  shr=None),   # production's plan with HepG2's own screens hidden: Hepatoblastoma, not a carcinoma -> none
    # DC2 (10-21): Jurkat official-test view (20 targets, 100 cells, held-out batches) -- additional evidence only
    'JURKAT': dict(fixture=DATA / 'campaign/20261008/jurkat_fusion_program/official_test/fixture_test20',
                   held_out='JURKAT', w2_test=None,
                   # production: DepMap line boost nadig_jurkat 2 and the same-line Nadig generic -- both dropped to keep
                   # the context independent; T-ALL is not a carcinoma -> no generic
                   boosts={}, drop={'nadig_hepg2', 'nadig_jurkat'},
                   jz_exclude={'nadig_hepg2', 'nadig_jurkat'},
                   shr=None),
}
KAPPA = 1.15
CALLS_ABC = 4000


def fixture(ctx):
    fx = CONTEXTS[ctx]['fixture']
    targets = json.loads((fx / 'manifest.json').read_text())['targets']
    vis = ad.read_h5ad(fx / 'visible.h5ad')
    if not (vis.obs['target_gene'].astype(str) == 'non-targeting').all():
        raise ValueError('visible data holds treated cells')
    genes = vis.var_names.to_numpy().astype(str)
    counts = sp.csr_matrix(vis.X, dtype=np.float64)
    return list(map(str, targets)), genes, counts


def cpm_of(counts):
    depth = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1.0)
    return np.asarray((sp.diags(1e6 / depth) @ counts).mean(axis=0)).ravel()


def joint_z(targets, exclude):
    """`abc_call_consensus.py --joint-z` for these targets over every corpus screen not in `exclude` (full axis)."""
    from xcontext_entry_model_v5 import source_profile
    from xcontext_gate import Corpus
    c = Corpus(DATA / 'corpus_xctx')
    axis = challenge.axis()
    genes = np.arange(len(axis))
    zsum = np.zeros((len(targets), len(axis)))
    ncov = np.zeros((len(targets), len(axis)))
    for s in c.screens:
        if s in exclude:
            continue
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 5:
            continue
        A, B = c.halves(s, mine, genes)
        sm = c.mask(s)
        M = (A + B) / 2
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        D = A - B
        D[:, ~sm] = 0.0
        _, cells = source_profile(s)
        n_t = np.array([cells.get(t, np.nan) for t in mine])
        nbar = np.nanmean(n_t) if np.isfinite(n_t).any() else 1.0
        n_t = np.where(np.isfinite(n_t) & (n_t > 0), n_t, nbar)
        v = (D.astype(np.float64) ** 2 / 4.0 * (n_t / nbar)[:, None]).mean(axis=0)
        sig = np.sqrt(v[None, :] * (nbar / n_t)[:, None])
        z = np.divide(M, sig, out=np.zeros(M.shape), where=sig > 0)
        rows = np.array([targets.index(t) for t in mine])
        zsum[rows] += np.clip(z, -6, 6)
        ncov[rows] += sig > 0
        print(f'    jz {s:26s} {len(mine):4d} targets', flush=True)
    return zsum, ncov


def raw_head(ctx, targets, genes, counts):
    """Production's per-cell head construction on the fixture (full axis first, as production, then the fixture genes)."""
    from vcc26.hybrid import HybridPredictor
    from blend_bulk_abc import control_pca_smooth
    from cell_blend_effects import WEIGHTS, blend
    spec = CONTEXTS[ctx]
    axis = challenge.axis()
    apos = {g: i for i, g in enumerate(axis)}
    keep = np.array([g in apos for g in genes])
    ix = np.array([apos.get(g, 0) for g in genes])
    share = np.asarray(counts.sum(axis=0)).ravel()
    share = share / share.sum()
    p_full = np.zeros(len(axis))
    p_full[ix[keep]] = share[keep]
    p_full /= p_full.sum()
    cfg = json.loads(PROD_EFFECTS_CFG.read_text())['identity']['config']
    inc_full = HybridPredictor(cfg, held_out=spec['held_out']).predict(targets, p_full)
    weights = dict(WEIGHTS)
    weights.update(spec['boosts'])
    for name in spec['drop']:
        weights.pop(name, None)
    pf.SPACE.update(kind='ratio', eps_cpm=5.0)
    sources = [se_shrink(load_source(n, targets, axis, center=True), 2.0) for n in weights if weights[n] > 0]
    fused = fuse(sources, weights, len(targets), len(axis))[0]
    cell_full = blend(inc_full, fused, 0.75)
    c = np.zeros((len(targets), len(genes)))
    c[:, keep] = cell_full[:, ix[keep]]
    inc = np.zeros((len(targets), len(genes)))
    inc[:, keep] = inc_full[:, ix[keep]]
    c = control_pca_smooth(c, counts, targets, genes, 100, 0.5, 0.2)
    return c, inc, weights


def w2_tables_hepg2():
    """W2 training tables for the HEPG2 run: every W2 destination rebuilt with Nadig HepG2/Jurkat removed as sources."""
    import w2_sign_confidence as w2
    from xcontext_gate import Corpus
    c = Corpus(DATA / 'corpus_xctx')
    axis = challenge.axis()
    pset = set(challenge.panel())
    a = SimpleNamespace(n_targets=300, min_sig=10)
    out_dir = W2_OUT / 'folds'
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = {}
    for d, tag in w2.DEST_TABLE.items():
        src = sorted(s for s in c.allowed_sources(d) if s not in CONTEXTS['HEPG2']['drop'])
        key = f'{d}__{hashlib.md5("|".join(src).encode()).hexdigest()[:8]}'
        out = out_dir / f'{key}.parquet'
        paths[d] = out
        if out.exists():
            print(f'{key}: exists', flush=True)
            continue
        print(f'\n{key}: {d} from {len(src)} sources', flush=True)
        table = w2.build_table(c, d, tag, src, a, axis, pset)
        table.write_parquet(out)
        print(f'  rows {table.height}, sign accuracy {float(table["y"].mean()):.3f}, wrote {out}', flush=True)
    return paths


def training_tables(ctx):
    import w2_sign_confidence as w2
    from xcontext_gate import Corpus
    if ctx in ('HEPG2', 'JURKAT'):         # same forbidden set (both Nadig screens)
        return w2_tables_hepg2()
    c = Corpus(DATA / 'corpus_xctx')
    test = CONTEXTS[ctx]['w2_test']
    return {d: W2_OUT / 'folds' / f'{w2.fold_key(c, d, test)[1]}.parquet'
            for d in w2.train_dests(c, test, list(w2.DEST_TABLE))}


def fit_sign_model(paths):
    """LightGBM as W2 (same params, 1/n_conf weights) + isotonic map from leave-one-destination-out predictions."""
    import lightgbm as lgb
    from sklearn.isotonic import IsotonicRegression
    import w2_sign_confidence as w2
    params = dict(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=200,
                  colsample_bytree=0.8, verbose=-1)
    tabs = {d: pl.read_parquet(p, columns=w2.FEATURES + ['y', 'n_conf']) for d, p in paths.items()}
    oof_p, oof_y, oof_w, per_dest = [], [], [], {}
    for d in tabs:
        tr = pl.concat([tabs[x] for x in tabs if x != d])
        m = lgb.LGBMClassifier(**params).fit(tr.select(w2.FEATURES).to_numpy(), tr['y'].to_numpy(),
                                             sample_weight=1.0 / tr['n_conf'].to_numpy())
        pr = m.predict_proba(tabs[d].select(w2.FEATURES).to_numpy())[:, 1]
        oof_p.append(pr)
        oof_y.append(tabs[d]['y'].to_numpy())
        oof_w.append(1.0 / tabs[d]['n_conf'].to_numpy())
        per_dest[d] = {'mean_p': float(pr.mean()), 'acc': float(tabs[d]['y'].mean())}
        print(f'    oof {d:26s} mean p {pr.mean():.3f} vs sign accuracy {tabs[d]["y"].mean():.3f}', flush=True)
    iso = IsotonicRegression(y_min=0.0, y_max=1.0, out_of_bounds='clip').fit(
        np.concatenate(oof_p), np.concatenate(oof_y), sample_weight=np.concatenate(oof_w))
    tr = pl.concat(list(tabs.values()))
    model = lgb.LGBMClassifier(**params).fit(tr.select(w2.FEATURES).to_numpy(), tr['y'].to_numpy(),
                                             sample_weight=1.0 / tr['n_conf'].to_numpy())
    return model, iso, per_dest


def sign_confidence(ctx, targets, genes, counts, c):
    """Calibrated P(sign(c) is right | DE) for every entry of the head (0.5 where c == 0)."""
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    from xcontext_gate import Corpus
    paths = training_tables(ctx)
    print(f'  W2 training destinations for {ctx}: {sorted(paths)}', flush=True)
    model, iso, per_dest = fit_sign_model(paths)
    corpus = Corpus(DATA / 'corpus_xctx')
    axis = challenge.axis()
    apos = {g: i for i, g in enumerate(axis)}
    keep = np.array([g in apos for g in genes])
    gidx = np.array([apos[g] for g in genes[keep]])
    if ctx in ('HEPG2', 'JURKAT'):
        sources = [s for s in corpus.screens if s not in CONTEXTS[ctx]['drop']]
    else:
        sources = corpus.allowed_sources(CONTEXTS[ctx]['w2_test'])
    ev = w2.evidence(corpus, sources, targets, gidx)
    log_cpm, nonzero, _ = w2.control_stats(counts, np.flatnonzero(keep))
    V = c[:, keep]
    cis1k = neighbours(targets, axis[gidx], 1_000)
    cis10k = neighbours(targets, axis[gidx], 10_000)
    tt, gg = np.meshgrid(np.arange(V.shape[0]), np.arange(V.shape[1]), indexing='ij')
    f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt.ravel(), gg.ravel())
    X = np.column_stack([f[k] for k in w2.FEATURES])
    raw = model.predict_proba(X)[:, 1]
    p_keep = iso.predict(raw).reshape(V.shape)
    P = np.full(c.shape, 0.5)
    P[:, keep] = np.where(V != 0, p_keep, 0.5)
    info = {'sources': sources, 'train': sorted(paths), 'oof': per_dest,
            'mean_raw_p_live': float(raw.reshape(V.shape)[V != 0].mean()),
            'mean_cal_p_live': float(p_keep[V != 0].mean())}
    return P, info


def l1opt_from_p(c_rows, ex, cal, p, kappa, tested, eps=0.01):
    """`percell_finish.l1opt` with p supplied (no |c|-decile or jz table): same tau map, quantile table and kappa."""
    nb = int(cal['nbins'])
    nz = c_rows != 0
    sign = np.sign(c_rows)
    tau = np.clip((p - 0.5) / np.maximum(p, 1e-9), 0, 1)
    eb = np.clip(np.digitize(ex, cal['eedges'][1:-1]), 0, nb - 1)
    qi = np.clip(np.round(tau * 100).astype(int), 0, 100)
    mag = cal['qtab'][eb[None, :].repeat(len(c_rows), 0), qi]
    out = np.where(nz, sign * np.maximum(mag * kappa, eps), 0.0)
    out = np.where(tested[None, :], out, c_rows)
    sign = np.where(tested[None, :], sign, np.sign(c_rows))
    return out, sign


def heads(a):
    from percell_finish import h1_calibration, h1_jz_table, l1opt
    from build_s12_effects import add_generic
    cal = h1_calibration()
    acc_jz = h1_jz_table()
    for ctx in a.ctx.split(','):
        t0 = time.time()
        spec = CONTEXTS[ctx]
        root = OUT / ctx
        root.mkdir(parents=True, exist_ok=True)
        targets, genes, counts = fixture(ctx)
        print(f'\n== {ctx}: {len(targets)} targets x {len(genes)} genes, {counts.shape[0]} visible controls', flush=True)
        c, inc, weights = raw_head(ctx, targets, genes, counts)
        print(f'  raw head built ({time.time() - t0:.0f}s); sources {weights}', flush=True)
        cpm = cpm_of(counts)
        tested = cpm > 5.0
        ex = np.log10(cpm + 1e-9)
        axis = challenge.axis()
        apos = {g: i for i, g in enumerate(axis)}
        keep = np.array([g in apos for g in genes])
        ix = np.array([apos.get(g, 0) for g in genes])
        zs_full, nc_full = joint_z(targets, spec['jz_exclude'])
        zsum = np.zeros(c.shape)
        ncov = np.zeros(c.shape)
        zsum[:, keep] = zs_full[:, ix[keep]]
        ncov[:, keep] = nc_full[:, ix[keep]]
        z_free = zsum / np.sqrt(np.maximum(ncov, 1.0))
        jz = np.sign(c) * z_free
        L_base, sign_base = l1opt(c, ex, cal, kappa=KAPPA, tested=tested, jz=jz, acc_jz=acc_jz)
        P, pinfo = sign_confidence(ctx, targets, genes, counts, c)
        L_cand, sign_cand = l1opt_from_p(c, ex, cal, P, KAPPA, tested)
        assert np.array_equal(sign_base, sign_cand), 'signs must not differ between the arms'
        C = sign_base * np.abs(c)
        if spec['shr'] is not None:
            name, strength = spec['shr']
            with np.load(H1_GENERIC) as g:
                if not np.array_equal(g['genes'].astype(str), genes):
                    raise ValueError('generic axis differs from the fixture')
                direction = g[name].astype(np.float64)
            Lb, Cb, info_b = add_generic(L_base, C, direction, strength, np.array(targets), genes)
            Lc, Cc, info_c = add_generic(L_cand, C, direction, strength, np.array(targets), genes)
            assert np.array_equal(Cb, Cc)
            L_base, L_cand, C = Lb, Lc, Cb
            print(f'  shared response {name} @ {strength}: sign flips {info_b["sign_flip_fraction_live"]:.4f}', flush=True)
        prio = np.clip(np.sign(C) * z_free, -6, 6)
        live = (c != 0) & tested[None, :]
        rel = np.abs(L_cand[live]) / np.maximum(np.abs(L_base[live]), 1e-12)
        meta = {'ctx': ctx, 'targets': len(targets), 'genes': len(genes), 'tested': int(tested.sum()),
                'sources': weights, 'w2': pinfo, 'jz_exclude': sorted(spec['jz_exclude']),
                'live_tested_entries': int(live.sum()),
                'mean_abs_lfc_live': {'base': float(np.abs(L_base[live]).mean()), 'cand': float(np.abs(L_cand[live]).mean())},
                'size_ratio_cand_over_base_quantiles': np.quantile(rel, [0.1, 0.25, 0.5, 0.75, 0.9]).tolist(),
                'seconds': round(time.time() - t0)}
        np.savez_compressed(root / 'heads.npz', targets=np.array(targets), genes=genes, c=c.astype(np.float32),
                            L_base=L_base.astype(np.float32), L_cand=L_cand.astype(np.float32),
                            call_lfc=C.astype(np.float32), priority=prio.astype(np.float32),
                            bulk_lfc=inc.astype(np.float32), P=P.astype(np.float32))
        (root / 'heads.json').write_text(json.dumps(meta, indent=1))
        print(json.dumps({k: v for k, v in meta.items() if k not in ('sources', 'w2')}), flush=True)


def calls_for(ctx, tested):
    """4,000 calls on A/B/C's axis; elsewhere the same SHARE of tested genes (the fixture axes are smaller)."""
    if ctx == 'H1':
        return CALLS_ABC
    ref = np.mean([int((cpm_of(challenge.controls(x).astype(np.float64)) > 5.0).sum()) for x in ('A', 'B', 'C')])
    return int(round(CALLS_ABC * tested.sum() / ref))


def emit(ctx, arm, h, counts, genes, seed=0):
    """`build_from_effects.build_context`'s emit branch on the fixture's visible controls (production settings)."""
    from vcc26.emit import Emitter
    base = 'bootstrap' if arm.endswith('_boot') else ('nb_lib' if arm.endswith('_nblib') else 'nb')
    # dm1 arms: DC2 sizes (the current final default) with calls chosen by the DM1 membership model
    lfc = h['L_cand2'] if (arm.startswith('cand2') or arm.startswith('dm1')) else \
        (h['L_cand'] if arm.startswith('cand') else h['L_base'])
    gen = Emitter.from_counts(sp.csr_matrix(counts, dtype=np.int32), push=0.6, grade=0.9, base=base, carrier_spread=0.3)
    cpm = cpm_of(counts)
    tested = cpm > 5.0
    power = cpm ** 0.35
    n_calls = calls_for(ctx, tested)
    targets = h['targets'].astype(str)
    blocks = []
    t0 = time.time()
    for i, t in enumerate(targets):
        rng = np.random.default_rng(stable_seed(seed, ctx, t))
        row = h['call_lfc'][i].astype(np.float64)
        if arm.startswith('dm1'):
            ranked = np.where(tested & (row != 0), h['P_de'][i].astype(np.float64), 0.0)
        else:
            ranked = np.where(tested, np.abs(row), 0.0) * power
        top = np.argpartition(-ranked, min(n_calls, ranked.size - 1))[:n_calls]
        top = top[ranked[top] > 0]
        chosen = np.zeros(len(genes))
        chosen[top] = np.sign(row[top]) * ranked[top]
        pr = h['priority'][i][top].astype(np.float64)
        key = np.lexsort((-np.abs(chosen[top]), -pr))
        rank = np.empty(len(top))
        rank[key] = np.arange(len(top), 0, -1, dtype=np.float64)
        chosen[top] = np.sign(chosen[top]) * rank
        blocks.append(gen.generate(lfc[i].astype(np.float64), chosen, n_cells=400, rng=rng,
                                   bulk_lfc=h['bulk_lfc'][i].astype(np.float64), carriers=16,
                                   carrier_depth=1_000_000, carrier_exempt=20))
        if (i + 1) % 50 == 0:
            print(f'  [{ctx} {arm}] {i + 1}/{len(targets)} targets, {time.time() - t0:.0f}s', flush=True)
    x = sp.vstack(blocks).tocsr().astype(np.float32)
    obs = pd.DataFrame({'target_gene': pd.Categorical(np.repeat(targets, 400))},
                       index=[f'{ctx}_{arm}_{j:07d}' for j in range(x.shape[0])])
    return ad.AnnData(X=x, obs=obs, var=pd.DataFrame(index=genes)), n_calls


RAW = {'pds_cosine': 'pds', 'expr_mse_unbiased_capped_norm': 'mse', 'de_wilcoxon_lfc_nmae': 'nmae',
       'de_wilcoxon_direction_fidelity_yield_raw': 'fid', 'de_wilcoxon_direction_reach_raw': 'reach',
       'de_wilcoxon_sig_jaccard': 'jac'}


def raw_values(run_dir):
    agg = Path(run_dir) / 'agg_results.csv'
    if not agg.exists():
        agg = sorted(Path(run_dir).glob('*agg*.csv'))[0]
    out = {}
    with open(agg) as f:
        rows = list(csv.DictReader(f))
    # agg_results: one row per statistic ('mean', ...) with metric columns, or long format
    for r in rows:
        if r.get('statistic', r.get('', '')) in ('mean',):
            for k, short in RAW.items():
                if k in r and r[k] not in ('', None):
                    out[short] = float(r[k])
    if not out:
        for r in rows:
            if r.get('metric') in RAW:
                for col in ('mean', 'value'):
                    if r.get(col) not in ('', None):
                        out[RAW[r['metric']]] = float(r[col])
                        break
    return out


def update_results(path, key, value):
    """Locked read-merge-write: concurrent score processes (one per context) must not drop each other's entries.

    (10-21: DC1's two processes each rewrote one shared results.json from their own start-time copy, and the HEPG2
    entries were lost; `dc1_results.json` was rebuilt from the logs.)"""
    import fcntl
    with open(path.with_suffix('.lock'), 'w') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        cur = json.loads(path.read_text()) if path.exists() else {}
        cur[key] = value
        tmp = path.with_suffix('.tmp')
        tmp.write_text(json.dumps(cur, indent=1))
        tmp.replace(path)
        return cur


def read_results(path):
    return json.loads(path.read_text()) if path.exists() else {}


def score(a):
    from vcc26.evalx.campaign import bridge_controls
    from vcc26.evalx.tierA import build_bundle, run_pred, scale_scores
    res_path = OUT / f'results_{a.tag}.json'
    if a.tag == 'dc1':
        raise SystemExit('DC1 is closed (FAILED, frozen in dc1_results.json); use a new --tag')
    results = read_results(res_path)
    for ctx in a.ctx.split(','):
        fx = CONTEXTS[ctx]['fixture']
        scorer = OUT / f'scorer_{ctx}'
        h = dict(np.load(OUT / ctx / 'heads.npz'))
        if (OUT / ctx / 'heads_dc2.npz').exists():
            h.update(dict(np.load(OUT / ctx / 'heads_dc2.npz')))
        if (OUT / ctx / 'heads_dm1.npz').exists():
            h.update(dict(np.load(OUT / ctx / 'heads_dm1.npz')))
        targets, genes, counts = fixture(ctx)
        assert list(h['targets'].astype(str)) == targets and (h['genes'].astype(str) == genes).all()
        bundle = build_bundle(fx / 'evaluation.h5ad', scorer, cache_real=scorer / 'real_cache')
        for arm in a.arms.split(','):
            key = f'{ctx}/{arm}' + (f'@s{a.seed}' if a.seed else '')
            if key in results and not a.force:
                print(f'{key}: cached', results[key].get('overall'), flush=True)
                continue
            t0 = time.time()
            work = OUT / ctx / (arm + (f'_s{a.seed}' if a.seed else ''))
            work.mkdir(parents=True, exist_ok=True)
            pred, n_calls = emit(ctx, arm, h, counts, genes, seed=a.seed)
            pred.write_h5ad(work / 'prediction.h5ad')
            del pred
            bridge_controls(work / 'prediction.h5ad', fx / 'evaluation.h5ad', work / 'scoring.h5ad')
            run_dir = run_pred(work / 'scoring.h5ad', fx / 'evaluation.h5ad', work / 'score',
                               cache_real=scorer / 'real_cache')
            scaled = scale_scores(run_dir, bundle, work / 'scaled.csv')
            value = {**scaled, 'raw': raw_values(run_dir), 'calls': n_calls, 'seconds': round(time.time() - t0)}
            (work / 'scoring.h5ad').unlink(missing_ok=True)
            (work / 'prediction.h5ad').unlink(missing_ok=True)
            results = update_results(res_path, key, value)
            print(f'RESULT {key} ' + json.dumps({k: (round(v, 5) if isinstance(v, float) else v)
                                                 for k, v in results[key].items()}), flush=True)
    results = read_results(res_path)
    for ctx in a.ctx.split(','):
        b = results.get(f'{ctx}/base_nb')
        if not b:
            continue
        for arm in ('cand_nb', 'base_boot'):
            r = results.get(f'{ctx}/{arm}')
            if r:
                print(f'{ctx} {arm} - base_nb: ' + ', '.join(f'{m} {r[m] - b[m]:+.5f}' for m in
                                                            ('overall', 'pds', 'mse', 'nmae', 'fid', 'reach', 'jac')))
    print('wrote', res_path)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('step', choices=['tables', 'heads', 'score'])
    p.add_argument('--ctx', default='H1,HEPG2')
    p.add_argument('--arms', default='base_nb,cand_nb,base_boot')
    p.add_argument('--force', action='store_true')
    p.add_argument('--tag', default='dc2', help="results file results_<tag>.json (DC1 is frozen in dc1_results.json)")
    p.add_argument('--seed', type=int, default=0, help='emission seed (0 = DC1\'s)')
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.step == 'tables':
        w2_tables_hepg2()
    elif a.step == 'heads':
        heads(a)
    else:
        score(a)


if __name__ == '__main__':
    main()
