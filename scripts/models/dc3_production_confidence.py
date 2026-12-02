"""DC3 (Bill's 10-31 item 7a; pre-registered JOURNAL 10-31 17:14): DC2 retrained on the head production SHIPS.

DC2 (`dc2_production_confidence.py`) learns P(final sign right | DE) from tables built on a head that is not f23a's: the
8 base fusion sources, no VM1 (v7), no DH1 fill, and a shared response only for HCT116. DC3 rebuilds those tables with
f23a's head on every public destination -- breadth (8 base sources + f23a's extra sources + line boosts, minus banned),
DH1 dead-row fill, VM1 (leak-free v7 at 0.3, unmasked), control PCA 100/0.5/0.2, the LG1 generic (blood = K562 + TCELL
+ JURKAT for the K562 destinations, epithelial for the others; own and banned families excluded; 0.4) -- and adds two
features: is_incumbent_zero (the incumbent entry is 0: the head there is fusion / v7 only) and v7_align (sign(head) x
v7 entry / the row's rms over the destination's genes). Folds, labels, LightGBM settings and the isotonic map are
DC2's. Leakage: as DC2 (outer forbidden set + the destination's family / lab out of every input). v7 is trained per
(destination, outer) with the outer's forbidden set and the destination's family / lab out of hosts and sources;
inner calibration folds reuse their destination's outer-fold v7 (stated approximation).

    python scripts/models/dc3_production_confidence.py v7 --ctx H1 [--shard i/n]
    python scripts/models/dc3_production_confidence.py tables --ctx H1 [--shard i/n]
    python scripts/models/dc3_production_confidence.py heads --ctx H1 --heads-suffix _bm0
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import pickle
import sys
import time

import numpy as np
import polars as pl

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
import vcc26.pooled_fusion as pf  # noqa: E402
from vcc26.pooled_fusion import fuse, load_source, se_shrink  # noqa: E402
import dc2_production_confidence as dc2  # noqa: E402

DATA = DATA_ROOT
OUT = DATA / 'campaign/20261031/dc3'
F23A_PIPELINE = DATA / 'campaign/20261023/final_dh_lg_vm/pipeline.json'
NEW_FEATURES = ['is_incumbent_zero', 'v7_align']
BLOOD = ('K562', 'TCELL', 'JURKAT')


def jobs_for(c, outer):
    dests, jobs = dc2.plan(c, dc2.TABLE_ALIAS.get(outer, outer))
    return dests, jobs


def ordered_targets(c, dest, outer, extra, n_targets=300, min_sig=10):
    """DC2 `table()`'s target selection (before the live-head filter) and banned set."""
    import w2_sign_confidence as w2
    banned = dc2.forbidden_for(c, dest, outer) | set(extra)
    if extra:
        banned |= dc2.expand(c, set(extra))
    pset = set(challenge.panel())
    ref = w2.reference(w2.DEST_TABLE[dest], min_sig)
    rows_d = c.rows(dest)
    nconf = ref.group_by('target').len()
    cand = [t for t in nconf['target'].to_list() if t in rows_d]
    size = dict(zip(nconf['target'].to_list(), nconf['len'].to_list()))
    ev_sources = [s for s in c.screens if s != dest and s not in banned]
    covered = set().union(*[set(c.rows(s)) for s in ev_sources])
    ordered = sorted([t for t in cand if t in pset], key=lambda t: (-size[t], t)) + \
        sorted([t for t in cand if t not in pset], key=lambda t: (-size[t], t))
    return [t for t in ordered if t in covered][:int(n_targets * 1.3)], banned, ref, ev_sources


# ---------------------------------------------------------------- leak-free v7 per (destination, outer)

def v7_step(a):
    import torch
    from vcc26.atlas import ATLAS
    from xcontext_entry_model_v2 import expr_profile
    from xcontext_entry_model_v5 import atlas_destination
    from xcontext_entry_model_v6 import build_training, predict, train
    from xcontext_gate import unit
    c = dc2.corpus()
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    axis = challenge.axis()
    all_hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists() and expr_profile(s, np.arange(10)) is not None]
    (OUT / 'v7').mkdir(parents=True, exist_ok=True)
    work = []
    for outer in a.ctx.split(','):
        dests, jobs = jobs_for(c, outer)
        forb = dc2.expand(c, dc2.FORBIDDEN[dc2.TABLE_ALIAS.get(outer, outer)])
        for d in dests:
            tset = []
            for dd, extra in jobs:
                if dd == d:
                    tset += ordered_targets(c, d, outer, extra)[0]
            targets = sorted(set(tset))
            hosts = [s for s in all_hosts if s not in forb]
            srcs = [s for s in c.allowed_sources(d) if s not in forb]
            work.append((outer, d, targets, hosts, srcs))
    if a.shard:
        i, n = (int(x) for x in a.shard.split('/'))
        work = work[i::n]
    models = {}
    for outer, d, targets, hosts, srcs in work:
        path = OUT / 'v7' / f'{dc2.TABLE_ALIAS.get(outer, outer)}__{d}.npz'
        if path.exists():
            print(f'{path.name}: exists', flush=True)
            continue
        t0 = time.time()
        fam, lab = c.screens[d]['family'], c.screens[d]['lab']
        key = (frozenset(h for h in hosts if c.screens[h]['family'] != fam and c.screens[h]['lab'] != lab and h != d),
               frozenset(srcs))
        if key not in models:
            print(f'== v7 for {outer}/{d}: {len(key[0])} hosts, {len(srcs)} sources', flush=True)
            blocks = build_training(c, d, srcs, hosts, 200, 4000, np.random.default_rng(0), dev, codep=True,
                                    use_prod=False, weighted=False)
            models = {key: [train(blocks, 2.0, 0.1, 400, 64, 1e-3, dev, s) for s in (0, 1, 2)]}   # one key cached
            del blocks
            torch.cuda.empty_cache()
        P = predict(c, srcs, targets, np.arange(len(axis)), atlas_destination(d), None, models[key], dev, codep=True)
        Pm = unit(P.astype(np.float64)).mean(axis=0)
        np.savez_compressed(path, targets=np.array(targets), genes=np.asarray(axis).astype(str), pred=Pm.astype(np.float32))
        meta = {'outer': outer, 'dest': d, 'targets': len(targets), 'hosts': sorted(key[0]), 'sources': srcs,
                'covered': int((np.linalg.norm(Pm, axis=1) > 0).sum()), 'seconds': round(time.time() - t0)}
        path.with_suffix('.json').write_text(json.dumps(meta, indent=1))
        print(json.dumps({k: v for k, v in meta.items() if k not in ('hosts', 'sources')}), flush=True)


# ---------------------------------------------------------------- f23a's head on a public destination

def lg1_direction(dest_family, banned_families, genes):
    from crossfamily_generic_official import family_means
    from build_s12_effects import EPITHELIAL_FAMILIES
    group = BLOOD if dest_family in BLOOD else EPITHELIAL_FAMILIES
    fams = [f for f in group if f != dest_family and f not in banned_families]
    fam_genes, means = family_means()
    common = np.mean([means[f] for f in fams], axis=0)
    pos = {g: i for i, g in enumerate(genes)}
    out = np.zeros(len(genes))
    for g, v in zip(fam_genes, common):
        if g in pos:
            out[pos[g]] = v
    return out, ('blood' if group == BLOOD else 'epithelial'), fams


def production_head_f23a(c, dest, targets, banned, v7):
    from vcc26.hybrid import HybridPredictor
    from blend_bulk_abc import control_pca_smooth
    from build_s12_effects import add_generic
    from cell_blend_effects import WEIGHTS, blend, fill_dead_rows, mix_model
    axis = challenge.axis().astype(str)
    counts = dc2.destination_controls(dest)
    share = np.asarray(counts.sum(axis=0)).ravel()
    p = share / share.sum()
    cfg = dict(json.loads(dc2.PROD_EFFECTS_CFG.read_text())['identity']['config'])
    cfg['corpora'] = [k for k in cfg.get('corpora', ['replogle_k562_gwps', 'xatlas_hct116'])
                      if dc2.INCUMBENT_SCREEN[k] not in banned]
    prov = {'incumbent_corpora': list(cfg['corpora'])}
    inc = (HybridPredictor(cfg, held_out=dc2.DEST_LINE.get(dest)).predict(targets, p) if cfg['corpora']
           else np.zeros((len(targets), len(axis))))
    weights = dict(WEIGHTS)
    for item in filter(None, json.loads(F23A_PIPELINE.read_text())['args']['extra_sources'].split(',')):
        name, _, w = item.partition(':')
        weights[name] = float(w)
    weights.update(dc2.LINE_BOOSTS.get(dc2.DEST_LINE[dest], {}))
    weights = {k: v for k, v in weights.items() if k not in banned and v > 0}
    prov['fusion_sources'] = weights
    pf.SPACE.update(kind='ratio', eps_cpm=5.0)
    sources = [se_shrink(load_source(n, targets, axis, center=True), 2.0) for n in weights]
    fused = fuse(sources, weights, len(targets), len(axis))[0]
    cell = blend(inc, fused, 0.75)
    lib = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1)
    cpm_full = np.asarray(counts.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
    cell, filled = fill_dead_rows(cell, inc, fused, cpm_full)
    cell, mixed = mix_model(cell, v7, 0.3)
    prov['dh1_filled'] = int(len(filled))
    prov['vm1_rows'] = int(len(mixed)) if hasattr(mixed, '__len__') else int(mixed)
    cell = control_pca_smooth(cell, counts, targets, axis, 100, 0.5, 0.2)
    calls = np.sign(cell) * np.abs(cell)
    banned_fams = {dc2.fam_lab(c, s)[0] for s in banned}
    direction, group, fams = lg1_direction(c.screens[dest]['family'], banned_fams, axis)
    _, calls, info = add_generic(cell, calls, direction, 0.4, np.array(targets), axis)
    prov['shared_response'] = {'generic': group, 'families': fams, 'strength': 0.4,
                               'sign_flip_fraction_live': info['sign_flip_fraction_live']}
    return cell, np.sign(calls), counts, inc, prov


def new_features(V, inc, v7, rt, rg):
    rms = np.sqrt(np.maximum((v7 ** 2).mean(axis=1), 1e-30))
    return {'is_incumbent_zero': (inc[rt, rg] == 0).astype(np.float64),
            'v7_align': np.sign(V[rt, rg]) * v7[rt, rg] / rms[rt]}


def table3(c, dest, outer, extra=frozenset(), n_targets=300, min_sig=10):
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    axis = challenge.axis()
    ordered, banned, ref, ev_sources = ordered_targets(c, dest, outer, extra, n_targets, min_sig)
    with np.load(OUT / 'v7' / f'{dc2.TABLE_ALIAS.get(outer, outer)}__{dest}.npz') as z:
        vpos = {t: i for i, t in enumerate(z['targets'].astype(str))}
        v7_all = z['pred'].astype(np.float64)
    missing = [t for t in ordered if t not in vpos]
    if missing:
        raise SystemExit(f'{outer}/{dest}: v7 lacks {len(missing)} targets')
    v7 = v7_all[[vpos[t] for t in ordered]]
    cell, sign, counts, inc, prov = production_head_f23a(c, dest, ordered, banned, v7)
    live = np.abs(cell).sum(axis=1) > 0
    targets = [t for t, ok in zip(ordered, live) if ok][:n_targets]
    if not targets:
        prov.update({'dest': dest, 'outer': outer, 'skipped': 'no live production head'})
        return None, prov
    keep_rows = np.array([ordered.index(t) for t in targets])
    genes = np.flatnonzero(c.mask(dest))
    gpos = {gn: i for i, gn in enumerate(axis[genes])}
    cell, sign = cell[keep_rows][:, genes], sign[keep_rows][:, genes]
    inc_d, v7_d = inc[keep_rows][:, genes], v7[keep_rows][:, genes]
    V = sign * np.abs(cell)
    ev = dc2.evidence_with_families(c, ev_sources, targets, genes)
    lib = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1)
    cpm_all = np.asarray(counts.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
    nz_all = np.asarray((counts > 0).mean(axis=0)).ravel()
    log_cpm, nonzero, cpm = np.log1p(cpm_all[genes]), nz_all[genes], cpm_all[genes]
    cis1k = neighbours(targets, axis, 1_000)[:, genes]
    cis10k = neighbours(targets, axis, 10_000)[:, genes]
    r = ref.filter(pl.col('target').is_in(targets))
    tidx = {t: i for i, t in enumerate(targets)}
    rt = np.array([tidx[t] for t in r['target'].to_list()])
    rg = np.array([gpos.get(gn, -1) for gn in r['gene'].to_list()])
    ok = rg >= 0
    rt, rg = rt[ok], rg[ok]
    lr = r['log2_fold_change'].to_numpy()[ok]
    f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, rt, rg)
    f.update(dc2.family_features(ev, np.sign(V[rt, rg]), rt, rg))
    f.update(new_features(V, inc_d, v7_d, rt, rg))
    y = (np.sign(V[rt, rg]) == np.sign(lr)) & (V[rt, rg] != 0)
    tab = pl.DataFrame({'dest': dest, 'target': np.array(targets)[rt], 'gene': axis[genes][rg],
                        'y': y.astype(np.int8), 'cpm': cpm[rg], **f})
    tab = tab.join(tab.group_by('target').len().rename({'len': 'n_conf'}), on='target')
    prov.update({'dest': dest, 'outer': outer, 'banned': sorted(banned), 'evidence_sources': ev_sources,
                 'targets': len(targets), 'rows': tab.height, 'sign_accuracy': float(tab['y'].mean()),
                 'is_incumbent_zero_share': float(tab['is_incumbent_zero'].mean())})
    return tab, prov


def tables_step(a):
    c = dc2.corpus()
    (OUT / 'tables').mkdir(parents=True, exist_ok=True)
    work = []
    for outer in a.ctx.split(','):
        _, jobs = jobs_for(c, outer)
        work += [(outer, d, extra) for d, extra in jobs]
    if a.shard:
        i, n = (int(x) for x in a.shard.split('/'))
        work = work[i::n]
    for outer, d, extra in work:
        key = dc2.table_key(d, outer, extra)
        path = OUT / 'tables' / f'{key}.parquet'
        if path.exists() or (path.with_suffix('.json').exists()
                             and 'skipped' in json.loads(path.with_suffix('.json').read_text())):
            print(f'{key}: exists', flush=True)
            continue
        t0 = time.time()
        tab, prov = table3(c, d, outer, extra)
        prov['extra_banned'] = sorted(extra)
        prov['seconds'] = round(time.time() - t0)
        path.with_suffix('.json').write_text(json.dumps(prov, indent=1, default=str))
        if tab is None:
            print(f'{key}: SKIPPED', flush=True)
            continue
        tab.write_parquet(path)
        print(f'{key}: {prov["targets"]} targets, {prov["rows"]} rows, sign accuracy {prov["sign_accuracy"]:.3f}, '
              f'incumbent-zero share {prov["is_incumbent_zero_share"]:.3f}, {prov["seconds"]}s', flush=True)


# ---------------------------------------------------------------- fit (DC2's procedure) and apply to the fixture heads

def fit3(outer):
    import lightgbm as lgb
    from sklearn.isotonic import IsotonicRegression
    import w2_sign_confidence as w2
    c = dc2.corpus()
    alias = dc2.TABLE_ALIAS.get(outer, outer)
    dests, _ = dc2.plan(c, alias)
    feats = w2.FEATURES + dc2.FAM_FEATURES + NEW_FEATURES
    params = dict(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=200,
                  colsample_bytree=0.8, verbose=-1)

    def load(d, extra):
        path = OUT / 'tables' / f'{dc2.table_key(d, alias, extra)}.parquet'
        return pl.read_parquet(path) if path.exists() else None
    outer_tabs = {d: load(d, frozenset()) for d in dests}
    dests = [d for d in dests if outer_tabs[d] is not None]
    if len(dests) < 2:
        raise SystemExit(f'{outer}: fewer than 2 outer tables')
    outer_tabs = {d: outer_tabs[d] for d in dests}
    oof_p, oof_y, oof_w, rel = [], [], [], {}
    for di in dests:
        sib = frozenset(dc2.expand(c, {di}))
        train = [t for t in (load(d, sib) for d in dests if d not in sib) if t is not None]
        if not train:
            rel[di] = {'dropped': True}
            continue
        tr = pl.concat(train)
        m = lgb.LGBMClassifier(**params).fit(tr.select(feats).to_numpy(), tr['y'].to_numpy(),
                                             sample_weight=1.0 / tr['n_conf'].to_numpy())
        te = outer_tabs[di]
        pr = m.predict_proba(te.select(feats).to_numpy())[:, 1]
        oof_p.append(pr)
        oof_y.append(te['y'].to_numpy())
        oof_w.append(1.0 / te['n_conf'].to_numpy())
        rel[di] = {'mean_p': float(pr.mean()), 'acc': float(te['y'].mean()), 'trained_on_tables': len(train)}
        print(f'  inner OOF {di:26s} mean p {pr.mean():.3f} vs accuracy {te["y"].mean():.3f}', flush=True)
    iso = IsotonicRegression(y_min=0.0, y_max=1.0, out_of_bounds='clip').fit(
        np.concatenate(oof_p), np.concatenate(oof_y), sample_weight=np.concatenate(oof_w))
    tr = pl.concat(list(outer_tabs.values()))
    model = lgb.LGBMClassifier(**params).fit(tr.select(feats).to_numpy(), tr['y'].to_numpy(),
                                             sample_weight=1.0 / tr['n_conf'].to_numpy())
    imp = dict(zip(feats, model.booster_.feature_importance('gain').tolist()))
    return model, iso, feats, {'outer': outer, 'dests': dests, 'oof': rel, 'gain_importance': imp}


def heads_step(a):
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    from percell_finish import h1_calibration
    import de_calibration_experiment as dc
    cal = h1_calibration()
    c = dc2.corpus()
    axis = challenge.axis()
    apos = {gn: i for i, gn in enumerate(axis)}
    for ctx in a.ctx.split(','):
        alias = dc2.TABLE_ALIAS.get(ctx, ctx)
        cache = OUT / f'model_DC3_{alias}.pkl'
        if cache.exists():
            model, iso, feats, summary = pickle.loads(cache.read_bytes())
        else:
            model, iso, feats, summary = fit3(alias)
            cache.write_bytes(pickle.dumps((model, iso, feats, summary)))
        h = dict(np.load(dc.OUT / ctx / f'heads{a.heads_suffix}.npz'))
        meta = json.loads((dc.OUT / ctx / f'heads{a.heads_suffix}.json').read_text())
        targets = list(h['targets'].astype(str))
        genes = h['genes'].astype(str)
        _, _, counts = dc.fixture(ctx)
        keep = np.array([gn in apos for gn in genes])
        gidx = np.array([apos[gn] for gn in genes[keep]])
        cell = h['c'].astype(np.float64)
        final_sign = np.sign(h['call_lfc'].astype(np.float64))
        V = (final_sign * np.abs(cell))[:, keep]
        inc = h['bulk_lfc'].astype(np.float64)[:, keep]
        with np.load(Path(meta['v7']['dir']) / f'{ctx}.npz') as z:
            assert list(z['targets'].astype(str)) == targets
            v7 = z['pred'].astype(np.float64)[:, gidx]
        banned = dc2.expand(c, dc2.FORBIDDEN[ctx])
        sources = [s for s in c.screens if s not in banned]
        ev = dc2.evidence_with_families(c, sources, targets, gidx)
        log_cpm, nonzero, _ = w2.control_stats(counts, np.flatnonzero(keep))
        cis1k = neighbours(targets, axis[gidx], 1_000)
        cis10k = neighbours(targets, axis[gidx], 10_000)
        tt, gg = np.meshgrid(np.arange(V.shape[0]), np.arange(V.shape[1]), indexing='ij')
        tt, gg = tt.ravel(), gg.ravel()
        f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt, gg)
        f.update(dc2.family_features(ev, np.sign(V[tt, gg]), tt, gg))
        f.update(new_features(V, inc, v7, tt, gg))
        raw = model.predict_proba(np.column_stack([f[k] for k in feats]))[:, 1].reshape(V.shape)
        p = np.full(cell.shape, 0.5)
        p[:, keep] = np.where(V != 0, iso.predict(raw.ravel()).reshape(V.shape), 0.5)
        cpm = dc.cpm_of(counts)
        tested = cpm > 5.0
        ex = np.log10(cpm + 1e-9)
        nb = int(cal['nbins'])
        tau = np.clip((p - 0.5) / np.maximum(p, 1e-9), 0, 1)
        eb = np.clip(np.digitize(ex, cal['eedges'][1:-1]), 0, nb - 1)
        mag = cal['qtab'][eb[None, :].repeat(len(cell), 0), np.clip(np.round(tau * 100).astype(int), 0, 100)]
        live = cell != 0
        L = np.where(live & tested[None, :], final_sign * np.maximum(mag * dc.KAPPA, 0.01), final_sign * np.abs(cell))
        L = np.where(live, L, 0.0)
        assert np.array_equal(np.sign(L)[live], np.sign(h['L_base'].astype(np.float64))[live]), 'sizes only'
        with np.load(dc.OUT / ctx / f'heads{a.heads_suffix}_dc2.npz') as z2:
            L2 = z2['L_cand2'].astype(np.float64)
            P2 = z2['P2'].astype(np.float64)
        lt = live & tested[None, :]
        summary.update({'ctx': ctx, 'heads_suffix': a.heads_suffix, 'v7_dir': meta['v7']['dir'],
                        'mean_p_live_tested': {'dc2': float(P2[lt].mean()), 'dc3': float(p[lt].mean())},
                        'corr_p_dc2_dc3': float(np.corrcoef(P2[lt], p[lt])[0, 1]),
                        'mean_abs_lfc_live_tested': {'dc2': float(np.abs(L2[lt]).mean()), 'dc3': float(np.abs(L[lt]).mean())}})
        np.savez_compressed(dc.OUT / ctx / f'heads{a.heads_suffix}_dc3.npz', L_cand3=L.astype(np.float32),
                            P3=p.astype(np.float32))
        (OUT / f'heads_{ctx}{a.heads_suffix}.json').write_text(json.dumps(summary, indent=1, default=str))
        print(ctx, json.dumps({k: v for k, v in summary.items() if k not in ('oof', 'gain_importance')}, default=str),
              flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('step', choices=['v7', 'tables', 'heads', 'plan'])
    p.add_argument('--ctx', default='H1')
    p.add_argument('--shard', default='')
    p.add_argument('--heads-suffix', default='')
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.step == 'plan':
        c = dc2.corpus()
        for outer in a.ctx.split(','):
            dests, jobs = jobs_for(c, outer)
            print(outer, dests, len(jobs))
    else:
        {'v7': v7_step, 'tables': tables_step, 'heads': heads_step}[a.step](a)


if __name__ == '__main__':
    main()
