"""DM1 (10-21): which genes to CALL -- a reference-DE membership model on the finished production head.

Production chooses each target's call set (the genes tilted into significance) by |call_lfc| x control CPM^0.35. DM1
replaces only that ranking, at the same budget: genes are ranked by P(the gene is in the reference DE set | features),
learned on public screens' official DE tables. Signs, per-cell sizes (DC2), the order inside the set (joint public
evidence), the bulk channel, the generator (nb_lib) and the seeds are those of the current final default
(`final_nblib_dc2`), so the comparison isolates call selection.

Training rows (per public destination, its finished production head rebuilt exactly as DC2 does -- incumbent, cell
blend, control-PCA, production shared-response rule, everything from the evaluated context's family/lab removed):
every gene tested in the destination (control CPM > 5, measured) for its top targets; label = reference DE (official
table, own gene excluded); negatives subsampled at 15% and weighted 1/0.15; each target's rows weighted to equal total
weight (the scorer averages per target). Features: DC2's set (W2's per-entry features of the finished head + study-
level family votes), which already carries expression (log CPM, detection), |call| percentile and joint evidence.
Ranking only, so no probability calibration is needed. Leakage: same forbidden sets as DC2; `invariance` rebuilds one
table with every forbidden screen perturbed and requires an identical table.

    python scripts/models/dm1_membership.py tables --ctx H1 [--shard i/n]
    python scripts/models/dm1_membership.py invariance --ctx HEPG2 --dest orion_hct116
    python scripts/models/dm1_membership.py heads --ctx H1,HEPG2,JURKAT
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys
import time

import numpy as np
import polars as pl

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import dc2_production_confidence as dc2  # noqa: E402
from vcc26 import challenge  # noqa: E402

DATA = DATA_ROOT
OUT = DATA / 'campaign/20261021/dm1'
DE_CAL = DATA / 'campaign/20261021/de_cal'
NEG_RATE = 0.15


def table(c, dest, outer, n_targets=300, min_sig=10, seed=0):
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    axis = challenge.axis()
    pset = set(challenge.panel())
    banned = dc2.forbidden_for(c, dest, outer)
    tag = w2.DEST_TABLE[dest]
    ref = w2.reference(tag, min_sig)
    genes = np.flatnonzero(c.mask(dest))
    gpos = {gn: i for i, gn in enumerate(axis[genes])}
    rows_d = c.rows(dest)
    nconf = ref.group_by('target').len()
    cand = [t for t in nconf['target'].to_list() if t in rows_d]
    size = dict(zip(nconf['target'].to_list(), nconf['len'].to_list()))
    ev_sources = [s for s in c.screens if s != dest and s not in banned]
    covered = set().union(*[set(c.rows(s)) for s in ev_sources])
    ordered = sorted([t for t in cand if t in pset], key=lambda t: (-size[t], t)) + \
        sorted([t for t in cand if t not in pset], key=lambda t: (-size[t], t))
    ordered = [t for t in ordered if t in covered][:int(n_targets * 1.3)]
    cell, sign, counts, prov = dc2.production_head(c, dest, ordered, banned)
    live_rows = np.abs(cell).sum(axis=1) > 0
    targets = [t for t, ok in zip(ordered, live_rows) if ok][:n_targets]
    if not targets:
        prov.update({'dest': dest, 'outer': outer, 'skipped': 'no live production head'})
        return None, prov
    keep_rows = np.array([ordered.index(t) for t in targets])
    cell, sign = cell[keep_rows][:, genes], sign[keep_rows][:, genes]
    V = sign * np.abs(cell)
    lib = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1)
    cpm_all = np.asarray(counts.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
    nz_all = np.asarray((counts > 0).mean(axis=0)).ravel()
    log_cpm, nonzero, cpm = np.log1p(cpm_all[genes]), nz_all[genes], cpm_all[genes]
    tested = cpm > 5.0
    tidx = {t: i for i, t in enumerate(targets)}
    de = np.zeros(V.shape, dtype=bool)
    r = ref.filter(pl.col('target').is_in(targets))
    rt = np.array([tidx[t] for t in r['target'].to_list()])
    rg = np.array([gpos.get(gn, -1) for gn in r['gene'].to_list()])
    de[rt[rg >= 0], rg[rg >= 0]] = True
    rng = np.random.default_rng(seed)
    # eligible = tested and live (a gene with no predicted sign cannot be called)
    eligible = tested[None, :] & (V != 0)
    sel = eligible & (de | (rng.random(V.shape) < NEG_RATE))
    tt, gg = np.nonzero(sel)
    ev = dc2.evidence_with_families(c, ev_sources, targets, genes)
    cis1k = neighbours(targets, axis, 1_000)[:, genes]
    cis10k = neighbours(targets, axis, 10_000)[:, genes]
    f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt, gg)
    f.update(dc2.family_features(ev, np.sign(V[tt, gg]), tt, gg))
    w = np.where(de[tt, gg], 1.0, 1.0 / NEG_RATE)
    # equal total weight per target
    tot = np.bincount(tt, weights=w, minlength=len(targets))
    w = w / np.maximum(tot[tt], 1e-12) * 1000.0
    tab = pl.DataFrame({'dest': dest, 'target': np.array(targets)[tt], 'gene': axis[genes][gg],
                        'is_de': de[tt, gg].astype(np.int8), 'w': w, 'cpm': cpm[gg], **f})
    prov.update({'dest': dest, 'outer': outer, 'banned': sorted(banned), 'evidence_sources': ev_sources,
                 'targets': len(targets), 'rows': tab.height, 'de_rows': int(de[tt, gg].sum()),
                 'eligible_de_share': float(de[eligible].mean()),
                 'de_genes_eligible_share': float(de[eligible].sum() / max(de.sum(), 1))})
    return tab, prov


def tables(a):
    c = dc2.corpus()
    (OUT / 'tables').mkdir(parents=True, exist_ok=True)
    for outer in a.ctx.split(','):
        dests, _ = dc2.plan(c, dc2.TABLE_ALIAS.get(outer, outer))
        jobs = list(dests)
        if a.shard:
            i, n = (int(x) for x in a.shard.split('/'))
            jobs = jobs[i::n]
        for d in jobs:
            key = dc2.table_key(d, outer, frozenset())
            path = OUT / 'tables' / f'{key}.parquet'
            if path.exists():
                print(f'  {key}: exists', flush=True)
                continue
            t0 = time.time()
            tab, prov = table(c, d, outer)
            prov['seconds'] = round(time.time() - t0)
            (OUT / 'tables' / f'{key}.json').write_text(json.dumps(prov, indent=1, default=str))
            if tab is None:
                print(f'  {key}: SKIPPED -- {prov["skipped"]}', flush=True)
                continue
            tab.write_parquet(path)
            print(f'  {key}: {prov["targets"]} targets, {prov["rows"]} rows ({prov["de_rows"]} DE), '
                  f'{prov["seconds"]}s', flush=True)


def invariance(a):
    c = dc2.corpus()
    outer, dest = a.ctx, a.dest
    names = set(dc2.expand(c, dc2.FORBIDDEN[outer]))
    import w2_sign_confidence as w2
    names |= {w2.DEST_TABLE[n] for n in list(names) if n in w2.DEST_TABLE}
    t1, _ = table(c, dest, outer, n_targets=a.n_targets)
    t1b, _ = table(dc2.corpus(), dest, outer, n_targets=a.n_targets)
    log = []
    with dc2.perturbed(names, log):
        t2, _ = table(dc2.corpus(), dest, outer, n_targets=a.n_targets)
    t1, t1b, t2 = (t.sort(['target', 'gene']) for t in (t1, t1b, t2))
    noise, effect = dc2.max_diff(t1, t1b), dc2.max_diff(t1, t2)
    ok = np.isfinite(noise) and effect <= noise + 1e-9
    rec = {'outer': outer, 'dest': dest, 'forbidden': sorted(names), 'rows': t1.height,
           'max_diff_normal_rebuild': noise, 'max_diff_perturbed': effect, 'passed': bool(ok),
           'forbidden_reads': sorted(set(log))}
    (OUT / 'invariance').mkdir(parents=True, exist_ok=True)
    (OUT / 'invariance' / f'{outer}__{dest}.json').write_text(json.dumps(rec, indent=1))
    print(json.dumps(rec, indent=1))
    if not ok:
        raise SystemExit('INVARIANCE FAILED')


def fit(outer):
    import lightgbm as lgb
    import w2_sign_confidence as w2
    c = dc2.corpus()
    dests, _ = dc2.plan(c, dc2.TABLE_ALIAS.get(outer, outer))
    feats = w2.FEATURES + dc2.FAM_FEATURES
    tabs = []
    for d in dests:
        p = OUT / 'tables' / f'{dc2.table_key(d, outer, frozenset())}.parquet'
        if not p.exists():
            raise SystemExit(f'{outer}: table missing for {d}')
        tabs.append(pl.read_parquet(p))
    tr = pl.concat(tabs)
    params = dict(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=200,
                  colsample_bytree=0.8, verbose=-1)
    model = lgb.LGBMClassifier(**params).fit(tr.select(feats).to_numpy(), tr['is_de'].to_numpy(),
                                             sample_weight=tr['w'].to_numpy())
    return model, feats, {'outer': outer, 'dests': dests, 'rows': tr.height}


def heads(a):
    """P_de for every entry of each outer context's finished head (DC1/DC2 heads.npz), saved as heads_dm1.npz."""
    import pickle
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    import de_calibration_experiment as dc
    c = dc2.corpus()
    axis = challenge.axis()
    apos = {gn: i for i, gn in enumerate(axis)}
    for outer in a.ctx.split(','):
        cache = OUT / f'model_{dc2.TABLE_ALIAS.get(outer, outer)}.pkl'
        if cache.exists():
            model, feats, summary = pickle.loads(cache.read_bytes())
        else:
            model, feats, summary = fit(outer)
            cache.write_bytes(pickle.dumps((model, feats, summary)))
        h = dict(np.load(DE_CAL / outer / 'heads.npz'))
        targets = list(h['targets'].astype(str))
        genes = h['genes'].astype(str)
        _, _, counts = dc.fixture(outer)
        keep = np.array([gn in apos for gn in genes])
        gidx = np.array([apos[gn] for gn in genes[keep]])
        cell = h['c'].astype(np.float64)
        final_sign = np.sign(h['call_lfc'].astype(np.float64))
        V = (final_sign * np.abs(cell))[:, keep]
        banned = dc2.expand(c, dc2.FORBIDDEN[outer])
        sources = [s for s in c.screens if s not in banned]
        ev = dc2.evidence_with_families(c, sources, targets, gidx)
        log_cpm, nonzero, _ = w2.control_stats(counts, np.flatnonzero(keep))
        cis1k = neighbours(targets, axis[gidx], 1_000)
        cis10k = neighbours(targets, axis[gidx], 10_000)
        P = np.zeros(cell.shape)
        for lo in range(0, len(targets), 25):
            hi = min(lo + 25, len(targets))
            tt, gg = np.meshgrid(np.arange(lo, hi), np.arange(V.shape[1]), indexing='ij')
            tt, gg = tt.ravel(), gg.ravel()
            f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt, gg)
            f.update(dc2.family_features(ev, np.sign(V[tt, gg]), tt, gg))
            pr = model.predict_proba(np.column_stack([f[k] for k in feats]))[:, 1].reshape(hi - lo, V.shape[1])
            block = np.zeros((hi - lo, cell.shape[1]))
            block[:, keep] = np.where(V[lo:hi] != 0, pr, 0.0)
            P[lo:hi] = block
        np.savez_compressed(DE_CAL / outer / 'heads_dm1.npz', P_de=P.astype(np.float32))
        summary.update({'mean_P_live': float(P[cell != 0].mean())})
        (OUT / f'fit_{outer}.json').write_text(json.dumps(summary, indent=1, default=str))
        print(outer, json.dumps(summary, default=str)[:600], flush=True)


# ---------------------------------------------------------------- DM3 (pre-registered 10-22 05:05)
AGREE_RATE = 0.15
DM3_W_FID = 1.28          # (span_jac / span_fid) x (U / n_pred) = (0.37446 / 0.29653) x ~1.016
DM3_PRIOR_DE = 120.0      # expected reference-DE genes per target in a 400-cell Arc reference (H1 fixture median)
OUT3 = DATA / 'campaign/20261022/dm3'


def table3(c, dest, outer, n_targets=300, min_sig=10, seed=0):
    """All-gene sign-agreement table: 15% of each target's tested live genes, label = sign(final call) == sign(real
    lfc) from the destination's official table (every tested gene has one). Same head and leak rules as `table`."""
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    axis = challenge.axis()
    pset = set(challenge.panel())
    banned = dc2.forbidden_for(c, dest, outer)
    tag = w2.DEST_TABLE[dest]
    ref = w2.reference(tag, min_sig)
    genes = np.flatnonzero(c.mask(dest))
    gpos = {gn: i for i, gn in enumerate(axis[genes])}
    rows_d = c.rows(dest)
    nconf = ref.group_by('target').len()
    cand = [t for t in nconf['target'].to_list() if t in rows_d]
    size = dict(zip(nconf['target'].to_list(), nconf['len'].to_list()))
    ev_sources = [s for s in c.screens if s != dest and s not in banned]
    covered = set().union(*[set(c.rows(s)) for s in ev_sources])
    ordered = sorted([t for t in cand if t in pset], key=lambda t: (-size[t], t)) + \
        sorted([t for t in cand if t not in pset], key=lambda t: (-size[t], t))
    ordered = [t for t in ordered if t in covered][:int(n_targets * 1.3)]
    cell, sign, counts, prov = dc2.production_head(c, dest, ordered, banned)
    live_rows = np.abs(cell).sum(axis=1) > 0
    targets = [t for t, ok in zip(ordered, live_rows) if ok][:n_targets]
    if not targets:
        prov.update({'dest': dest, 'outer': outer, 'skipped': 'no live production head'})
        return None, prov
    keep_rows = np.array([ordered.index(t) for t in targets])
    cell, sign = cell[keep_rows][:, genes], sign[keep_rows][:, genes]
    V = sign * np.abs(cell)
    lib = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1)
    cpm_all = np.asarray(counts.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
    nz_all = np.asarray((counts > 0).mean(axis=0)).ravel()
    log_cpm, nonzero, cpm = np.log1p(cpm_all[genes]), nz_all[genes], cpm_all[genes]
    tested = cpm > 5.0
    tidx = {t: i for i, t in enumerate(targets)}
    full = (pl.scan_parquet(w2.SIG / f'{tag}.de.parquet')
            .filter(pl.col('target').is_in(targets) & (pl.col('target') != pl.col('gene')))
            .select('target', 'gene', 'log2_fold_change', 'sig').collect())
    gidx = np.array([gpos.get(gn, -1) for gn in full['gene'].to_list()])
    ok = gidx >= 0
    trow = np.array([tidx[t] for t in full['target'].to_list()])[ok]
    Lr = np.full(V.shape, np.nan)
    Lr[trow, gidx[ok]] = full['log2_fold_change'].to_numpy()[ok]
    de = np.zeros(V.shape, dtype=bool)
    de[trow, gidx[ok]] = full['sig'].to_numpy()[ok].astype(bool)
    rng = np.random.default_rng(seed)
    eligible = tested[None, :] & (V != 0) & np.isfinite(Lr) & (Lr != 0)
    sel = eligible & (rng.random(V.shape) < AGREE_RATE)
    tt, gg = np.nonzero(sel)
    ev = dc2.evidence_with_families(c, ev_sources, targets, genes)
    cis1k = neighbours(targets, axis, 1_000)[:, genes]
    cis10k = neighbours(targets, axis, 10_000)[:, genes]
    f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt, gg)
    f.update(dc2.family_features(ev, np.sign(V[tt, gg]), tt, gg))
    agree = (np.sign(V[tt, gg]) == np.sign(Lr[tt, gg]))
    w = np.ones(tt.size)
    tot = np.bincount(tt, weights=w, minlength=len(targets))
    w = w / np.maximum(tot[tt], 1e-12) * 1000.0
    tab = pl.DataFrame({'dest': dest, 'target': np.array(targets)[tt], 'gene': axis[genes][gg],
                        'agree': agree.astype(np.int8), 'is_de': de[tt, gg].astype(np.int8), 'w': w,
                        'cpm': cpm[gg], **f})
    prov.update({'dest': dest, 'outer': outer, 'banned': sorted(banned), 'evidence_sources': ev_sources,
                 'targets': len(targets), 'rows': tab.height, 'agree_rate': float(agree.mean()),
                 'agree_rate_on_de': float(agree[de[tt, gg]].mean()) if de[tt, gg].any() else None})
    return tab, prov


def tables3(a):
    c = dc2.corpus()
    (OUT3 / 'tables').mkdir(parents=True, exist_ok=True)
    for outer in a.ctx.split(','):
        dests, _ = dc2.plan(c, dc2.TABLE_ALIAS.get(outer, outer))
        jobs = list(dests)
        if a.shard:
            i, n = (int(x) for x in a.shard.split('/'))
            jobs = jobs[i::n]
        for d in jobs:
            key = dc2.table_key(d, outer, frozenset())
            path = OUT3 / 'tables' / f'{key}.parquet'
            if path.exists():
                print(f'  {key}: exists', flush=True)
                continue
            t0 = time.time()
            tab, prov = table3(c, d, outer)
            prov['seconds'] = round(time.time() - t0)
            (OUT3 / 'tables' / f'{key}.json').write_text(json.dumps(prov, indent=1, default=str))
            if tab is None:
                print(f'  {key}: SKIPPED -- {prov["skipped"]}', flush=True)
                continue
            tab.write_parquet(path)
            print(f'  {key}: {prov["targets"]} targets, {prov["rows"]} rows, agree {prov["agree_rate"]:.3f} '
                  f'(on DE {prov["agree_rate_on_de"]}), {prov["seconds"]}s', flush=True)


def invariance3(a):
    import w2_sign_confidence as w2
    c = dc2.corpus()
    outer, dest = a.ctx, a.dest
    names = set(dc2.expand(c, dc2.FORBIDDEN[outer]))
    names |= {w2.DEST_TABLE[n] for n in list(names) if n in w2.DEST_TABLE}
    t1, _ = table3(c, dest, outer, n_targets=a.n_targets)
    t1b, _ = table3(dc2.corpus(), dest, outer, n_targets=a.n_targets)
    log = []
    with dc2.perturbed(names, log):
        t2, _ = table3(dc2.corpus(), dest, outer, n_targets=a.n_targets)
    t1, t1b, t2 = (t.sort(['target', 'gene']) for t in (t1, t1b, t2))
    noise, effect = dc2.max_diff(t1, t1b), dc2.max_diff(t1, t2)
    ok = np.isfinite(noise) and effect <= noise + 1e-9
    rec = {'outer': outer, 'dest': dest, 'forbidden': sorted(names), 'rows': t1.height,
           'max_diff_normal_rebuild': noise, 'max_diff_perturbed': effect, 'passed': bool(ok),
           'forbidden_reads': sorted(set(log))}
    (OUT3 / 'invariance').mkdir(parents=True, exist_ok=True)
    (OUT3 / 'invariance' / f'{outer}__{dest}.json').write_text(json.dumps(rec, indent=1))
    print(json.dumps(rec, indent=1))
    if not ok:
        raise SystemExit('INVARIANCE FAILED')


def fit3(outer):
    import lightgbm as lgb
    import w2_sign_confidence as w2
    c = dc2.corpus()
    dests, _ = dc2.plan(c, dc2.TABLE_ALIAS.get(outer, outer))
    feats = w2.FEATURES + dc2.FAM_FEATURES
    tabs = []
    for d in dests:
        p = OUT3 / 'tables' / f'{dc2.table_key(d, outer, frozenset())}.parquet'
        if not p.exists():
            raise SystemExit(f'{outer}: DM3 table missing for {d}')
        tabs.append(pl.read_parquet(p))
    tr = pl.concat(tabs)
    params = dict(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=200,
                  colsample_bytree=0.8, verbose=-1)
    model = lgb.LGBMClassifier(**params).fit(tr.select(feats).to_numpy(), tr['agree'].to_numpy(),
                                             sample_weight=tr['w'].to_numpy())
    return model, feats, {'outer': outer, 'dests': dests, 'rows': tr.height, 'agree_rate': float(tr['agree'].mean())}


def heads3(a):
    """DM3 call score for each outer context's finished head: 1.28 * P_match + P_de rescaled to 120 per target."""
    import pickle
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    import de_calibration_experiment as dc
    c = dc2.corpus()
    axis = challenge.axis()
    apos = {gn: i for i, gn in enumerate(axis)}
    OUT3.mkdir(parents=True, exist_ok=True)
    for outer in a.ctx.split(','):
        cache = OUT3 / f'model_{dc2.TABLE_ALIAS.get(outer, outer)}.pkl'
        if cache.exists():
            model, feats, summary = pickle.loads(cache.read_bytes())
        else:
            model, feats, summary = fit3(outer)
            cache.write_bytes(pickle.dumps((model, feats, summary)))
        h = dict(np.load(DE_CAL / outer / 'heads.npz'))
        P_de = np.load(DE_CAL / outer / 'heads_dm1.npz')['P_de'].astype(np.float64)
        targets = list(h['targets'].astype(str))
        genes = h['genes'].astype(str)
        _, _, counts = dc.fixture(outer)
        keep = np.array([gn in apos for gn in genes])
        gidx = np.array([apos[gn] for gn in genes[keep]])
        cell = h['c'].astype(np.float64)
        final_sign = np.sign(h['call_lfc'].astype(np.float64))
        V = (final_sign * np.abs(cell))[:, keep]
        banned = dc2.expand(c, dc2.FORBIDDEN[outer])
        sources = [s for s in c.screens if s not in banned]
        ev = dc2.evidence_with_families(c, sources, targets, gidx)
        log_cpm, nonzero, _ = w2.control_stats(counts, np.flatnonzero(keep))
        cis1k = neighbours(targets, axis[gidx], 1_000)
        cis10k = neighbours(targets, axis[gidx], 10_000)
        Pm = np.zeros(cell.shape)
        for lo in range(0, len(targets), 25):
            hi = min(lo + 25, len(targets))
            tt, gg = np.meshgrid(np.arange(lo, hi), np.arange(V.shape[1]), indexing='ij')
            tt, gg = tt.ravel(), gg.ravel()
            f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt, gg)
            f.update(dc2.family_features(ev, np.sign(V[tt, gg]), tt, gg))
            pr = model.predict_proba(np.column_stack([f[k] for k in feats]))[:, 1].reshape(hi - lo, V.shape[1])
            block = np.zeros((hi - lo, cell.shape[1]))
            block[:, keep] = np.where(V[lo:hi] != 0, pr, 0.0)
            Pm[lo:hi] = block
        cpm = dc.cpm_of(counts)
        eligible = (cpm > 5.0)[None, :] & (cell != 0)
        tot = np.where(eligible, P_de, 0.0).sum(axis=1, keepdims=True)
        P_de_scaled = np.where(eligible, P_de * DM3_PRIOR_DE / np.maximum(tot, 1e-12), 0.0)
        S3 = np.where(eligible, DM3_W_FID * Pm + P_de_scaled, 0.0)
        np.savez_compressed(DE_CAL / outer / 'heads_dm3.npz', S3=S3.astype(np.float32), P_match=Pm.astype(np.float32),
                            P_de_scaled=P_de_scaled.astype(np.float32))
        summary.update({'mean_P_match_eligible': float(Pm[eligible].mean()),
                        'mean_P_de_scaled_eligible': float(P_de_scaled[eligible].mean()),
                        'p99_P_de_scaled': float(np.quantile(P_de_scaled[eligible], 0.99))})
        (OUT3 / f'fit_{outer}.json').write_text(json.dumps(summary, indent=1, default=str))
        print(outer, json.dumps(summary, default=str)[:600], flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('step', choices=['tables', 'invariance', 'heads', 'tables3', 'invariance3', 'heads3'])
    p.add_argument('--ctx', default='H1')
    p.add_argument('--dest', default='orion_hct116')
    p.add_argument('--shard', default='')
    p.add_argument('--n-targets', type=int, default=300)
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    {'tables': tables, 'invariance': invariance, 'heads': heads, 'tables3': tables3, 'invariance3': invariance3,
     'heads3': heads3}[a.step](a)


if __name__ == '__main__':
    main()
