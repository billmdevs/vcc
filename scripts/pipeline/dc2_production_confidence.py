"""DC2 (10-21): DC1 revised -- sign confidence learned on the EXACT finished production head, leak-free folds.

DC1 (FAILED, frozen in campaign/20261021/de_cal/dc1_results.json) used W2's confidence model, trained on an
identity-fusion predictor, with isotonic folds that leaked. DC2 changes only how p (= P(our final sign is right | the
gene is DE)) is learned; it is used exactly where DC1 used it (l1opt's per-cell sizes; signs, calls, order, bulk,
generator unchanged).

Training tables: for every public destination with an official DE table, the production per-cell head is rebuilt on
that screen's top targets -- incumbent export (its corpora minus the destination's family/lab), cell blend mu 0.75 /
se-shrink 2.0 with production's line boosts, control-PCA 100/0.5/0.2 on the destination's own controls, then the
production shared-response rule with the destination's own family hidden (HCT116 -> epithelial generic at 0.4 from
the other epithelial families; the others -> none) -- and labelled by whether its FINAL sign (after the shared
response) agrees with the official DE table. Features: W2's per-entry set computed on that finished head, plus
study-level evidence (screens of one family collapsed to one vote: covering families, families agreeing / disagreeing
at |z| > 2, family-level Stouffer z), because related screens are not independent replication.

Leakage rules (per outer context X with forbidden set E_X; H1: the H1 family; HepG2/Jurkat: both Nadig screens):
  * every training table for X is built with E_X removed from fusion sources, evidence, incumbent corpora and the
    epithelial generic;
  * inner calibration fold i (held-out destination d_i) trains on tables that ALSO remove d_i's family/lab;
  * `invariance`: rebuilding a table with every forbidden screen's arrays randomly perturbed must give an identical
    table (any read of a forbidden array is logged as well).
Probabilities: LightGBM (W2's settings) fitted on the outer tables; an isotonic map fitted separately on the pooled
inner out-of-fold predictions.

    python scripts/pipeline/dc2_production_confidence.py tables --ctx H1 [--shard i/n]
    python scripts/pipeline/dc2_production_confidence.py invariance --ctx HEPG2 --dest orion_hct116
    python scripts/pipeline/dc2_production_confidence.py heads --ctx H1,HEPG2,JURKAT
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace
import os
import argparse
import hashlib
import json
import sys
import time

import numpy as np
import polars as pl
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
import vcc26.pooled_fusion as pf  # noqa: E402
from vcc26.pooled_fusion import fuse, load_source, se_shrink  # noqa: E402

DATA = DATA_ROOT
OUT = DATA / 'campaign/20261021/dc2'
DE_CAL = DATA / 'campaign/20261021/de_cal'
PROD_EFFECTS_CFG = DATA / 'submissions/20260929_cap_grade/effects/config.json'
# VCC_CORPUS_DIR (10-31, item 6): a corpus overlay for source-addition experiments; unset = production's corpus
CORPUS = Path(os.environ.get('VCC_CORPUS_DIR', DATA / 'corpus_xctx'))
# outer contexts: the screens whose data may not reach any training input (family/lab expansion applied)
FORBIDDEN = {'H1': {'vcc2025_h1_full', 'whitehead_h1'},
             'HEPG2': {'nadig_hepg2', 'nadig_jurkat'},
             'JURKAT': {'nadig_hepg2', 'nadig_jurkat'},
             'JURKAT32': {'nadig_hepg2', 'nadig_jurkat'},     # LG1 (10-22): Jurkat validation view
             # DM4o-for-non-blood confirmation (10-22): fresh adherent views; expand() adds the family/lab
             'RPE1': {'replogle_rpe1'},
             'HEK293T': {'orion_hek293t'},
             # the final contexts are new data: every public screen may train the model (inner calibration folds still
             # remove each held-out destination's family/lab)
             'FINAL': set()}
DEST_LINE = {'orion_hct116': 'HCT116', 'orion_hek293t': 'HEK293T', 'replogle_k562_gwps': 'K562',
             'replogle_k562_essential': 'K562', 'replogle_rpe1': 'RPE1', 'vcc2025_h1_full': 'H1'}
# production's shared-response rule with the destination's own family hidden (DepMap: HCT116 colon adenocarcinoma ->
# epithelial; HEK293T, RPE1 non-cancer, K562 CML, H1 stem with its own family hidden -> none)
DEST_SHR = {'orion_hct116': ('epithelial', 0.4)}
INCUMBENT_SCREEN = {'replogle_k562_gwps': 'replogle_k562_gwps', 'xatlas_hct116': 'orion_hct116'}
LINE_BOOSTS = {'HCT116': {'orion_hct116': 4}, 'HEK293T': {'orion_hek293t': 4}, 'RPE1': {'replogle_rpe1': 2},
               'K562': {'replogle_k562_gwps': 2, 'viperturb_k562': 2},
               'H1': {'kolf2026': 1, 'whitehead_h1': 4, 'vcc2025_h1_full': 4}}
EPITHELIAL_FAMILIES = ('HCT116', 'HEK293T', 'HEPG2', 'RPE1', 'TELOHAEC')
FAM_FEATURES = ['fam_cov', 'fam_agree2', 'fam_disagree2', 'fam_jz']


def corpus():
    from xcontext_gate import Corpus
    return Corpus(CORPUS)


def fam_lab(c, name):
    from panel_screen_combo import FAMILY
    if name in c.screens:
        return c.screens[name]['family'], c.screens[name]['lab']
    if name in FAMILY:
        return FAMILY[name]
    raise KeyError(f'no family/lab for {name}')


def expand(c, names):
    """Every screen (corpus or atlas source we use) sharing a family or lab with any of `names`."""
    if not names:
        return set()
    fams = {fam_lab(c, n)[0] for n in names}
    labs = {fam_lab(c, n)[1] for n in names}
    pool = set(c.screens) | {'viperturb_k562'}
    return {s for s in pool if fam_lab(c, s)[0] in fams or fam_lab(c, s)[1] in labs} | set(names)


def forbidden_for(c, dest, outer):
    """Screens no input of `dest`'s table may use: its own family/lab (as W2) plus the outer context's set."""
    return expand(c, {dest}) | expand(c, FORBIDDEN[outer])


# ---------------------------------------------------------------- the production head on a public destination

def epithelial_direction_excluding(genes, excluded_families):
    from crossfamily_generic_official import family_means
    bench_genes, means = family_means()
    fams = [f for f in EPITHELIAL_FAMILIES if f not in excluded_families]
    common = np.mean([means[f] for f in fams], axis=0)
    pos = {g: i for i, g in enumerate(genes)}
    out = np.zeros(len(genes))
    for g, v in zip(bench_genes, common):
        if g in pos:
            out[pos[g]] = v
    return out, fams


def destination_controls(dest):
    z = np.load(ATLAS / dest / 'controls.npz')
    return sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape'])).astype(np.float64)


def production_head(c, dest, targets, banned):
    """Production's finished per-cell head for `targets` on `dest`'s controls, nothing from `banned` used."""
    from vcc26.hybrid import HybridPredictor
    from blend_bulk_abc import control_pca_smooth
    from cell_blend_effects import WEIGHTS, blend
    from build_s12_effects import add_generic
    axis = challenge.axis().astype(str)
    counts = destination_controls(dest)
    share = np.asarray(counts.sum(axis=0)).ravel()
    p = share / share.sum()
    cfg = dict(json.loads(PROD_EFFECTS_CFG.read_text())['identity']['config'])
    cfg['corpora'] = [k for k in cfg.get('corpora', ['replogle_k562_gwps', 'xatlas_hct116'])
                      if INCUMBENT_SCREEN[k] not in banned]
    prov = {'incumbent_corpora': list(cfg['corpora'])}
    if cfg['corpora']:
        # held_out is TransferLibrary's guard: it raises if a corpus of the destination's own line is still present
        inc = HybridPredictor(cfg, held_out=DEST_LINE.get(dest)).predict(targets, p)
    else:
        inc = np.zeros((len(targets), len(axis)))
    weights = dict(WEIGHTS)
    weights.update(LINE_BOOSTS.get(DEST_LINE[dest], {}))
    weights = {k: v for k, v in weights.items() if k not in banned and v > 0}
    prov['fusion_sources'] = weights
    pf.SPACE.update(kind='ratio', eps_cpm=5.0)
    sources = [se_shrink(load_source(n, targets, axis, center=True), 2.0) for n in weights]
    fused = fuse(sources, weights, len(targets), len(axis))[0]
    cell = blend(inc, fused, 0.75)
    cell = control_pca_smooth(cell, counts, targets, axis, 100, 0.5, 0.2)
    calls = np.sign(cell) * np.abs(cell)
    shr = DEST_SHR.get(dest)
    if shr is not None:
        banned_fams = {fam_lab(c, s)[0] for s in banned}
        direction, fams = epithelial_direction_excluding(axis, banned_fams)
        _, calls, info = add_generic(cell, calls, direction, shr[1], np.array(targets), axis)
        prov['shared_response'] = {'generic': shr[0], 'strength': shr[1], 'families': fams,
                                   'sign_flip_fraction_live': info['sign_flip_fraction_live']}
    else:
        prov['shared_response'] = None
    return cell, np.sign(calls), counts, prov


# ---------------------------------------------------------------- evidence with study-level (family) collapse

def evidence_with_families(c, sources, targets, genes):
    """W2's evidence sums plus per-family mean z (family = one vote), on `genes` (axis indices)."""
    import w2_sign_confidence as w2
    ev = w2.evidence(c, sources, targets, genes, with_identity=False)
    n, g = len(targets), len(genes)
    fam_sum, fam_cnt = {}, {}
    for s in sources:
        st = w2.source_stack(c, s, targets, genes)
        if st is None:
            continue
        rows, M, z, generic, sm = st
        f = fam_lab(c, s)[0]
        if f not in fam_sum:
            fam_sum[f] = np.zeros((n, g))
            fam_cnt[f] = np.zeros((n, g))
        fam_sum[f][rows] += np.clip(z, -6, 6) * sm[None, :]
        fam_cnt[f][rows] += sm[None, :]
    ev['fam'] = {f: (fam_sum[f], fam_cnt[f]) for f in fam_sum}
    return ev


def family_features(ev, sign, t, g):
    cov = np.zeros(t.size)
    agree = np.zeros(t.size)
    disagree = np.zeros(t.size)
    zs = np.zeros(t.size)
    for f, (S, N) in ev['fam'].items():
        n = N[t, g]
        has = n > 0
        fz = np.where(has, S[t, g] / np.maximum(n, 1.0), 0.0)
        cov += has
        agree += has & (sign * fz > 2)
        disagree += has & (sign * fz < -2)
        zs += fz
    return {'fam_cov': cov, 'fam_agree2': agree, 'fam_disagree2': disagree,
            'fam_jz': np.clip(sign * zs / np.sqrt(np.maximum(cov, 1.0)), -6, 6)}


# ---------------------------------------------------------------- one training table

def table(c, dest, outer, extra_banned=frozenset(), n_targets=300, min_sig=10):
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    axis = challenge.axis()
    pset = set(challenge.panel())
    # the destination itself stays banned as a SOURCE; its own controls and DE table are read directly below as the
    # table's inputs and labels
    banned = forbidden_for(c, dest, outer) | set(extra_banned)
    if extra_banned:
        banned |= expand(c, set(extra_banned))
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
    # (size, name) so ties do not depend on polars' group order, which is not deterministic
    ordered = sorted([t for t in cand if t in pset], key=lambda t: (-size[t], t)) + \
        sorted([t for t in cand if t not in pset], key=lambda t: (-size[t], t))
    ordered = [t for t in ordered if t in covered][:int(n_targets * 1.3)]
    cell, sign, counts, prov = production_head(c, dest, ordered, banned)
    live = np.abs(cell).sum(axis=1) > 0
    targets = [t for t, ok in zip(ordered, live) if ok][:n_targets]
    if not targets:
        # production's head is zero when its incumbent has no allowed corpus (e.g. a K562 destination in the fold that
        # also bans the Orion lab: both incumbent corpora are then forbidden). Production never meets this; the table
        # cannot be built leak-free, so it is skipped and the fold trains on the remaining destinations.
        prov.update({'dest': dest, 'outer': outer, 'banned': sorted(banned), 'skipped': 'no live production head '
                     '(incumbent has no allowed corpus)' if not prov['incumbent_corpora'] else 'no live production head'})
        return None, prov
    keep_rows = np.array([ordered.index(t) for t in targets])
    cell, sign = cell[keep_rows][:, genes], sign[keep_rows][:, genes]
    V = sign * np.abs(cell)
    ev = evidence_with_families(c, ev_sources, targets, genes)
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
    f.update(family_features(ev, np.sign(V[rt, rg]), rt, rg))
    y = (np.sign(V[rt, rg]) == np.sign(lr)) & (V[rt, rg] != 0)
    tab = pl.DataFrame({'dest': dest, 'target': np.array(targets)[rt], 'gene': axis[genes][rg],
                        'y': y.astype(np.int8), 'cpm': cpm[rg], **f})
    tab = tab.join(tab.group_by('target').len().rename({'len': 'n_conf'}), on='target')
    prov.update({'dest': dest, 'outer': outer, 'banned': sorted(banned), 'evidence_sources': ev_sources,
                 'targets': len(targets), 'rows': tab.height, 'sign_accuracy': float(tab['y'].mean())})
    return tab, prov


TABLE_ALIAS = {'JURKAT': 'HEPG2', 'JURKAT32': 'HEPG2'}        # identical forbidden sets -> identical tables
# 10-24 (Bill): leak-free outer fold for the K562 fixture -- every K562 screen out (expand() adds family / lab); never FINAL
FORBIDDEN['K562'] = {'replogle_k562_gwps', 'replogle_k562_essential', 'viperturb_k562'}
# SR-EF (10-23): U-87 MG fixtures are new data no DC2 fit has seen -> production's FINAL model, nothing forbidden
for _c in ('U87MG_F0', 'U87MG_F1', 'THP1_R1', 'THP1_R2'):        # new data: FINAL saw none of it
    TABLE_ALIAS[_c] = 'FINAL'
    FORBIDDEN[_c] = set()


def table_key(dest, outer, extra):
    h = hashlib.md5('|'.join(sorted(extra)).encode()).hexdigest()[:6] if extra else 'outer'
    return f'{TABLE_ALIAS.get(outer, outer)}__{dest}__{h}'


def plan(c, outer):
    """(dest, extra_banned) for the outer tables and every repaired inner calibration fold of `outer`."""
    import w2_sign_confidence as w2
    dests = [d for d in w2.DEST_TABLE if d not in expand(c, FORBIDDEN[outer])]
    jobs = [(d, frozenset()) for d in dests]
    for di in dests:
        sib = expand(c, {di})
        for d in dests:
            if d not in sib:
                jobs.append((d, frozenset(sib)))
    seen, out = set(), []
    for d, extra in jobs:
        k = table_key(d, outer, extra)
        if k not in seen:
            seen.add(k)
            out.append((d, extra))
    return dests, out


def tables(a):
    c = corpus()
    (OUT / 'tables').mkdir(parents=True, exist_ok=True)
    for outer in a.ctx.split(','):
        dests, jobs = plan(c, outer)
        if a.shard:
            i, n = (int(x) for x in a.shard.split('/'))
            jobs = jobs[i::n]
        print(f'{outer}: destinations {dests}; {len(jobs)} tables in this shard', flush=True)
        for d, extra in jobs:
            key = table_key(d, outer, extra)
            path = OUT / 'tables' / f'{key}.parquet'
            if path.exists():
                print(f'  {key}: exists', flush=True)
                continue
            t0 = time.time()
            if (OUT / 'tables' / f'{key}.json').exists() and 'skipped' in json.loads((OUT / 'tables' / f'{key}.json').read_text()):
                print(f'  {key}: skipped earlier', flush=True)
                continue
            tab, prov = table(c, d, outer, extra)
            prov['extra_banned'] = sorted(extra)
            prov['seconds'] = round(time.time() - t0)
            (OUT / 'tables' / f'{key}.json').write_text(json.dumps(prov, indent=1, default=str))
            if tab is None:
                print(f'  {key}: SKIPPED -- {prov["skipped"]}', flush=True)
                continue
            tab.write_parquet(path)
            print(f'  {key}: {prov["targets"]} targets, {prov["rows"]} rows, sign accuracy '
                  f'{prov["sign_accuracy"]:.3f}, {prov["seconds"]}s', flush=True)


# ---------------------------------------------------------------- leakage invariance check

@contextmanager
def perturbed(names, log):
    """Every array read from a forbidden screen's files (np.load / parquet / Corpus.halves) is perturbed and logged."""
    import xcontext_gate
    real_load, real_scan, real_read = np.load, pl.scan_parquet, pl.read_parquet
    real_halves = xcontext_gate.Corpus.halves
    rng = np.random.default_rng(12345)

    def hit(path):
        sp_ = str(path)
        return next((n for n in names if f'/{n}/' in sp_ or f'/{n}.' in sp_ or sp_.endswith(n)), None)

    class Wrapped:
        def __init__(self, z, name):
            self._z, self._name = z, name
            self.files = getattr(z, 'files', None)

        def __getitem__(self, k):
            v = self._z[k]
            if isinstance(v, np.ndarray) and v.dtype.kind == 'f':
                log.append(f'np.load {self._name}:{k}')
                return v * rng.uniform(0.5, 1.5, size=v.shape).astype(v.dtype)
            return v

        def __enter__(self):
            return self

        def __exit__(self, *e):
            close = getattr(self._z, 'close', None)
            if close:
                close()

        def __getattr__(self, k):
            return getattr(self._z, k)

    def load(path, *args, **kw):
        z = real_load(path, *args, **kw)
        name = hit(path)
        if name is None:
            return z
        log.append(f'np.load {path}')
        if isinstance(z, np.ndarray):
            return z * rng.uniform(0.5, 1.5, size=z.shape) if z.dtype.kind == 'f' else z
        return Wrapped(z, name)

    def scan(path, *args, **kw):
        if hit(path):
            log.append(f'parquet {path}')
            return real_scan(path, *args, **kw).with_columns(pl.col(pl.Float64) * 1.37)
        return real_scan(path, *args, **kw)

    def read(path, *args, **kw):
        if hit(path):
            log.append(f'parquet {path}')
            return real_read(path, *args, **kw).with_columns(pl.col(pl.Float64) * 1.37)
        return real_read(path, *args, **kw)

    def halves(self, s, targets, genes):
        A, B = real_halves(self, s, targets, genes)
        if s in names:
            log.append(f'halves {s}')
            return A * 1.37 + 0.1, B * 0.61 - 0.1
        return A, B
    np.load, pl.scan_parquet, pl.read_parquet = load, scan, read
    xcontext_gate.Corpus.halves = halves
    try:
        yield
    finally:
        np.load, pl.scan_parquet, pl.read_parquet = real_load, real_scan, real_read
        xcontext_gate.Corpus.halves = real_halves


def max_diff(t1, t2):
    """Largest absolute difference between two tables (inf if their shape, columns or keys differ)."""
    if t1.shape != t2.shape or t1.columns != t2.columns:
        return float('inf')
    worst = 0.0
    for col in t1.columns:
        a, b = t1[col], t2[col]
        if a.dtype.is_numeric():
            x, y = a.to_numpy().astype(np.float64), b.to_numpy().astype(np.float64)
            if np.isnan(x).any() or np.isnan(y).any():
                if not np.array_equal(np.isnan(x), np.isnan(y)):
                    return float('inf')
                x, y = np.nan_to_num(x), np.nan_to_num(y)
            worst = max(worst, float(np.abs(x - y).max()) if x.size else 0.0)
        elif not a.equals(b):
            return float('inf')
    return worst


def invariance(a):
    """Rebuild one training table three times: twice normally (run-to-run noise) and once with every forbidden
    screen's arrays perturbed. The perturbed build must differ from the normal one by no more than the noise."""
    import w2_sign_confidence as w2
    c = corpus()
    outer, dest = a.ctx, a.dest
    names = set(expand(c, FORBIDDEN[outer]))
    names |= {w2.DEST_TABLE[n] for n in list(names) if n in w2.DEST_TABLE}     # their DE-table tags too
    t1, _ = table(c, dest, outer, n_targets=a.n_targets)
    t1b, _ = table(corpus(), dest, outer, n_targets=a.n_targets)
    log = []
    with perturbed(names, log):
        t2, _ = table(corpus(), dest, outer, n_targets=a.n_targets)
    t1, t1b, t2 = (t.sort(['target', 'gene']) for t in (t1, t1b, t2))
    noise, effect = max_diff(t1, t1b), max_diff(t1, t2)
    # a build that is not reproducible cannot pass (10-21: the first run 'passed' with inf <= inf)
    ok = np.isfinite(noise) and effect <= noise + 1e-9
    rec = {'outer': outer, 'dest': dest, 'forbidden': sorted(names), 'rows': t1.height,
           'max_diff_normal_rebuild': noise, 'max_diff_perturbed': effect, 'passed': bool(ok),
           'forbidden_reads': sorted(set(log))}
    (OUT / 'invariance').mkdir(parents=True, exist_ok=True)
    (OUT / 'invariance' / f'{outer}__{dest}.json').write_text(json.dumps(rec, indent=1))
    print(json.dumps(rec, indent=1))
    if not ok:
        raise SystemExit('INVARIANCE FAILED: a forbidden screen reached a training input')


# ---------------------------------------------------------------- model, calibration, candidate heads

def fit(outer):
    import lightgbm as lgb
    from sklearn.isotonic import IsotonicRegression
    import w2_sign_confidence as w2
    c = corpus()
    dests, _ = plan(c, TABLE_ALIAS.get(outer, outer))
    feats = w2.FEATURES + FAM_FEATURES
    params = dict(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=200,
                  colsample_bytree=0.8, verbose=-1)
    def load(d, extra):
        path = OUT / 'tables' / f'{table_key(d, outer, extra)}.parquet'
        return pl.read_parquet(path) if path.exists() else None
    outer_tabs = {d: load(d, frozenset()) for d in dests}
    missing = [d for d, t in outer_tabs.items() if t is None]
    unbuildable = [d for d in missing if 'skipped' in json.loads(
        (OUT / 'tables' / f'{table_key(d, outer, frozenset())}.json').read_text() or '{}')] \
        if all((OUT / 'tables' / f'{table_key(d, outer, frozenset())}.json').exists() for d in missing) else []
    if missing and (sorted(unbuildable) != sorted(missing) or len(dests) - len(missing) < 2):
        raise SystemExit(f'{outer}: outer tables missing for {missing}')
    if missing:
        # 10-22 (HEK293T outer: the Orion lab forbidden leaves the K562 destinations' incumbent with no allowed corpus):
        # destinations whose outer table is UNBUILDABLE (recorded as skipped) are dropped, if >= 2 remain
        print(f'  {outer}: dropping unbuildable destinations {missing}', flush=True)
        dests = [d for d in dests if d not in missing]
        outer_tabs = {d: outer_tabs[d] for d in dests}
    oof_p, oof_y, oof_w, rel = [], [], [], {}
    for di in dests:
        sib = frozenset(expand(c, {di}))
        train = {d: load(d, sib) for d in dests if d not in sib}
        skipped = sorted(d for d, t in train.items() if t is None)
        train = [t for t in train.values() if t is not None]
        if not train:
            print(f'  inner OOF {di}: no buildable training table -- fold dropped', flush=True)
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
        rel[di] = {'mean_p': float(pr.mean()), 'acc': float(te['y'].mean()), 'trained_on_tables': len(train),
                   'skipped_unbuildable': skipped, 'by_decile': reliability(pr, te['y'].to_numpy())}
        print(f'  inner OOF {di:26s} mean p {pr.mean():.3f} vs accuracy {te["y"].mean():.3f}', flush=True)
    P, Y, W = np.concatenate(oof_p), np.concatenate(oof_y), np.concatenate(oof_w)
    iso = IsotonicRegression(y_min=0.0, y_max=1.0, out_of_bounds='clip').fit(P, Y, sample_weight=W)
    tr = pl.concat(list(outer_tabs.values()))
    model = lgb.LGBMClassifier(**params).fit(tr.select(feats).to_numpy(), tr['y'].to_numpy(),
                                             sample_weight=1.0 / tr['n_conf'].to_numpy())
    cal = iso.predict(P)
    summary = {'outer': outer, 'dests': dests, 'oof': rel,
               'pooled_oof_reliability_raw': reliability(P, Y), 'pooled_oof_reliability_isotonic': reliability(cal, Y)}
    return model, iso, feats, summary


def reliability(p, y, bins=10):
    edges = np.quantile(p, np.linspace(0, 1, bins + 1))
    b = np.clip(np.digitize(p, edges[1:-1]), 0, bins - 1)
    return [{'mean_p': float(p[b == k].mean()), 'acc': float(y[b == k].mean()), 'n': int((b == k).sum())}
            for k in range(bins) if (b == k).any()]


def heads(a):
    """Candidate per-cell sizes for each outer context's production head (DC1's heads.npz): p for the FINAL sign."""
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    from percell_finish import h1_calibration
    import de_calibration_experiment as dc
    cal = h1_calibration()
    c = corpus()
    axis = challenge.axis()
    apos = {gn: i for i, gn in enumerate(axis)}
    import pickle
    for outer in a.ctx.split(','):
        cache = OUT / f'model_{TABLE_ALIAS.get(outer, outer)}.pkl'      # Jurkat reuses HepG2's fit (same tables)
        if cache.exists():
            model, iso, feats, summary = pickle.loads(cache.read_bytes())
            summary = dict(summary, outer=outer, fitted_for=TABLE_ALIAS.get(outer, outer))
        else:
            model, iso, feats, summary = fit(outer)
            cache.write_bytes(pickle.dumps((model, iso, feats, summary)))
        h = dict(np.load(DE_CAL / outer / f'heads{a.heads_suffix}.npz'))
        targets = list(h['targets'].astype(str))
        genes = h['genes'].astype(str)
        _, _, counts = dc.fixture(outer)
        keep = np.array([gn in apos for gn in genes])
        gidx = np.array([apos[gn] for gn in genes[keep]])
        cell = h['c'].astype(np.float64)
        final_sign = np.sign(h['call_lfc'].astype(np.float64))      # after the shared response, as emitted
        V = (final_sign * np.abs(cell))[:, keep]
        banned = expand(c, FORBIDDEN[outer])
        sources = [s for s in c.screens if s not in banned]
        ev = evidence_with_families(c, sources, targets, gidx)
        log_cpm, nonzero, _ = w2.control_stats(counts, np.flatnonzero(keep))
        cis1k = neighbours(targets, axis[gidx], 1_000)
        cis10k = neighbours(targets, axis[gidx], 10_000)
        tt, gg = np.meshgrid(np.arange(V.shape[0]), np.arange(V.shape[1]), indexing='ij')
        tt, gg = tt.ravel(), gg.ravel()
        f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt, gg)
        f.update(family_features(ev, np.sign(V[tt, gg]), tt, gg))
        X = np.column_stack([f[k] for k in feats])
        raw = model.predict_proba(X)[:, 1].reshape(V.shape)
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
        L = np.where(live & tested[None, :], final_sign * np.maximum(mag * dc.KAPPA, 0.01),
                     final_sign * np.abs(cell))
        L = np.where(live, L, 0.0)
        base = h['L_base'].astype(np.float64)
        assert np.array_equal(np.sign(L)[live], np.sign(base)[live]), 'DC2 may change sizes only, never signs'
        lt = live & tested[None, :]
        rel = np.abs(L[lt]) / np.maximum(np.abs(base[lt]), 1e-12)
        summary.update({'candidate_mean_p_live': float(p[lt].mean()),
                        'mean_abs_lfc_live': {'base': float(np.abs(base[lt]).mean()), 'cand2': float(np.abs(L[lt]).mean())},
                        'size_ratio_quantiles': np.quantile(rel, [0.1, 0.25, 0.5, 0.75, 0.9]).tolist(),
                        'sources': sources})
        np.savez_compressed(DE_CAL / outer / f'heads{a.heads_suffix}_dc2.npz', L_cand2=L.astype(np.float32),
                            P2=p.astype(np.float32))
        if not a.heads_suffix:
            (OUT / f'fit_{outer}.json').write_text(json.dumps(summary, indent=1))
        print(outer, json.dumps({k: v for k, v in summary.items() if k not in ('oof', 'sources')})[:1500], flush=True)


def final_sizes(a):
    """Pipeline step (`final_pipeline.py --dc2 1`): DC2 per-cell sizes for a run's challenge contexts.

    Reads the production per-cell head before l1opt (`<pre-cell-dir>/<ctx>.npz`: |call_lfc| = |c| after control-PCA)
    and the finished head (`<cell-dir>/<ctx>.npz`, after the shared response: its call signs are the emitted signs).
    Writes `<run-dir>/dc2/cell/<ctx>.npz`: lfc = DC2 sizes with the finished signs, call_lfc and every other key
    unchanged. The model is the FINAL fit (every public screen; repaired inner folds; isotonic calibration)."""
    import pickle
    import w2_sign_confidence as w2
    from cis_boost_effects import neighbours
    from percell_finish import h1_calibration
    cal = h1_calibration()
    c = corpus()
    cache = OUT / 'model_FINAL.pkl'
    if cache.exists():
        model, iso, feats, summary = pickle.loads(cache.read_bytes())
    else:
        model, iso, feats, summary = fit('FINAL')
        cache.write_bytes(pickle.dumps((model, iso, feats, summary)))
    axis = challenge.axis()
    out_dir = a.run_dir / 'dc2' / 'cell'
    out_dir.mkdir(parents=True, exist_ok=True)
    sources = list(c.screens)
    report = {'model': str(cache), 'kappa': a.kappa, 'sources': sources, 'contexts': {}}
    recal = None
    if getattr(a, 'recal', None):
        recal_obj = pickle.loads(Path(a.recal).read_bytes())
        recal = recal_obj['iso']
        report['dc3a_recal'] = {'path': str(a.recal), 'variant': recal_obj.get('variant'),
                                'fit_on': recal_obj.get('fit_on'), 'entries': recal_obj.get('entries')}
    for ctx in a.ctx.split(',') if a.ctx else challenge.contexts():
        with np.load(a.pre_cell_dir / f'{ctx}.npz') as f:
            pre = {k: f[k] for k in f.files}
        with np.load(a.cell_dir / f'{ctx}.npz') as f:
            post = {k: f[k] for k in f.files}
        targets = list(post['targets'].astype(str))
        assert list(pre['targets'].astype(str)) == targets
        assert np.array_equal(pre['genes'].astype(str), post['genes'].astype(str))
        assert np.array_equal(post['genes'].astype(str), axis.astype(str))
        c_abs = np.abs(pre['call_lfc'].astype(np.float64))
        s_final = np.sign(post['call_lfc'].astype(np.float64))
        counts = challenge.controls(ctx).astype(np.float64).tocsr()
        depth = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1.0)
        cpm = np.asarray((sp.diags(1e6 / depth) @ counts).mean(axis=0)).ravel()
        tested = cpm > 5.0
        ex = np.log10(cpm + 1e-9)
        gidx = np.arange(len(axis))
        V = s_final * c_abs
        ev = evidence_with_families(c, sources, targets, gidx)
        log_cpm, nonzero, _ = w2.control_stats(counts, gidx)
        cis1k = neighbours(targets, axis, 1_000)
        cis10k = neighbours(targets, axis, 10_000)
        P = np.full(V.shape, 0.5)
        for lo in range(0, len(targets), 50):              # in blocks of targets to bound memory
            hi = min(lo + 50, len(targets))
            tt, gg = np.meshgrid(np.arange(lo, hi), gidx, indexing='ij')
            tt, gg = tt.ravel(), gg.ravel()
            f = w2.features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt, gg)
            f.update(family_features(ev, np.sign(V[tt, gg]), tt, gg))
            raw = model.predict_proba(np.column_stack([f[k] for k in feats]))[:, 1]
            P[lo:hi] = np.where(V[lo:hi] != 0, iso.predict(raw).reshape(hi - lo, len(gidx)), 0.5)
        if recal is not None:                  # DC3a: DC2's P re-mapped to the finished heads' measured sign agreement
            P = np.where(V != 0, recal.predict(P.ravel()).reshape(P.shape), 0.5)
        nb = int(cal['nbins'])
        tau = np.clip((P - 0.5) / np.maximum(P, 1e-9), 0, 1)
        eb = np.clip(np.digitize(ex, cal['eedges'][1:-1]), 0, nb - 1)
        mag = cal['qtab'][eb[None, :].repeat(len(targets), 0), np.clip(np.round(tau * 100).astype(int), 0, 100)]
        live = c_abs > 0
        L = np.where(live & tested[None, :], s_final * np.maximum(mag * a.kappa, 0.01), s_final * c_abs)
        L = np.where(live, L, 0.0)
        base = post['lfc'].astype(np.float64)
        if not np.array_equal(np.sign(L)[live], np.sign(base)[live]):
            raise SystemExit(f'{ctx}: DC2 changed a sign; it may change sizes only')
        lt = live & tested[None, :]
        np.savez_compressed(out_dir / f'{ctx}.npz', **{**post, 'lfc': L.astype(post['lfc'].dtype)})
        # DM4o (10-22): the same p (calibrated confidence in the FINAL sign; 0.5 where the head is zero) as a call
        # priority file, for ordering the call set by it (`build_streaming.py --call-priority-dir <run>/dc2/priority`)
        prio_dir = a.run_dir / 'dc2' / 'priority'
        prio_dir.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(prio_dir / f'{ctx}.npz', targets=post['targets'], genes=post['genes'],
                            priority=P.astype(np.float32))
        report['contexts'][ctx] = {'mean_p_live_tested': float(P[lt].mean()),
                                   'mean_abs_lfc': {'production': float(np.abs(base[lt]).mean()),
                                                    'dc2': float(np.abs(L[lt]).mean())},
                                   'size_ratio_quantiles': np.quantile(np.abs(L[lt]) / np.maximum(np.abs(base[lt]), 1e-12),
                                                                       [0.1, 0.25, 0.5, 0.75, 0.9]).tolist()}
        print(ctx, json.dumps(report['contexts'][ctx]), flush=True)
    (a.run_dir / 'dc2' / 'config.json').write_text(json.dumps(report, indent=1))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('step', choices=['tables', 'invariance', 'heads', 'plan', 'final-sizes'])
    p.add_argument('--run-dir', type=Path, default=None, help='final-sizes: the pipeline run directory')
    p.add_argument('--pre-cell-dir', type=Path, default=None, help='final-sizes: percell_finish output (before the generic)')
    p.add_argument('--cell-dir', type=Path, default=None, help='final-sizes: the finished per-cell head')
    p.add_argument('--kappa', type=float, default=1.15)
    p.add_argument('--heads-suffix', default='', help='heads: read heads<suffix>.npz, write heads<suffix>_dc2.npz')
    p.add_argument('--ctx', default='H1')
    p.add_argument('--dest', default='orion_hct116')
    p.add_argument('--shard', default='')
    p.add_argument('--n-targets', type=int, default=300)
    p.add_argument('--recal', type=Path, default=None,
                   help='final-sizes: DC3a isotonic map (`dc3_recalibrate.py fit-production`) applied to P before sizing')
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.step == 'plan':
        c = corpus()
        for outer in a.ctx.split(','):
            dests, jobs = plan(c, outer)
            print(outer, dests, len(jobs), [table_key(d, outer, e) for d, e in jobs])
    else:
        {'tables': tables, 'invariance': invariance, 'heads': heads, 'final-sizes': final_sizes}[a.step](a)


if __name__ == '__main__':
    main()
