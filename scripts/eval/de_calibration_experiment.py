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

    python scripts/eval/de_calibration_experiment.py tables     # W2 training tables for HEPG2 (Nadig removed)
    python scripts/eval/de_calibration_experiment.py heads --ctx H1,HEPG2
    python scripts/eval/de_calibration_experiment.py score --ctx H1,HEPG2 --arms base_nb,cand_nb,base_boot
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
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

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
import vcc26.pooled_fusion as pf  # noqa: E402
from vcc26.pooled_fusion import fuse, load_source, se_shrink  # noqa: E402
from vcc26.provenance import stable_seed  # noqa: E402

DATA = DATA_ROOT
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
# LG1 (10-22): the evaluated context's own screen family, excluded from any lineage generic
CONTEXTS['H1']['family'] = 'H1'
CONTEXTS['HEPG2']['family'] = 'HEPG2'
CONTEXTS['JURKAT']['family'] = 'JURKAT'
# LG1: the Jurkat validation view (32 targets, disjoint from the 20-target test view; same parent fixture and batches)
CONTEXTS['JURKAT32'] = dict(CONTEXTS['JURKAT'], fixture=DATA / 'campaign/20261008/jurkat_fusion_program'
                            / 'jurkat_generic_validation/fixture_validation32')
# LG1 adherent non-carcinoma analogs for E/F, rebuilt 10-22 with the September fixtures' parameters. Production would
# boost the line's own screen and use its same-line generic: both dropped (and its family kept out of every source),
# so the context is unmatched, as E and F are. No leak-free DC2 model exists for these: production l1opt sizes.
CONTEXTS['RPE1'] = dict(fixture=None, held_out='RPE1', w2_test=None, boosts={}, drop={'replogle_rpe1'},
                        jz_exclude={'replogle_rpe1'}, shr=None, family='RPE1')
CONTEXTS['HEK293T'] = dict(fixture=None, held_out='HEK293T', w2_test=None, boosts={}, drop={'orion_hek293t'},
                           jz_exclude={'orion_hek293t'}, shr=None, family='HEK293T')
# LG1 blood-rule check (only if the Jurkat bar passes): Replogle K562 essential, held-out batches. Every K562 screen is
# out of every source -- including the incumbent's K562 corpus (`inc_corpora`), so the incumbent is HCT116-only here.
_K562_SCREENS = {'replogle_k562_gwps', 'replogle_k562_essential', 'viperturb_k562'}
CONTEXTS['K562'] = dict(fixture=None, held_out='K562', w2_test=None, boosts={}, drop=set(_K562_SCREENS),
                        jz_exclude=set(_K562_SCREENS), shr=None, family='K562', inc_corpora=['xatlas_hct116'])
# SR-EF (10-23): U-87 MG vehicle fixtures from the authors' verified assignments (GSE225775), 2 target-family folds;
# U-87 MG is in no corpus screen, so nothing is dropped; E-like (unmatched glioma line): no production shared response
SREF_U87 = DATA / 'campaign/20261023/srEF/u87_v2/fixtures'
for _f in (0, 1):
    CONTEXTS[f'U87MG_F{_f}'] = dict(fixture=SREF_U87 / f'U87MG-fold{_f}', held_out='U87MG', w2_test=None, boosts={},
                                   drop=set(), jz_exclude=set(), shr=None, family='U87MG')
# THP-1 D proxy (10-24, pre-registered 15:00): one fixture per biological run (GSE221321 conventional CRISPRi, LPS 3 h);
# THP-1 is in no corpus / atlas / DC2 / v7 source (asserted by build_thp1_fixtures.py), so nothing is dropped
THP1_FX = DATA / 'campaign/20261024/thp1/fixtures'
for _r in ('R1', 'R2'):
    CONTEXTS[f'THP1_{_r}'] = dict(fixture=THP1_FX / f'THP1-{_r}', held_out='THP1', w2_test=None, boosts={},
                                  drop=set(), jz_exclude=set(), shr=None, family='THP1')
# Full- vs restricted-axis twins (10-24, pre-registered 15:00): same cells / targets / heads, genes restricted to the
# K562 fixture's gene set (`campaign/20261024/thp1/make_rx.py`); registered after the parents exist (see below)
RX_ROOT = DATA / 'campaign/20261024/axis_rx'
LG1_FIXTURES = DATA / 'campaign/20261022/lg1/fixtures'
# HEK293T: the view restricted to the official challenge axis (`restrict_fixture_axis.py`, 87 targets x 18,106 genes);
# the full 38,584-gene view's scorer baseline ran out of memory (10-22)
for _name, _pattern in (('RPE1', 'RPE1-*'), ('HEK293T', 'HEK293T-*-panel-*'), ('K562', 'K562-*')):
    _found = sorted(LG1_FIXTURES.glob(f'{_pattern}/complete.json')) if LG1_FIXTURES.exists() else []
    if len(_found) == 1:
        CONTEXTS[_name]['fixture'] = _found[0].parent
# LG1: lineage generic for an UNMATCHED line = mean of its lineage group's family means (control_generic_bench screen
# cache, the form of production's 'epithelial'), the evaluated context's own family excluded.
for _parent in ('H1', 'HEK293T', 'THP1_R1', 'THP1_R2'):
    if (RX_ROOT / f'{_parent}_RX' / 'complete.json').exists() and CONTEXTS[_parent].get('fixture') is not None:
        CONTEXTS[f'{_parent}_RX'] = dict(CONTEXTS[_parent], fixture=RX_ROOT / f'{_parent}_RX')
LINEAGE_GROUPS = {'adherent': ('HCT116', 'HEK293T', 'HEPG2', 'RPE1', 'TELOHAEC'),
                  'blood': ('K562', 'TCELL', 'JURKAT')}
KAPPA = 1.15
CALLS_ABC = 4000


def lineage_direction(families, genes):
    """Mean of the given families' mean responses on the fixture's genes (0 where the cache has no such gene)."""
    from crossfamily_generic_official import family_means
    fam_genes, means = family_means()
    common = np.mean([means[f] for f in families], axis=0)
    pos = {g: i for i, g in enumerate(fam_genes)}
    return np.array([common[pos[g]] if g in pos else 0.0 for g in genes], dtype=np.float64)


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


def dead_subset(targets, frac):
    """DH1 simulation: a fixed ~frac of targets (stable hash of the name) whose incumbent is treated as silent."""
    import zlib
    if frac <= 0:
        return []
    k = int(round(1 / frac))
    return [i for i, t in enumerate(targets) if zlib.crc32(t.encode()) % k == 0]


F23A_PIPELINE = DATA / 'campaign/20261023/final_dh_lg_vm/pipeline.json'


def source_weights(spec, breadth=False):
    """Per-cell fusion source weights for a fixture: the 8 base WEIGHTS; with `breadth` (production parity, 10-24) also f23a's
    recorded `--extra-sources` (both heads in production); then the context's boosts; then its leak-free `drop` set."""
    from cell_blend_effects import WEIGHTS
    weights = dict(WEIGHTS)
    if breadth:
        extra = json.loads(F23A_PIPELINE.read_text())['args']['extra_sources']
        for item in filter(None, extra.split(',')):
            name, _, w = item.partition(':')
            weights[name] = float(w)
    weights.update(spec['boosts'])
    for name in spec['drop']:
        weights.pop(name, None)
    return weights


def raw_head(ctx, targets, genes, counts, dead_idx=(), fallback=False, own_zero=False, v7=None, v7_w=0.3,
             v7_mask=False, v7_pos='pre', fill_tested=False, breadth=False):
    """Production's per-cell head construction on the fixture (full axis first, as production, then the fixture genes).

    `dead_idx` (DH1 simulation) zeroes those targets' incumbent rows for the CELL BLEND only -- the returned bulk
    (this harness's pooled channel) keeps the real incumbent, as production's separate pooled pipeline would;
    `fallback` applies `cell_blend_effects.fill_dead_rows` to them.
    OG1 (10-22): `own_zero` zeroes each target's own-gene entry in the incumbent before the cell blend AND in the returned
    bulk (this harness's pooled stand-in), as every source's own gene already is in `load_source`.
    VM1 (10-22): `v7` (targets x full axis, unit rows) is mixed into the cell blend output before control PCA:
    c' = |c| unit((1 - v7_w) unit(c) + v7_w unit(v7)) where both rows are non-zero."""
    from vcc26.hybrid import HybridPredictor
    from blend_bulk_abc import control_pca_smooth
    from cell_blend_effects import WEIGHTS, blend, fill_dead_rows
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
    if spec.get('inc_corpora'):
        cfg = dict(cfg, corpora=list(spec['inc_corpora']))
    inc_full = HybridPredictor(cfg, held_out=spec['held_out']).predict(targets, p_full)
    if own_zero:
        for r, t in enumerate(targets):
            j = apos.get(t)
            if j is not None:
                inc_full[r, j] = 0.0
    weights = source_weights(spec, breadth)
    pf.SPACE.update(kind='ratio', eps_cpm=5.0)
    sources = [se_shrink(load_source(n, targets, axis, center=True), 2.0) for n in weights if weights[n] > 0]
    fused = fuse(sources, weights, len(targets), len(axis))[0]
    inc_blend = inc_full.copy()
    if len(dead_idx):
        inc_blend[list(dead_idx)] = 0.0
    tested_full = np.zeros(len(axis), dtype=bool)          # the fixture's tested genes (control CPM > 5) on the axis
    tested_full[ix[keep]] = (cpm_of(counts) > 5.0)[keep]
    cell_full = blend(inc_blend, fused, 0.75, fill=tested_full if fill_tested else None)
    if fill_tested:
        print(f'  FB1: fused kept on tested genes where the incumbent is 0; support per row median '
              f'{np.median((cell_full != 0).sum(axis=1)):.0f}', flush=True)
    if fallback:
        cpm_full = np.zeros(len(axis))
        cpm_full[ix[keep]] = cpm_of(counts)[keep]
        cell_full, filled = fill_dead_rows(cell_full, inc_blend, fused, cpm_full)
        print(f'  dead-head fallback filled {len(filled)} of {len(dead_idx)} silent targets', flush=True)
    if v7 is not None and v7_pos == 'pre':
        support_before = (cell_full != 0).sum(axis=1)
        if v7_mask == 1:                    # VM1m (10-22): v7 restricted to the head's support before normalising
            v7 = np.where(cell_full == 0, 0.0, v7)
        elif v7_mask == 2:                  # VM1c (10-22): the head's support plus every tested gene
            v7 = np.where((cell_full == 0) & ~tested_full[None, :], 0.0, v7)
        nc = np.linalg.norm(cell_full, axis=1)
        nv = np.linalg.norm(v7, axis=1)
        both = (nc > 0) & (nv > 0)
        cos = np.einsum('ij,ij->i', cell_full[both], v7[both]) / (nc[both] * nv[both])
        mixed = (1 - v7_w) * cell_full[both] / nc[both, None] + v7_w * v7[both] / nv[both, None]
        cell_full = cell_full.copy()
        cell_full[both] = mixed / np.maximum(np.linalg.norm(mixed, axis=1, keepdims=True), 1e-12) * nc[both, None]
        support_after = (cell_full != 0).sum(axis=1)
        print(f'  VM1{"m" if v7_mask else ""}: v7 mixed at {v7_w} into {int(both.sum())} of {len(targets)} rows; '
              f'median cosine(cell, v7) {np.median(cos):.3f}; support per row median {np.median(support_before):.0f} '
              f'-> {np.median(support_after):.0f} (rows with grown support: {int((support_after > support_before).sum())})',
              flush=True)
    c = np.zeros((len(targets), len(genes)))
    c[:, keep] = cell_full[:, ix[keep]]
    inc = np.zeros((len(targets), len(genes)))
    inc[:, keep] = inc_full[:, ix[keep]]
    c = control_pca_smooth(c, counts, targets, genes, 100, 0.5, 0.2)
    if v7 is not None and v7_pos == 'post':
        # VM2 (10-22): the model mixed AFTER the control-PCA smoothing (where the pooled END mix sits), on the fixture genes
        vf = np.zeros_like(c)
        vf[:, keep] = v7[:, ix[keep]]
        if v7_mask == 2:
            vf = np.where((c == 0) & ~(cpm_of(counts) > 5.0)[None, :], 0.0, vf)
        elif v7_mask:
            vf = np.where(c == 0, 0.0, vf)
        nc = np.linalg.norm(c, axis=1)
        nv = np.linalg.norm(vf, axis=1)
        both = (nc > 0) & (nv > 0)
        support_before = (c != 0).sum(axis=1)
        mixed = (1 - v7_w) * c[both] / nc[both, None] + v7_w * vf[both] / nv[both, None]
        c = c.copy()
        c[both] = mixed / np.maximum(np.linalg.norm(mixed, axis=1, keepdims=True), 1e-12) * nc[both, None]
        print(f'  VM2 post-cPCA: v7 mixed at {v7_w} into {int(both.sum())} of {len(targets)} rows; support per row median '
              f'{np.median(support_before):.0f} -> {np.median((c != 0).sum(axis=1)):.0f}', flush=True)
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
        dead_idx = dead_subset(targets, a.dead_frac)
        v7 = None
        if a.v7_dir:
            with np.load(Path(a.v7_dir) / f'{ctx}.npz') as z:
                if list(z['targets'].astype(str)) != list(targets) or not np.array_equal(z['genes'].astype(str),
                                                                                        challenge.axis().astype(str)):
                    raise ValueError(f'{ctx}: v7 predictions do not match the fixture targets / challenge axis')
                v7 = z['pred'].astype(np.float64)
        c, inc, weights = raw_head(ctx, targets, genes, counts, dead_idx=dead_idx, fallback=bool(a.fallback),
                                   own_zero=bool(a.inc_own_zero), v7=v7, v7_w=a.v7_w, v7_mask=int(a.v7_mask),
                                   v7_pos=a.v7_pos, fill_tested=bool(a.fill_tested),
                                   breadth=bool(a.breadth))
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
        if a.skip_dc1:
            P, pinfo = np.full(c.shape, 0.5), {'skipped': True}
            L_cand, sign_cand = L_base.copy(), sign_base.copy()
        else:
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
        generic_meta = None
        if a.generic and a.generic_file:
            raise SystemExit('--generic and --generic-file are exclusive')
        if a.generic_file:
            # SR-EF (10-23): an externally estimated shared-response direction, applied as LG1 applies a lineage generic
            if spec['shr'] is not None:
                raise SystemExit(f'{ctx}: production already applies a shared response here')
            with np.load(a.generic_file) as zf:
                gg, vec = zf['genes'].astype(str), zf[a.generic_key].astype(np.float64)
            gpos = {g: i for i, g in enumerate(gg)}
            direction = np.array([vec[gpos[g]] if g in gpos else 0.0 for g in genes])
            Lb, Cb, info_b = add_generic(L_base, C, direction, a.generic_strength, np.array(targets), genes)
            Lc, Cc, _ = add_generic(L_cand, C, direction, a.generic_strength, np.array(targets), genes)
            assert np.array_equal(Cb, Cc)
            if np.abs(np.abs(Lb) - np.abs(L_base)).max() > 1e-9:
                raise AssertionError('the generic must flip signs only')
            L_base, L_cand, C = Lb, Lc, Cb
            generic_meta = {'file': str(a.generic_file), 'key': a.generic_key, 'strength': a.generic_strength,
                            'genes_mapped': int(sum(g in gpos for g in genes)), **info_b}
            print(f'  generic from {a.generic_file.name}[{a.generic_key}] @ {a.generic_strength}: sign flips on live '
                  f'entries {info_b["sign_flip_fraction_live"]:.4f}', flush=True)
        if a.generic:
            if spec['shr'] is not None:
                raise SystemExit(f'{ctx}: production already applies a shared response here; LG1 is for unmatched lines')
            from build_s12_effects import EPITHELIAL_FAMILIES
            assert LINEAGE_GROUPS['adherent'] == EPITHELIAL_FAMILIES, 'adherent group must be production epithelial'
            fams = [f for f in LINEAGE_GROUPS[a.generic] if f != spec['family']]
            direction = lineage_direction(fams, genes)
            Lb, Cb, info_b = add_generic(L_base, C, direction, a.generic_strength, np.array(targets), genes)
            Lc, Cc, _ = add_generic(L_cand, C, direction, a.generic_strength, np.array(targets), genes)
            assert np.array_equal(Cb, Cc)
            if np.abs(np.abs(Lb) - np.abs(L_base)).max() > 1e-9:
                raise AssertionError('the generic must flip signs only')
            L_base, L_cand, C = Lb, Lc, Cb
            generic_meta = {'group': a.generic, 'families': fams, 'strength': a.generic_strength, **info_b}
            print(f'  LG1 {a.generic} generic from {fams} @ {a.generic_strength}: sign flips on live entries '
                  f'{info_b["sign_flip_fraction_live"]:.4f}', flush=True)
        prio = np.clip(np.sign(C) * z_free, -6, 6)
        live = (c != 0) & tested[None, :]
        rel = np.abs(L_cand[live]) / np.maximum(np.abs(L_base[live]), 1e-12)
        meta = {'ctx': ctx, 'targets': len(targets), 'genes': len(genes), 'tested': int(tested.sum()),
                'sources': weights, 'w2': pinfo, 'jz_exclude': sorted(spec['jz_exclude']),
                'live_tested_entries': int(live.sum()),
                'mean_abs_lfc_live': {'base': float(np.abs(L_base[live]).mean()), 'cand': float(np.abs(L_cand[live]).mean())},
                'size_ratio_cand_over_base_quantiles': np.quantile(rel, [0.1, 0.25, 0.5, 0.75, 0.9]).tolist(),
                'seconds': round(time.time() - t0)}
        dead_mask = np.zeros(len(targets), dtype=bool)
        dead_mask[list(dead_idx)] = True
        meta['dead_targets'] = [targets[i] for i in dead_idx]
        meta['lineage_generic'] = generic_meta
        meta['inc_own_zero'] = bool(a.inc_own_zero)
        meta['breadth'] = bool(a.breadth)
        meta['v7'] = {'dir': a.v7_dir, 'w': a.v7_w, 'mask_support': bool(a.v7_mask)} if a.v7_dir else None
        np.savez_compressed(root / f'heads{a.suffix}.npz', targets=np.array(targets), genes=genes, c=c.astype(np.float32),
                            L_base=L_base.astype(np.float32), L_cand=L_cand.astype(np.float32),
                            call_lfc=C.astype(np.float32), priority=prio.astype(np.float32),
                            bulk_lfc=inc.astype(np.float32), P=P.astype(np.float32), dead=dead_mask)
        (root / f'heads{a.suffix}.json').write_text(json.dumps(meta, indent=1))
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
    # cand3 (10-31, item 7a): DC3 sizes (`dc3_production_confidence.py heads`); everything else as cand2
    lfc = h['L_cand3'] if arm.startswith('cand3') else (
        h['L_cand2'] if (arm.startswith('cand2') or arm[:3] in ('dm1', 'dm2', 'dm3', 'dm4')) else
        (h['L_cand'] if arm.startswith('cand') else h['L_base']))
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
        elif arm.startswith('dm3'):
            # DM3 (pre-registered 10-22 05:05): 1.28 * P(sign agrees with the real lfc) + membership scaled to 120
            ranked = np.where(tested & (row != 0), h['S3'][i].astype(np.float64), 0.0)
        elif arm.startswith('dm4g'):
            # DM4g (pre-registered 10-22): production's ranking with calls whose DC2 sign confidence < 0.54 left out
            ranked = np.where(tested & (h['P2'][i] >= 0.54), np.abs(row), 0.0) * power
        elif arm.startswith('dm2'):
            # DM2 (pre-registered 10-22 04:41): membership x calibrated sign confidence for the final sign
            ranked = np.where(tested & (row != 0),
                              h['P_de'][i].astype(np.float64) * h['P2'][i].astype(np.float64), 0.0)
        else:
            ranked = np.where(tested, np.abs(row), 0.0) * power
        top = np.argpartition(-ranked, min(n_calls, ranked.size - 1))[:n_calls]
        top = top[ranked[top] > 0]
        chosen = np.zeros(len(genes))
        chosen[top] = np.sign(row[top]) * ranked[top]
        pr = h['priority'][i][top].astype(np.float64)
        if arm.startswith('dm4o'):
            # DM4o (pre-registered 10-22): production's call set, ordered by DC2 sign confidence instead of joint z
            pr = h['P2'][i][top].astype(np.float64)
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
        h = dict(np.load(OUT / ctx / f'heads{a.heads_suffix}.npz'))
        if (OUT / ctx / f'heads{a.heads_suffix}_dc2.npz').exists():
            h.update(dict(np.load(OUT / ctx / f'heads{a.heads_suffix}_dc2.npz')))
        elif not a.heads_suffix and (OUT / ctx / 'heads_dc2.npz').exists():
            h.update(dict(np.load(OUT / ctx / 'heads_dc2.npz')))
        if (OUT / ctx / f'heads{a.heads_suffix}_dc3.npz').exists():
            h.update(dict(np.load(OUT / ctx / f'heads{a.heads_suffix}_dc3.npz')))
        if (OUT / ctx / 'heads_dm1.npz').exists():
            h.update(dict(np.load(OUT / ctx / 'heads_dm1.npz')))
        if (OUT / ctx / 'heads_dm3.npz').exists():
            h.update(dict(np.load(OUT / ctx / 'heads_dm3.npz')))
        targets, genes, counts = fixture(ctx)
        assert list(h['targets'].astype(str)) == targets and (h['genes'].astype(str) == genes).all()
        # --raw-only (10-24): fixtures whose anchor bundle the scorer refuses (THP-1: fid replicate below baseline) are
        # scored raw only -- no fixture scaling; results carry 'raw' and 'raw_only': True (no 'overall')
        bundle = None if a.raw_only else build_bundle(fx / 'evaluation.h5ad', scorer, cache_real=scorer / 'real_cache')
        for arm in a.arms.split(','):
            key = f'{ctx}{a.heads_suffix}/{arm}' + (f'@s{a.seed}' if a.seed else '')
            if key in results and not a.force:
                print(f'{key}: cached', results[key].get('overall'), flush=True)
                continue
            t0 = time.time()
            work = OUT / ctx / (arm + a.heads_suffix + (f'_s{a.seed}' if a.seed else ''))
            work.mkdir(parents=True, exist_ok=True)
            pred, n_calls = emit(ctx, arm, h, counts, genes, seed=a.seed)
            pred.write_h5ad(work / 'prediction.h5ad')
            del pred
            bridge_controls(work / 'prediction.h5ad', fx / 'evaluation.h5ad', work / 'scoring.h5ad')
            run_dir = run_pred(work / 'scoring.h5ad', fx / 'evaluation.h5ad', work / 'score',
                               cache_real=scorer / 'real_cache')
            scaled = {'raw_only': True} if a.raw_only else scale_scores(run_dir, bundle, work / 'scaled.csv')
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
    p.add_argument('--raw-only', action='store_true', help='score: skip the anchor bundle and fixture scaling (raw members only)')
    p.add_argument('--seed', type=int, default=0, help='emission seed (0 = DC1\'s)')
    p.add_argument('--dead-frac', type=float, default=0.0, help='heads: DH1 simulation, share of incumbent-silent targets')
    p.add_argument('--fallback', type=int, default=0, help='heads: apply the DH1 dead-head fallback')
    p.add_argument('--suffix', default='', help='heads: write heads<suffix>.npz')
    p.add_argument('--skip-dc1', action='store_true', help='heads: skip the (closed) DC1 W2 candidate')
    p.add_argument('--heads-suffix', default='', help='score: read heads<suffix>.npz and heads<suffix>_dc2.npz')
    p.add_argument('--generic', default='', choices=['', 'adherent', 'blood'],
                   help='heads: LG1 lineage generic (own family excluded) applied as production applies a shared response')
    p.add_argument('--generic-strength', type=float, default=0.4)
    p.add_argument('--breadth', type=int, default=0,
                   help="heads: 1 = production parity (10-24): add f23a's recorded BREADTH --extra-sources to the per-cell fusion, "
                        "then the context's boosts and leak-free drop set; 0 = the 8 base sources (every earlier fixture result)")
    p.add_argument('--generic-file', type=Path, default=None,
                   help='heads: npz with genes + a direction (SR-EF), applied as LG1 applies a lineage generic')
    p.add_argument('--generic-key', default='gen_all')
    p.add_argument('--inc-own-zero', type=int, default=0,
                   help="heads: OG1, zero each target's own gene in the incumbent (cell blend input and pooled stand-in)")
    p.add_argument('--v7-dir', default='', help='heads: VM1, <dir>/<ctx>.npz v7 predictions mixed into the cell blend')
    p.add_argument('--v7-w', type=float, default=0.3)
    p.add_argument('--v7-mask', type=int, default=0,
                   help='heads: 1 = VM1m (v7 masked to the head support), 2 = VM1c (support plus tested genes)')
    p.add_argument('--fill-tested', type=int, default=0,
                   help='heads: FB1, keep the fused sources on tested genes where the incumbent is 0')
    p.add_argument('--v7-pos', choices=['pre', 'post'], default='pre',
                   help='heads: VM2, mix v7 before (production order) or after the control-PCA smoothing')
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
