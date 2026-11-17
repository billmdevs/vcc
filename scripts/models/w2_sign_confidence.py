"""W2: a per-gene SIGN-CONFIDENCE model -- how likely is our predicted direction right? (pre-registered 10-21 00:05)

Raw reach walks the reference's DE genes in our order and stops where sign purity falls below 0.9. On H1 our signs
are right on 57% of those genes, yet a perfect ORDER of the same signs would score reach 0.611 against the 0.229 we
get: the gap is knowing which calls are right. This module learns P(our sign is right) from public screens that have an
official Wilcoxon DE table, predicting each destination zero-shot from screens of other cell lines and labs, exactly
as Track B did, and scores the order it implies with the official reach formula.

  build   features + labels per destination -> <out>/<dest>.parquet
  cv      leave-one-destination-out (family and lab siblings also dropped from training) -> replayed reach by order
  fold_tables  (10-21 repair) training tables rebuilt per outer fold without the test screen or its family/lab as a
          SOURCE; `cv --leak-free` then trains on them

Features are defined once (`features`) so H1 and A/B/C get the same quantities at build time.
"""
from __future__ import annotations

from pathlib import Path
import argparse
import json
import sys

import numpy as np
import polars as pl
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from xcontext_entry_model_v5 import source_profile  # noqa: E402
from xcontext_gate import Corpus, unit  # noqa: E402

SIG = Path.home() / 'vcc-data/signatures'
DEST_TABLE = {'orion_hct116': 'xatlas_hct116', 'orion_hek293t': 'xatlas_hek293t',
              'replogle_k562_gwps': 'replogle_k562_gwps', 'replogle_k562_essential': 'replogle_k562_essential',
              'replogle_rpe1': 'replogle_rpe1', 'vcc2025_h1_full': 'vcc2025_h1'}
FEATURES = ['abs_pct', 'sign', 'jz', 'ncov', 'n_agree2', 'n_disagree2', 'max_abs_z', 'gen_align', 'gen_abs',
            'log_cpm', 'nonzero', 'cis1k', 'cis10k', 'tnorm_pct', 'tcov']


def source_stack(c, s, targets, genes):
    """Centred mean response, split-half z and the uncentred target-averaged ('generic') response of one source.

    Same construction as `abc_call_consensus.py` (z = centred mean / split-half noise scaled by cells per target)."""
    r = c.rows(s)
    mine = [t for t in targets if t in r]
    if len(mine) < 5:
        return None
    A, B = c.halves(s, mine, genes)
    sm = c.mask(s)[genes]
    M = (A + B) / 2
    M[:, ~sm] = 0.0
    generic = M.mean(axis=0)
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
    return rows, M, z, generic, sm


def evidence(c, sources, targets, genes, with_identity=False):
    """Per (target, gene) public-evidence sums over `sources`, and optionally the identity fusion (Track B)."""
    n, g = len(targets), len(genes)
    zsum = np.zeros((n, g)); ncov = np.zeros((n, g)); npos = np.zeros((n, g)); nneg = np.zeros((n, g))
    maxabs = np.zeros((n, g)); gen = np.zeros(g); tcov = np.zeros(n)
    ident = np.zeros((n, g)) if with_identity else None
    for s in sources:
        st = source_stack(c, s, targets, genes)
        if st is None:
            continue
        rows, M, z, generic, sm = st
        zc = np.clip(z, -6, 6)
        covered = np.broadcast_to(sm[None, :], z.shape)
        zsum[rows] += zc
        ncov[rows] += covered
        npos[rows] += z > 2
        nneg[rows] += z < -2
        maxabs[rows] = np.maximum(maxabs[rows], np.abs(z))
        gn = np.linalg.norm(generic)
        if gn > 0:
            gen += generic / gn
        tcov[rows] += 1
        if with_identity:
            ident[rows] += unit(M)
        print(f'    {s:26s} {len(rows):4d} targets', flush=True)
    if with_identity:
        ident = np.divide(ident, tcov[:, None], out=np.zeros_like(ident), where=tcov[:, None] > 0)
    return {'zsum': zsum, 'ncov': ncov, 'npos': npos, 'nneg': nneg, 'maxabs': maxabs, 'gen': gen, 'tcov': tcov,
            'ident': ident}


# 10-24 (Bill: investigate reproducible near-tie ranks separately; the counted entry is NOT changed). 0 = production's
# argsort rank, whose order among near-equal row norms (e.g. DH1 rows set to exactly the median norm) follows ~1e-8
# float noise. > 0: values within this relative tolerance of their neighbour share the group's average rank.
TNORM_TIE_RTOL = 0.0


def tie_robust_rank(x, rtol):
    """0-based ranks where consecutive sorted values closer than rtol * max(|x|, tiny) form one group (average rank)."""
    x = np.asarray(x, dtype=np.float64)
    order = np.argsort(x, kind='stable')
    xs = x[order]
    tol = rtol * max(float(np.max(np.abs(xs))) if len(xs) else 0.0, 1e-300)
    breaks = np.flatnonzero(np.diff(xs) > tol) + 1
    ranks = np.empty(len(x), dtype=np.float64)
    for grp in np.split(np.arange(len(xs)), breaks):
        ranks[order[grp]] = grp.mean()
    return ranks


def features(V, ev, log_cpm, nonzero, cis1k, cis10k, rows_t, rows_g):
    """The model's feature table at the (target index, gene index) pairs `rows_t`, `rows_g` (columns of V)."""
    sign = np.sign(V)
    absv = np.abs(V)
    # percentile of |prediction| within each target (1 = the target's strongest predicted gene)
    order = np.argsort(np.argsort(absv, axis=1), axis=1)
    abs_pct = order / max(V.shape[1] - 1, 1)
    tn = np.linalg.norm(V, axis=1)
    tnorm_pct = (tie_robust_rank(tn, TNORM_TIE_RTOL) if TNORM_TIE_RTOL > 0 else np.argsort(np.argsort(tn))) / max(len(tn) - 1, 1)
    jz = sign * ev['zsum'] / np.sqrt(np.maximum(ev['ncov'], 1.0))
    agree = np.where(sign > 0, ev['npos'], ev['nneg'])
    disagree = np.where(sign > 0, ev['nneg'], ev['npos'])
    gen = ev['gen']
    t, g = rows_t, rows_g
    return {
        'abs_pct': abs_pct[t, g], 'sign': sign[t, g], 'jz': np.clip(jz[t, g], -6, 6), 'ncov': ev['ncov'][t, g],
        'n_agree2': agree[t, g], 'n_disagree2': disagree[t, g], 'max_abs_z': ev['maxabs'][t, g],
        'gen_align': sign[t, g] * gen[g], 'gen_abs': np.abs(gen[g]), 'log_cpm': log_cpm[g], 'nonzero': nonzero[g],
        'cis1k': cis1k[t, g].astype(np.float64), 'cis10k': cis10k[t, g].astype(np.float64),
        'tnorm_pct': tnorm_pct[t], 'tcov': ev['tcov'][t],
        'absv': absv[t, g],
    }


def control_stats(counts, genes):
    counts = sp.csr_matrix(counts)
    lib = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1)
    cpm = np.asarray(counts.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
    nz = np.asarray((counts > 0).mean(axis=0)).ravel()
    return np.log1p(cpm[genes]), nz[genes], cpm[genes]


def reference(tag, min_sig):
    df = (pl.scan_parquet(SIG / f'{tag}.de.parquet')
          .filter(pl.col('sig') & pl.col('log2_fold_change').is_finite() & (pl.col('log2_fold_change') != 0)
                  & (pl.col('target') != pl.col('gene')))
          .select('target', 'gene', 'log2_fold_change').collect())
    counts = df.group_by('target').len()
    keep = set(counts.filter(pl.col('len') >= min_sig)['target'].to_list())
    return df.filter(pl.col('target').is_in(list(keep)))


def build_table(c, dest, tag, sources, a, axis, pset):
    """One destination's feature/label table, predicting `dest` from `sources` only."""
    ref = reference(tag, a.min_sig)
    genes = np.flatnonzero(c.mask(dest))
    gpos = {g: i for i, g in enumerate(axis[genes])}
    rows_d = c.rows(dest)
    nconf = ref.group_by('target').len()
    cand = [t for t in nconf['target'].to_list() if t in rows_d]
    size = dict(zip(nconf['target'].to_list(), nconf['len'].to_list()))
    # (size, name): polars' group order is not deterministic, so ties at the n_targets cut used to vary between builds
    # (10-21; tables built before this fix are valid but not byte-reproducible)
    panel = sorted([t for t in cand if t in pset], key=lambda t: (-size[t], t))
    rest = sorted([t for t in cand if t not in pset], key=lambda t: (-size[t], t))
    # targets must be covered by at least one allowed source to have a prediction
    covered = set().union(*[set(c.rows(s)) for s in sources])
    targets = [t for t in panel + rest if t in covered][:a.n_targets]
    print(f'  {len(targets)} targets ({sum(t in pset for t in targets)} panel), {len(sources)} sources', flush=True)
    ev = evidence(c, sources, targets, genes, with_identity=True)
    V = ev['ident']
    z = np.load(ATLAS / dest / 'controls.npz')
    counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
    log_cpm, nonzero, cpm = control_stats(counts, genes)
    cis1k = neighbours(targets, axis, 1_000)[:, genes]
    cis10k = neighbours(targets, axis, 10_000)[:, genes]
    r = ref.filter(pl.col('target').is_in(targets))
    tidx = {t: i for i, t in enumerate(targets)}
    rt = np.array([tidx[t] for t in r['target'].to_list()])
    rg = np.array([gpos.get(g, -1) for g in r['gene'].to_list()])
    ok = rg >= 0
    rt, rg = rt[ok], rg[ok]
    lr = r['log2_fold_change'].to_numpy()[ok]
    f = features(V, ev, log_cpm, nonzero, cis1k, cis10k, rt, rg)
    y = (np.sign(V[rt, rg]) == np.sign(lr)) & (V[rt, rg] != 0)
    table = pl.DataFrame({'dest': dest, 'target': np.array(targets)[rt], 'gene': axis[genes][rg],
                          'y': y.astype(np.int8), 'cpm': cpm[rg], **f})
    n_t = table.group_by('target').len().rename({'len': 'n_conf'})
    return table.join(n_t, on='target')


def build(a):
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    a.out.mkdir(parents=True, exist_ok=True)
    for dest, tag in DEST_TABLE.items():
        out = a.out / f'{dest}.parquet'
        if out.exists():
            print(f'{dest}: exists, skipped', flush=True)
            continue
        print(f'\n{dest} <- {tag}', flush=True)
        table = build_table(c, dest, tag, c.allowed_sources(dest), a, axis, pset)
        table.write_parquet(out)
        print(f'  rows {table.height}, sign accuracy {float(table["y"].mean()):.3f}, wrote {out}', flush=True)


def excluded_for(c, test):
    """Every screen sharing the test destination's family or lab (the test itself included)."""
    ft, lt = c.screens[test]['family'], c.screens[test]['lab']
    return {s for s, v in c.screens.items() if s == test or v['family'] == ft or v['lab'] == lt}


def train_dests(c, test, dests):
    ft, lt = c.screens[test]['family'], c.screens[test]['lab']
    return [d for d in dests if d != test and c.screens[d]['family'] != ft and c.screens[d]['lab'] != lt]


def fold_key(c, d, test):
    import hashlib
    src = sorted(s for s in c.allowed_sources(d) if s not in excluded_for(c, test))
    return src, f'{d}__{hashlib.md5("|".join(src).encode()).hexdigest()[:8]}'


def fold_tables(a):
    """Leak-free training tables (10-21 repair): a training destination's features and identity prediction are rebuilt
    from its allowed sources MINUS the outer test destination and its family/lab siblings. The first `cv` used tables
    built once per destination, so e.g. the HCT116 fold trained on K562 rows whose evidence included HCT116 and HEK293T,
    and the H1 fold trained on rows whose evidence included Whitehead H1."""
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    out_dir = a.out / 'folds'
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = {}
    for test in DEST_TABLE:
        for d in train_dests(c, test, list(DEST_TABLE)):
            src, key = fold_key(c, d, test)
            jobs[key] = (d, src)
    keys = sorted(jobs)
    if a.shard:
        i, n = (int(x) for x in a.shard.split('/'))
        keys = keys[i::n]
    for key in keys:
        d, src = jobs[key]
        out = out_dir / f'{key}.parquet'
        if out.exists():
            print(f'{key}: exists, skipped', flush=True)
            continue
        print(f'\n{key}: {d} from {len(src)} sources (dropped {sorted(set(c.allowed_sources(d)) - set(src))})',
              flush=True)
        table = build_table(c, d, DEST_TABLE[d], src, a, axis, pset)
        table.write_parquet(out)
        print(f'  rows {table.height}, sign accuracy {float(table["y"].mean()):.3f}, wrote {out}', flush=True)


def kstar(match):
    """Deepest prefix with purity >= 0.9 (all rows adjudicable here)."""
    pur = np.cumsum(match) / np.arange(1, match.size + 1)
    hit = np.flatnonzero(pur >= 0.9)
    return int(hit[-1] + 1) if hit.size else 0


def replay(df, key):
    """Mean over targets of k*/N_conf, walking the reference DE genes by `key` descending (uncommitted last)."""
    out = []
    for _, sub in df.group_by('target'):
        k = sub[key].to_numpy().astype(np.float64)
        committed = sub['sign'].to_numpy() != 0
        k = np.where(committed, k, -np.inf)
        o = np.argsort(-k, kind='stable')
        out.append(kstar(sub['y'].to_numpy()[o]) / sub.height)
    return float(np.mean(out))


def top_purity(df, key, frac=0.1):
    out = []
    for _, sub in df.group_by('target'):
        k = sub[key].to_numpy().astype(np.float64)
        n = max(1, int(round(frac * sub.height)))
        out.append(float(sub['y'].to_numpy()[np.argsort(-k, kind='stable')[:n]].mean()))
    return float(np.mean(out))


def cv(a):
    import lightgbm as lgb
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    c = Corpus(a.corpus)
    tabs = {d: pl.read_parquet(a.out / f'{d}.parquet') for d in DEST_TABLE if (a.out / f'{d}.parquet').exists()}
    params = dict(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=200,
                  colsample_bytree=0.8, verbose=-1)
    rows = []
    for test, df in tabs.items():
        train_d = train_dests(c, test, list(tabs))
        if a.leak_free:
            tr = pl.concat([pl.read_parquet(a.out / 'folds' / f'{fold_key(c, d, test)[1]}.parquet') for d in train_d])
        else:
            tr = pl.concat([tabs[d] for d in train_d])
        X, y = tr.select(FEATURES).to_numpy(), tr['y'].to_numpy()
        w = 1.0 / tr['n_conf'].to_numpy()
        gbm = lgb.LGBMClassifier(**params).fit(X, y, sample_weight=w)
        sc = StandardScaler().fit(X)
        lr = LogisticRegression(max_iter=2000).fit(sc.transform(X), y, sample_weight=w)
        Xt = df.select(FEATURES).to_numpy()
        df = df.with_columns(p_gbm=pl.Series(gbm.predict_proba(Xt)[:, 1]),
                             p_lr=pl.Series(lr.predict_proba(sc.transform(Xt))[:, 1]),
                             absv_cpm=pl.col('absv') * pl.col('cpm').pow(0.35))
        row = {'dest': test, 'trained_on': train_d, 'targets': df['target'].n_unique(), 'rows': df.height,
               'sign_acc': float(df['y'].mean())}
        for key in ('p_gbm', 'p_lr', 'jz', 'absv', 'absv_cpm'):
            row[f'reach_{key}'] = replay(df, key)
            row[f'top10_{key}'] = top_purity(df, key)
        rows.append(row)
        print(f"{test:26s} n_t {row['targets']:3d} acc {row['sign_acc']:.3f} | reach gbm {row['reach_p_gbm']:.4f} "
              f"lr {row['reach_p_lr']:.4f} jz {row['reach_jz']:.4f} |v| {row['reach_absv']:.4f} "
              f"|v|cpm {row['reach_absv_cpm']:.4f} | top10 gbm {row['top10_p_gbm']:.3f} jz {row['top10_jz']:.3f}",
              flush=True)
    d_gbm = np.array([r['reach_p_gbm'] - r['reach_jz'] for r in rows])
    print(f"\nGBM vs joint evidence: better in {int((d_gbm > 0).sum())}/{len(rows)}, mean {d_gbm.mean():+.4f} raw reach")
    d_lr = np.array([r['reach_p_lr'] - r['reach_jz'] for r in rows])
    print(f"LR  vs joint evidence: better in {int((d_lr > 0).sum())}/{len(rows)}, mean {d_lr.mean():+.4f} raw reach")
    name = 'cv_leakfree.json' if a.leak_free else 'cv.json'
    (a.out / name).write_text(json.dumps(rows, indent=1))
    print('wrote', a.out / name)


def build_de(a):
    """Companion data for P_de = P(gene is reference-DE | features): every DE row plus 15% of the other tested genes
    (CPM > 5 in the destination's controls), reweighted 1/0.15, for the same destinations and targets as `build`."""
    c = Corpus(a.corpus)
    axis = challenge.axis()
    rng = np.random.default_rng(0)
    for dest, tag in DEST_TABLE.items():
        out = a.out / f'{dest}.de_rows.parquet'
        if out.exists():
            print(f'{dest}: exists, skipped', flush=True)
            continue
        targets = sorted(pl.read_parquet(a.out / f'{dest}.parquet', columns=['target'])['target'].unique().to_list())
        genes = np.flatnonzero(c.mask(dest))
        gpos = {g: i for i, g in enumerate(axis[genes])}
        ref = reference(tag, a.min_sig).filter(pl.col('target').is_in(targets))
        ev = evidence(c, c.allowed_sources(dest), targets, genes, with_identity=True)
        V = ev['ident']
        z = np.load(ATLAS / dest / 'controls.npz')
        counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
        log_cpm, nonzero, cpm = control_stats(counts, genes)
        tested = cpm > 5.0
        cis1k = neighbours(targets, axis, 1_000)[:, genes]
        cis10k = neighbours(targets, axis, 10_000)[:, genes]
        tidx = {t: i for i, t in enumerate(targets)}
        de = np.zeros(V.shape, dtype=bool)
        rt = np.array([tidx[t] for t in ref['target'].to_list()])
        rg = np.array([gpos.get(g, -1) for g in ref['gene'].to_list()])
        de[rt[rg >= 0], rg[rg >= 0]] = True
        sel = tested[None, :] & (de | (rng.random(V.shape) < 0.15))
        tt, gg = np.nonzero(sel)
        f = features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt, gg)
        table = pl.DataFrame({'dest': dest, 'target': np.array(targets)[tt], 'is_de': de[tt, gg].astype(np.int8),
                              'w': np.where(de[tt, gg], 1.0, 1.0 / 0.15), **f})
        table.write_parquet(out)
        print(f'{dest}: rows {table.height}, DE share (weighted) '
              f'{float((table["is_de"] * table["w"]).sum() / table["w"].sum()):.4f}, wrote {out}', flush=True)


def fit_de(a, use):
    import lightgbm as lgb
    tr = pl.concat([pl.read_parquet(a.out / f'{d}.de_rows.parquet') for d in use])
    params = dict(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=200,
                  colsample_bytree=0.8, verbose=-1)
    return lgb.LGBMClassifier(**params).fit(tr.select(FEATURES).to_numpy(), tr['is_de'].to_numpy(),
                                            sample_weight=tr['w'].to_numpy())


def h1_w3(a):
    """Production-rule H1 heads for the W3 test: baseline (l1opt with joint evidence, then the Whitehead-H1 generic)
    and the unified W3 head (W2 flips, l1opt sizes from p_new, calls by P_de x max(2 p_new - 1, 0), p_new priority)."""
    import anndata as ad
    from percell_finish import H1_HEAD, h1_calibration, h1_jz_table, l1opt
    from build_s12_effects import add_generic
    c = Corpus(a.corpus)
    fam, lab = c.screens['vcc2025_h1_full']['family'], c.screens['vcc2025_h1_full']['lab']
    use = [d for d in DEST_TABLE if c.screens[d]['family'] != fam and c.screens[d]['lab'] != lab]
    head = np.load(H1_HEAD)
    T, G = head['targets'].astype(str), head['genes'].astype(str)
    lfc = head['lfc'].astype(np.float64)
    vis = ad.read_h5ad(Path.home() / 'vcc-data/campaign/20260909/fixtures/H1-fb06efce8856f773/visible.h5ad')
    assert list(vis.var_names) == list(G)
    counts = sp.csr_matrix(vis.X, dtype=np.float64)
    depth = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1.0)
    cpm = np.asarray((sp.diags(1e6 / depth) @ counts).mean(axis=0)).ravel()
    tested = cpm > 5.0
    ex = np.log10(cpm + 1e-9)
    cal = h1_calibration()
    cons = np.load(Path.home() / 'vcc-data/campaign/20261019/h1_consensus.npz')
    jz = cons['stouffer'].astype(np.float64)                 # aligned to this head's sign (as percell_finish reads it)
    L1, sign1 = l1opt(lfc, ex, cal, kappa=1.15, tested=tested, jz=jz, acc_jz=h1_jz_table())
    C1 = sign1 * np.abs(lfc)
    gen = np.load(Path.home() / 'vcc-data/campaign/20261008/codex_generic_h1/generics.npz')
    assert (gen['genes'].astype(str) == G).all()
    L_shr, C_shr, info = add_generic(L1, C1, gen['whitehead_h1'].astype(np.float64), 0.5, T, G)
    z_free = jz * np.sign(lfc)
    base_prio = np.clip(np.sign(C_shr) * z_free, -6, 6)
    np.savez_compressed(a.out / 'h1_w3_base.npz', targets=T, genes=G, lfc=L_shr.astype(np.float32),
                        call_lfc=C_shr.astype(np.float32), bulk_lfc=head['bulk_lfc'], priority=base_prio.astype(np.float32))
    print('baseline head written; generic flips', round(info['sign_flip_fraction_live'], 4), flush=True)
    # W2 sign confidence on this head: the SHR signs are those of `h1_shr_priority.npz` (l1opt keeps signs, add_generic
    # takes them from the same blended calls), so that file's P applies unchanged
    P = np.load(a.out / 'h1_shr_priority.npz')['priority'].astype(np.float64)
    live = (L_shr != 0) & tested[None, :]
    flip = live & (P < 0.25)
    sign_new = np.where(flip, -np.sign(L_shr), np.sign(L_shr))
    p_new = np.where(flip, 1.0 - P, P)
    tau = np.clip((p_new - 0.5) / np.maximum(p_new, 1e-9), 0, 1)
    nb = int(cal['nbins'])
    eb = np.clip(np.digitize(ex, cal['eedges'][1:-1]), 0, nb - 1)
    mag = cal['qtab'][eb[None, :].repeat(len(T), 0), np.clip(np.round(tau * 100).astype(int), 0, 100)]
    L_w3 = np.where(live, sign_new * np.maximum(mag * 1.15, 0.01), L_shr)
    C_w3 = np.where(live, sign_new * np.abs(C_shr), C_shr)
    # companion P_de on the same head (features of the emitted head before the flips, as trained)
    axis = challenge.axis()
    apos = {g: i for i, g in enumerate(axis)}
    keep = np.array([g in apos for g in G])
    genes = np.array([apos[g] for g in G[keep]])
    log_cpm, nonzero, _ = control_stats(vis.X, np.flatnonzero(keep))
    V = np.where(L_shr != 0, np.sign(L_shr) * np.abs(C_shr), 0.0)[:, keep]
    de_model = fit_de(a, use)
    Pde = np.zeros(L_shr.shape)
    Pde[:, keep] = score_matrix(de_model, c, c.allowed_sources('vcc2025_h1_full'), list(T), V, genes, log_cpm, nonzero,
                                axis[genes])
    callscore = np.where(tested[None, :], Pde * np.maximum(2.0 * p_new - 1.0, 0.0), 0.0)
    np.savez_compressed(a.out / 'h1_w3_unified.npz', targets=T, genes=G, lfc=L_w3.astype(np.float32),
                        call_lfc=C_w3.astype(np.float32), bulk_lfc=head['bulk_lfc'], priority=p_new.astype(np.float32),
                        callscore=callscore.astype(np.float32))
    # reported, not gating: how many of H1's reference DE genes each rule puts inside the 4,000 calls
    import glob
    real = pl.read_parquet(sorted(glob.glob(str(Path.home() / 'vcc-data/campaign/20261006/cclamp_h1/arms/x20_a12-*/score/de_real.parquet')))[0])
    real = real.filter((pl.col('p_adj') < 0.05) & (pl.col('target') != pl.col('feature')))
    gi, ti = {g: i for i, g in enumerate(G)}, {t: i for i, t in enumerate(T)}
    rt = np.array([ti[t] for t in real['target'].to_list()])
    rg = np.array([gi.get(g, -1) for g in real['feature'].to_list()])
    ok = rg >= 0
    rt, rg = rt[ok], rg[ok]
    for name, score in (('production |call_lfc| x CPM^0.35', np.where(tested[None, :], np.abs(C_shr) * cpm ** 0.35, 0.0)),
                        ('W3 P_de x max(2 p_new - 1, 0)', callscore)):
        inside = np.zeros(score.shape, dtype=bool)
        top = np.argpartition(-score, 4000, axis=1)[:, :4000]
        np.put_along_axis(inside, top, True, axis=1)
        inside &= score > 0
        print(f'  reference DE genes inside the 4,000 calls, {name}: {inside[rt, rg].mean():.3f}', flush=True)
    print('flipped share of live tested entries', round(float(flip[live].mean()), 4), '| W3 head written', flush=True)


def fit(tabs, use):
    import lightgbm as lgb
    tr = pl.concat([tabs[d] for d in use])
    params = dict(objective='binary', n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=200,
                  colsample_bytree=0.8, verbose=-1)
    return lgb.LGBMClassifier(**params).fit(tr.select(FEATURES).to_numpy(), tr['y'].to_numpy(),
                                            sample_weight=1.0 / tr['n_conf'].to_numpy())


def score_matrix(model, c, sources, targets, V, genes, log_cpm, nonzero, axis_names):
    """P(our sign is right) for every (target, gene) of V (targets x len(genes)), same features as training."""
    ev = evidence(c, sources, targets, genes)
    cis1k = neighbours(targets, axis_names, 1_000)
    cis10k = neighbours(targets, axis_names, 10_000)
    P = np.zeros(V.shape)
    tt, gg = np.meshgrid(np.arange(V.shape[0]), np.arange(V.shape[1]), indexing='ij')
    f = features(V, ev, log_cpm, nonzero, cis1k, cis10k, tt.ravel(), gg.ravel())
    X = np.column_stack([f[k] for k in FEATURES])
    P = model.predict_proba(X)[:, 1].reshape(V.shape)
    return np.where(V != 0, P, 0.0)


def h1(a):
    """The H1 fold's model (no H1-family destination in training) scores the production-type H1 head."""
    import anndata as ad
    from percell_finish import H1_HEAD
    c = Corpus(a.corpus)
    tabs = {d: pl.read_parquet(a.out / f'{d}.parquet') for d in DEST_TABLE if (a.out / f'{d}.parquet').exists()}
    fam, lab = c.screens['vcc2025_h1_full']['family'], c.screens['vcc2025_h1_full']['lab']
    use = [d for d in tabs if c.screens[d]['family'] != fam and c.screens[d]['lab'] != lab]
    print('training on', use, flush=True)
    model = fit(tabs, use)
    head = np.load(H1_HEAD)
    targets, hgenes = list(head['targets'].astype(str)), head['genes'].astype(str)
    axis = challenge.axis()
    apos = {g: i for i, g in enumerate(axis)}
    keep = np.array([g in apos for g in hgenes])
    genes = np.array([apos[g] for g in hgenes[keep]])
    V = head['call_lfc'].astype(np.float64)[:, keep]
    vis = ad.read_h5ad(Path.home() / 'vcc-data/campaign/20260909/fixtures/H1-fb06efce8856f773/visible.h5ad')
    assert list(vis.var_names) == list(hgenes)
    log_cpm, nonzero, _ = control_stats(vis.X, np.flatnonzero(keep))
    sources = c.allowed_sources('vcc2025_h1_full')
    P = score_matrix(model, c, sources, targets, V, genes, log_cpm, nonzero, axis[genes])
    prio = np.zeros((len(targets), len(hgenes)))
    prio[:, keep] = P
    out = a.out / 'h1_priority.npz'
    np.savez_compressed(out, targets=np.array(targets), genes=hgenes, priority=prio.astype(np.float32))
    print('wrote', out, '| mean P on nonzero calls', float(P[V != 0].mean()), flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('step', choices=['build', 'cv', 'h1', 'build_de', 'h1_w3', 'fold_tables'])
    p.add_argument('--leak-free', action='store_true', help='cv: train on the per-fold rebuilt tables (folds/)')
    p.add_argument('--shard', default='', help="fold_tables: 'i/n' builds every n-th table starting at i")
    p.add_argument('--corpus', type=Path, default=Path.home() / 'vcc-data/corpus_xctx')
    p.add_argument('--out', type=Path, default=Path.home() / 'vcc-data/campaign/20261021/w2')
    p.add_argument('--n-targets', type=int, default=300)
    p.add_argument('--min-sig', type=int, default=10)
    a = p.parse_args()
    {'build': build, 'cv': cv, 'h1': h1, 'build_de': build_de, 'h1_w3': h1_w3, 'fold_tables': fold_tables}[a.step](a)


if __name__ == '__main__':
    main()
