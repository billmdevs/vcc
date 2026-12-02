"""On-panel, non-fitness, cross-study source benchmark built from data already in hand.

WHY THIS EXISTS. Every fixture we score sources on -- H1, HepG2, Jurkat, RPE1 -- holds 13, 0, 0
and 0 of the 300 challenge targets. On 2026-10-01 a corpus swap measured +19% effect cosine on H1
and +0.108 on HepG2, coverage-controlled and consistent, and it was an artifact: the two libraries
driving it (`replogle_rpe1`, `replogle_k562_essential`) cover ZERO of the challenge panel. A source
cannot be selected on a fixture whose panel it does not share.

WHAT THIS IS. Feng 2026 `GenomeWideScreen_NonFitnessGenes` is held out as a pseudo-context and
predicted from the other source libraries. It is the only asset we hold that is simultaneously
(a) on-panel -- 100 of the 300 challenge targets, (b) non-fitness, matching the panel's character
rather than the essential-gene fixtures', and (c) an independent study and platform from both
Replogle and X-Atlas.

TWO CAVEATS THAT MUST TRAVEL WITH EVERY NUMBER IT PRODUCES.
  * Feng is 34 iPSC donor lines -- PLURIPOTENT. The challenge contexts are JURKAT / HELA / CAL33,
    all differentiated. A pluripotent-adjacent source can win here for the same lineage reason KOLF
    wins on H1 (JOURNAL 2026-10-01). None of the sources tested below is pluripotent, which weakens
    but does not remove the confound.
  * Feng's median depth is 28 cells per target, so its log2FCs are noisy and every cosine here is
    attenuated. That attenuation is the same for all arms, so the RANKING is informative while the
    LEVEL is not comparable to a deep fixture's.

It is a source-selection screen, not a board forecast. A survivor still needs emitted-cell
confirmation on three contexts.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse
import itertools
import numpy as np
import polars as pl

DATA = DATA_ROOT
SIG = DATA / 'signatures'
HELD = 'feng_nonfitness'
SOURCES = ['replogle_k562_gwps', 'xatlas_hct116', 'xatlas_hek293t']


def panel():
    """The 300 challenge targets. NOT from context_*.h5ad -- those hold only the released
    non-targeting controls, so their `target_gene` is uniformly 'non-targeting'."""
    f = pl.read_csv(DATA / 'challenge2026/pert_counts.csv')
    out = sorted(set(f['target_gene'].cast(pl.Utf8).to_list()) - {'non-targeting'})
    if len(out) != 300:
        raise ValueError(f'expected 300 challenge targets, read {len(out)}')
    return out


def read(name, targets, genes):
    ti = {t: i for i, t in enumerate(targets)}
    gi = {g: i for i, g in enumerate(genes)}
    f = (pl.scan_parquet(SIG / f'{name}.de.parquet')
           .filter(pl.col('target').is_in(targets) & pl.col('gene').is_in(genes))
           .select('target', 'gene', 'log2_fold_change').collect())
    m = np.zeros((len(targets), len(genes)))
    have = np.zeros_like(m, dtype=bool)
    r = np.array([ti[t] for t in f['target']], dtype=np.intp)
    c = np.array([gi[g] for g in f['gene']], dtype=np.intp)
    v = f['log2_fold_change'].to_numpy().astype(float)
    good = np.isfinite(v)
    m[r[good], c[good]] = v[good]
    have[r[good], c[good]] = True
    return m, have


def metrics(pred, real, live):
    """Per-target cosine on the held-out study, and retrieval over the evaluated panel."""
    p, r = pred[live], real[live]
    n = np.linalg.norm(p, axis=1) * np.linalg.norm(r, axis=1)
    ok = n > 0
    cos = np.divide((p * r).sum(1), n, out=np.zeros(len(p)), where=ok)[ok]
    pn = p / np.maximum(np.linalg.norm(p, axis=1, keepdims=True), 1e-12)
    rn = r / np.maximum(np.linalg.norm(r, axis=1, keepdims=True), 1e-12)
    d = 1.0 - pn @ rn.T
    hit = [1.0 - int((d[i] < d[i, i]).sum()) / d.shape[1] for i in np.flatnonzero(ok)]
    return float(cos.mean()), float(np.median(cos)), float(np.mean(hit)), int(ok.sum())


def main(a):
    pan = panel()
    held_t = pl.scan_parquet(SIG / f'{HELD}.de.parquet').select('target').unique().collect()['target'].to_list()
    targets = sorted(set(map(str, held_t)) & set(pan))
    print(f'challenge panel {len(pan)}; {HELD} covers {len(targets)} of them -- the evaluation set\n')

    gsets = []
    for n in [HELD] + SOURCES:
        g = pl.scan_parquet(SIG / f'{n}.de.parquet').select('gene').unique().collect()['gene'].to_list()
        gsets.append(set(map(str, g)))
        print(f'  {n:24s} {len(gsets[-1]):6d} genes')
    genes = sorted(set.intersection(*gsets))
    print(f'  common gene axis: {len(genes)}\n')

    real, rhave = read(HELD, targets, genes)
    src = {s: read(s, targets, genes) for s in SOURCES}
    for s in SOURCES:
        print(f'  {s:24s} covers {src[s][1].any(1).sum():3d}/{len(targets)} evaluation targets')

    own = np.zeros((len(targets), len(genes)), dtype=bool)
    gi = {g: i for i, g in enumerate(genes)}
    for i, t in enumerate(targets):
        j = gi.get(t)
        if j is not None:
            own[i, j] = True                      # issue #172: never score a target's own gene
    real = np.where(own, 0.0, real)

    live_all = rhave.any(1)
    rows = []
    for k in range(1, len(SOURCES) + 1):
        for combo in itertools.combinations(SOURCES, k):
            num = np.zeros_like(real)
            den = np.zeros_like(real)
            for s in combo:
                m, h = src[s]
                num += np.where(h, m, 0.0)
                den += h
            pred = np.where(own, 0.0, np.divide(num, np.maximum(den, 1), where=True))
            live = live_all & (den.sum(1) > 0)
            rows.append((metrics(pred, real, live), combo))
    rows.sort(key=lambda x: -x[0][0])
    print(f'\n{"cos":>8} {"median":>8} {"retr":>7} {"n":>4}  corpora')
    for (mu, md, rt, n), combo in rows:
        tag = '  <-- SHIPPED PAIR' if list(combo) == SOURCES[:2] else ''
        tag += '  ** includes the unused hek293t' if 'xatlas_hek293t' in combo and not tag else ''
        print(f'{mu:8.4f} {md:8.4f} {rt:7.4f} {n:4d}  '
              f'{"+".join(c.replace("replogle_","R.").replace("xatlas_","X.") for c in combo)}{tag}')
    sh = next(r for r in rows if list(r[1]) == SOURCES[:2])
    print(f'\nshipped pair {sh[0][0]:.4f}  |  best {rows[0][0][0]:.4f} ({"+".join(rows[0][1])})  '
          f'delta {rows[0][0][0]-sh[0][0]:+.4f}')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    main(p.parse_args())


def paired_bootstrap(arms, real, src, own, targets, draws=5000, seed=0):
    """Paired target bootstrap of arm-minus-shipped, on the SAME resampled targets."""
    def build(combo):
        num = np.zeros_like(real); den = np.zeros_like(real)
        for s in combo:
            m, h = src[s]
            num += np.where(h, m, 0.0); den += h
        return np.where(own, 0.0, np.divide(num, np.maximum(den, 1), where=True)), den.sum(1) > 0

    def per_target(pred):
        n = np.linalg.norm(pred, axis=1) * np.linalg.norm(real, axis=1)
        return np.divide((pred * real).sum(1), n, out=np.zeros(len(real)), where=n > 0)

    def retrieval(pred):
        pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
        rn = real / np.maximum(np.linalg.norm(real, axis=1, keepdims=True), 1e-12)
        d = 1.0 - pn @ rn.T
        return np.array([1.0 - int((d[i] < d[i, i]).sum()) / d.shape[1] for i in range(len(real))])

    built = {c: build(c) for c in arms}
    cos = {c: per_target(p) for c, (p, _) in built.items()}
    ret = {c: retrieval(p) for c, (p, _) in built.items()}
    base = arms[0]
    rng = np.random.default_rng(seed)
    idx = np.arange(len(targets))
    print(f'\npaired target bootstrap, {draws} draws, vs {"+".join(base)}')
    print(f'{"arm":42s} {"d_cos":>9} {"95% CI":>20} {"d_retr":>9} {"95% CI":>20}')
    for c in arms[1:]:
        dc, dr = [], []
        for _ in range(draws):
            b = rng.choice(idx, len(idx), replace=True)
            dc.append(cos[c][b].mean() - cos[base][b].mean())
            dr.append(ret[c][b].mean() - ret[base][b].mean())
        dc, dr = np.array(dc), np.array(dr)
        lo, hi = np.percentile(dc, [2.5, 97.5]); rlo, rhi = np.percentile(dr, [2.5, 97.5])
        name = "+".join(x.replace("replogle_", "R.").replace("xatlas_", "X.") for x in c)
        print(f'{name:42s} {dc.mean():+9.4f} [{lo:+.4f},{hi:+.4f}] {dr.mean():+9.4f} [{rlo:+.4f},{rhi:+.4f}]')
