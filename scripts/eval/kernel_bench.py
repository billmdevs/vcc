"""Borrow strength across similar targets to beat the 95%-noise floor on source effects.

A source screen measures ~186 cells per target, and the split halves say the resulting
per-target effect is about 95% sampling noise -- which is the whole reason every transfer
predictor scores a cosine near 0.05 against a true cross-context conservation of 0.24-0.35.
Shrinking per gene recovers part of it; averaging over *functionally similar targets*
attacks the same problem from the other side, multiplying the effective cell count by the
size of the neighbourhood instead of shrinking the estimate toward zero.

Two similarity sources, neither of which reads the held-out context:
  depmap  correlation of DepMap CRISPR gene-effect profiles across ~1,100 cell lines,
          the standard co-essentiality signal, external to every screen here.
  effect  cosine similarity of the source screen's own effects, computed on one half and
          applied to smooth the other, so the smoothing never reuses the noise it removes.

Scored against the held-out context's split-half signal, so the number is the cosine with
its TRUE effect -- what the metric's noise-corrected ratio rewards.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import time

import numpy as np
import pandas as pd
import polars as pl

from vcc26.atlas import CONTROL, Screen, profile
from vcc26.provenance import atomic_json, file_identity

DATA = DATA_ROOT
OUT = DATA / 'campaign/20260912/kernel_bench'
DEPMAP = DATA / 'raw/depmap/CRISPRGeneEffect.csv'


def axis():
    return pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()


def essential():
    names = set()
    for n in ['replogle_k562_essential', 'replogle_rpe1']:
        names |= set(pd.read_parquet(DATA / f'signatures/{n}.stats.pert.parquet').target)
    return names - {CONTROL}


def halves(screen, targets, genes, names):
    s = screen.halves(targets, genes)
    c = screen.control_halves(genes)
    a = profile(s[0]) - profile(c[0])[None, :]
    b = profile(s[1]) - profile(c[1])[None, :]
    a[:, ~screen.measured[genes]] = 0.0
    b[:, ~screen.measured[genes]] = 0.0
    column = {g: i for i, g in enumerate(names)}
    for i, t in enumerate(targets):
        if t in column:
            a[i, column[t]] = b[i, column[t]] = 0.0
    return a, b


def shrink(a, b):
    noise = ((a - b) ** 2 / 4.0).mean(axis=0)
    signal = np.maximum((a * b).mean(axis=0), 0.0)
    return 0.5 * (a + b) * (signal / np.maximum(signal + noise, 1e-12))[None, :]


def depmap_similarity(targets):
    """Correlation of DepMap gene-effect profiles, restricted to the requested symbols."""
    header = pl.read_csv(DEPMAP, n_rows=0).columns
    wanted = {t: c for t in targets for c in header if c == t or c.startswith(f'{t} (')}
    if len(wanted) < 10:
        raise ValueError(f'DepMap covers only {len(wanted)} of {len(targets)} targets')
    frame = pl.read_csv(DEPMAP, columns=list(wanted.values()))
    matrix = frame.to_numpy().astype(np.float64)
    ok = np.isfinite(matrix).all(axis=1)
    matrix = matrix[ok]
    matrix -= matrix.mean(axis=0, keepdims=True)
    matrix /= np.maximum(np.linalg.norm(matrix, axis=0, keepdims=True), 1e-12)
    order = list(wanted)
    return order, matrix.T @ matrix


def smooth(effects, similarity, order, rows_of, k, self_weight):
    """Average each target's effect with its k most similar targets' effects.

    `similarity` is indexed by `order`; `rows_of` maps a similarity index back to the row
    of `effects`. Only positive similarities contribute, and the target keeps weight
    `self_weight` so the neighbourhood supplements its own estimate rather than replacing
    it.
    """
    index = {t: i for i, t in enumerate(order)}
    out = effects.copy()
    for target in order:
        j = index.get(target)
        if j is None or target not in rows_of:
            continue
        scores = similarity[j].copy()
        scores[j] = -np.inf
        pick = np.argpartition(-scores, min(k, scores.size - 1))[:k]
        pick = pick[np.isfinite(scores[pick]) & (scores[pick] > 0)]
        chosen = [(rows_of[order[p]], scores[p]) for p in pick if order[p] in rows_of]
        if not chosen:
            continue
        neighbours = np.array([c[0] for c in chosen])
        weights = np.array([c[1] for c in chosen], dtype=np.float64)
        mine = rows_of[target]
        out[mine] = ((self_weight * effects[mine] + (weights[:, None] * effects[neighbours]).sum(axis=0))
                     / (self_weight + weights.sum()))
    return out


def evaluate(name, pred, ya, yb, energy):
    norm = float((pred * pred).sum())
    if norm <= 0:
        return {'arm': name, 'cosine': 0.0, 'mse': 1.0, 'scaled_mse': 0.0}
    inner = 0.5 * float((pred * ya).sum() + (pred * yb).sum())
    cos = inner / np.sqrt(norm * energy)
    mse = 1.0 - cos ** 2
    return {'arm': name, 'cosine': float(cos), 'mse': float(mse),
            'scaled_mse': float(min(max((0.989 - mse) / 0.953, 0.0), 1.0))}


def run(held_name, screens, source_name, panel='challenge', n=400, min_cells=100,
        min_source=50, neighbourhood=(5, 20, 50), self_weights=(0.5, 1.0, 3.0), pool_size=4000, seed=0):
    names_all = axis()
    held = Screen.load(screens[held_name])
    source = Screen.load(screens[source_name])
    genes = np.flatnonzero(held.measured)
    names = names_all[genes]
    exclude = essential()
    eligible = [t for t in held.targets.target
                if t != CONTROL and t not in exclude and held.cells.get(t, 0) >= min_cells
                and source.cells.get(t, 0) >= min_source]
    if panel == 'challenge':
        wanted = set(pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str))
        eligible = sorted(set(eligible) & wanted)
    elif len(eligible) > n:
        eligible = sorted(np.random.default_rng(seed).choice(eligible, size=n, replace=False).tolist())
    else:
        eligible = sorted(eligible)
    ya, yb = halves(held, eligible, genes, names)
    energy = float((ya * yb).sum())

    # The pool the neighbourhoods are drawn from: the panel plus many other targets the
    # source measured, so a panel target can borrow from genes outside the panel.
    extra = [t for t in source.targets.target
             if t != CONTROL and source.cells[t] >= min_source and t not in set(eligible)]
    extra = sorted(np.random.default_rng(seed).choice(extra, size=min(pool_size, len(extra)), replace=False).tolist())
    pool = eligible + extra
    sa, sb = halves(source, pool, genes, names)
    print(f'held out {held_name} from {source_name}: {len(eligible)} panel targets, '
          f'{len(pool)} in the smoothing pool, {len(genes)} genes, energy {energy:.1f}', flush=True)

    rows_of = {t: i for i, t in enumerate(pool)}
    results = []
    base = shrink(sa, sb)[:len(eligible)]
    results.append(evaluate('plugin', 0.5 * (sa + sb)[:len(eligible)], ya, yb, energy))
    results.append(evaluate('shrunk', base, ya, yb, energy))

    kinds = {}
    try:
        order, similarity = depmap_similarity(pool)
        kinds['depmap'] = (order, similarity)
        print(f'  depmap similarity over {len(order)} of {len(pool)} targets', flush=True)
    except Exception as exc:  # noqa: BLE001 - an absent or partial DepMap must not stop the effect kernel
        print(f'  depmap unavailable: {exc}', flush=True)
    # Cross-half effect similarity: built on half A, used to smooth half B and vice versa,
    # so a target's own sampling noise never enters its own neighbourhood weights.
    for tag, left, right in [('effectAB', sa, sb), ('effectBA', sb, sa)]:
        norm = np.maximum(np.linalg.norm(left, axis=1, keepdims=True), 1e-12)
        kinds[tag] = (list(pool), (left / norm) @ (left / norm).T)

    shrunk = shrink(sa, sb)
    for kind, (order, similarity) in kinds.items():
        for k in neighbourhood:
            for w in self_weights:
                if kind == 'effectAB':
                    smoothed = smooth(sb, similarity, order, rows_of, k, w)
                elif kind == 'effectBA':
                    smoothed = smooth(sa, similarity, order, rows_of, k, w)
                else:
                    smoothed = smooth(shrunk, similarity, order, rows_of, k, w)
                results.append(evaluate(f'{kind}_k{k}_w{w:g}', smoothed[:len(eligible)], ya, yb, energy))
    return {'held_out': held_name, 'source': source_name, 'panel': panel,
            'targets': len(eligible), 'pool': len(pool), 'genes': int(len(genes)),
            'energy': energy, 'results': results}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held', required=True)
    p.add_argument('--source', required=True)
    p.add_argument('--screens', required=True)
    p.add_argument('--panel', choices=['random', 'challenge'], default='challenge')
    p.add_argument('--n', type=int, default=400)
    # Sweeping 27 configurations over a 4,200-target pool is hours of Python-loop work for a
    # binary question. The pool size is pure benchmark cost: production smooths the 300 panel
    # targets only, so a small pool answers "does this help at all" at a fraction of it.
    p.add_argument('--neighbourhood', default='5,20,50')
    p.add_argument('--self-weights', default='0.5,1.0,3.0')
    p.add_argument('--pool-size', type=int, default=4000)
    a = p.parse_args()
    screens = dict(pair.split('=') for pair in a.screens.split(','))
    started = time.time()
    out = run(a.held, screens, a.source, panel=a.panel, n=a.n,
              neighbourhood=tuple(int(x) for x in a.neighbourhood.split(',')),
              self_weights=tuple(float(x) for x in a.self_weights.split(',')),
              pool_size=a.pool_size)
    out.update(seconds=round(time.time() - started, 1), code=file_identity(__file__))
    OUT.mkdir(parents=True, exist_ok=True)
    atomic_json(OUT / f'kernel_{a.held}_from_{a.source}_{a.panel}.json', out)
    print()
    print(pd.DataFrame(out['results']).set_index('arm').round(4).to_string())
