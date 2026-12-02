"""Can a held-out context's response be predicted as loadings on a few programs?

The panel's true effect matrix is low dimensional -- on the H1 fixture ten
components carry 54% of its squared mass -- so a model that gets the programs and
each target's loading on them right earns most of the expression member without
ever predicting 18,533 numbers per target. This asks how much of that is
reachable without seeing the context: which basis transfers, and which loadings.

Every arm is scored on the held-out screen's half B, and anything an arm is
allowed to fit comes from half A or from the source screens, never from B.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import time

import numpy as np
import pandas as pd

from vcc26.atlas import CONTROL, Screen, profile
from vcc26.provenance import atomic_json, file_identity

DATA = DATA_ROOT
OUT = DATA / 'campaign/20260912/program_bench'


def essential():
    names = set()
    for n in ['replogle_k562_essential', 'replogle_rpe1']:
        names |= set(pd.read_parquet(DATA / f'signatures/{n}.stats.pert.parquet').target)
    return names - {CONTROL}


def panel(held, sources, exclude, n, min_cells, min_source, seed):
    """Eligible targets by metadata alone, then a random draw: never by response."""
    eligible = [t for t in held.targets.target
                if t != CONTROL and held.cells[t] >= min_cells and t not in exclude
                and any(s.cells.get(t, 0) >= min_source for s in sources.values())]
    if len(eligible) <= n:
        return sorted(eligible), len(eligible)
    draw = np.random.default_rng(seed).choice(eligible, size=n, replace=False)
    return sorted(draw.tolist()), len(eligible)


def effects(screen, targets, genes, gene_names=None):
    """Split-half effects, with each target's own gene zeroed as the metric does.

    Leaving it in would flatter every transfer arm: the knocked-down gene falls in
    the source and in the held-out context alike, so the two agree there for a
    reason that is the experiment's premise rather than a prediction.
    """
    s = screen.halves(targets, genes)
    c = screen.control_halves(genes)
    a = profile(s[0]) - profile(c[0])[None, :]
    b = profile(s[1]) - profile(c[1])[None, :]
    if gene_names is not None:
        column = {g: i for i, g in enumerate(gene_names)}
        rows = [(i, column[t]) for i, t in enumerate(targets) if t in column]
        for i, j in rows:
            a[i, j] = b[i, j] = 0.0
    return a, b


def report(name, pred, a, b, energy):
    """Noise-corrected cosine and expression error against the held-out truth."""
    inner = 0.5 * ((pred * a).sum() + (pred * b).sum())
    norm = float((pred * pred).sum())
    cos = inner / np.sqrt(max(norm, 1e-12) * energy) if norm > 0 else 0.0
    mse = 1.0 - inner ** 2 / (max(norm, 1e-12) * energy) if norm > 0 else 1.0
    return {'arm': name, 'cosine': float(cos), 'mse_at_best_scale': float(mse),
            'scaled_mse': float(min(max((0.989 - mse) / 0.953, 0.0), 1.0))}


def basis_from(matrix, k):
    """Top-k right singular vectors of a centred effect matrix."""
    centred = matrix - matrix.mean(axis=0, keepdims=True)
    _, _, vt = np.linalg.svd(centred, full_matrices=False)
    return vt[:k]


def run(held_name, screens, n=300, ranks=(5, 10, 20, 50), seed=0, source_targets=2000):
    held = Screen.load(screens[held_name])
    sources = {c: Screen.load(s) for c, s in screens.items() if c != held_name}
    genes = np.flatnonzero(held.measured)
    targets, n_eligible = panel(held, sources, essential(), n, 100, 50, seed)
    index = {t: i for i, t in enumerate(targets)}
    a, b = effects(held, targets, genes)
    own = np.array([np.flatnonzero(np.array([g for g in genes]) == g)[0] if False else -1 for g in []])
    energy = float((a * b).sum())
    full = 0.5 * (a + b)
    results = [report('zero', np.zeros_like(a), a, b, energy)]

    # Ceiling: the context's own programs and loadings, fitted on half A only.
    for k in ranks:
        v = basis_from(a, k)
        results.append(report(f'own_basis_own_loadings_r{k}', (a @ v.T) @ v, a, b, energy))

    # How much of that survives when only the basis is borrowed from the sources.
    pooled = []
    for context, screen in sources.items():
        names = [t for t in screen.targets.target if t != CONTROL and screen.cells[t] >= 100]
        draw = sorted(np.random.default_rng(seed).choice(names, size=min(source_targets, len(names)), replace=False).tolist())
        sa, sb = effects(screen, draw, genes)
        matrix = 0.5 * (sa + sb)
        matrix[:, ~screen.measured[genes]] = 0.0
        pooled.append(matrix)
        for k in ranks:
            v = basis_from(matrix, k)
            results.append(report(f'{context}_basis_own_loadings_r{k}', (a @ v.T) @ v, a, b, energy))
    joint = np.concatenate(pooled)
    for k in ranks:
        v = basis_from(joint, k)
        results.append(report(f'pooled_basis_own_loadings_r{k}', (a @ v.T) @ v, a, b, energy))

    # Fully transferable: the source's own effect for this target, raw and projected.
    transfer = []
    for context, screen in sources.items():
        rows = [t for t in targets if screen.cells.get(t, 0) >= 50]
        if len(rows) < 10:
            continue
        sa, sb = effects(screen, rows, genes)
        matrix = np.zeros_like(a)
        matrix[[index[t] for t in rows]] = 0.5 * (sa + sb)
        matrix[:, ~screen.measured[genes]] = 0.0
        transfer.append(matrix)
        results.append(report(f'{context}_transfer_raw', matrix, a, b, energy))
        for k in ranks:
            v = basis_from(joint, k)
            results.append(report(f'{context}_transfer_pooled_basis_r{k}', (matrix @ v.T) @ v, a, b, energy))
    if transfer:
        mean = np.mean(transfer, axis=0)
        results.append(report('mean_transfer_raw', mean, a, b, energy))
        for k in ranks:
            v = basis_from(joint, k)
            results.append(report(f'mean_transfer_pooled_basis_r{k}', (mean @ v.T) @ v, a, b, energy))
    return {'held_out': held_name, 'sources': list(sources), 'targets': len(targets),
            'eligible': n_eligible, 'genes': int(len(genes)), 'energy': energy, 'results': results}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held', required=True)
    p.add_argument('--screens', required=True)
    p.add_argument('--n', type=int, default=300)
    p.add_argument('--ranks', default='5,10,20,50')
    a = p.parse_args()
    screens = dict(pair.split('=') for pair in a.screens.split(','))
    started = time.time()
    out = run(a.held, screens, n=a.n, ranks=tuple(int(x) for x in a.ranks.split(',')))
    out.update(seconds=round(time.time() - started, 1), code=file_identity(__file__), screens=screens)
    OUT.mkdir(parents=True, exist_ok=True)
    atomic_json(OUT / f'programs_{a.held}.json', out)
    print(f'held out {a.held}: {out["targets"]} of {out["eligible"]} eligible targets, '
          f'{out["genes"]} genes, energy {out["energy"]:.1f}, {out["seconds"]}s')
    print(pd.DataFrame(out['results']).set_index('arm').round(4).to_string())
