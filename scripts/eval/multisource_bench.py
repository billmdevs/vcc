"""Recover the universal response component from several noisy source contexts.

The pairwise ceiling says two contexts' true effects agree at cosine 0.24-0.35 while
their measured effects agree at 0.02, so the loss is estimation noise rather than
biology. Writing a source's effect as a universal part plus a context-specific part,
a conservation of c2 between two contexts means the universal part alone correlates
with any one context at sqrt(c2) -- 0.59 at 0.35, above what the leader's expression
error implies. This measures how much of that is actually recoverable from the
estimates we have, by denoising each source and combining them.

Every arm is scored against the held-out context's split-half signal, so the number
reported is the cosine with its TRUE effect, which is what the metric's noise-
corrected ratio rewards. Nothing reads the held-out context's own responses.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import time

import numpy as np
import pandas as pd

from vcc26.atlas import CONTROL, Screen, profile
from vcc26.provenance import atomic_json, file_identity

DATA = DATA_ROOT
OUT = DATA / 'campaign/20260912/multisource'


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
    column = {g: i for i, g in enumerate(names)}
    for i, t in enumerate(targets):
        if t in column:
            a[i, column[t]] = b[i, column[t]] = 0.0
    return a, b


def components(matrix, k):
    import torch
    device = 'cuda' if torch.cuda.is_available() else 'cpu'
    x = torch.as_tensor(np.ascontiguousarray(matrix), dtype=torch.float32, device=device)
    _, _, v = torch.pca_lowrank(x, q=min(int(k) + 10, min(x.shape) - 1), center=False, niter=4)
    out = v[:, :int(k)].T.double().cpu().numpy()
    del x, v
    torch.cuda.empty_cache()
    return out


def shrink(a, b, prior=None):
    """Per-gene empirical-Bayes shrinkage from the two halves of one screen.

    The halves differ only by sampling, so their difference estimates the noise and
    their product the signal; the posterior weight is the signal's share. Applied per
    gene across the panel rather than per cell, because that is the axis on which the
    noise is homogeneous.
    """
    full = 0.5 * (a + b)
    noise = ((a - b) ** 2 / 4.0).mean(axis=0)
    signal = np.maximum((a * b).mean(axis=0), 0.0)
    weight = signal / np.maximum(signal + noise, 1e-12)
    return full * weight[None, :]


def evaluate(name, pred, ya, yb, energy, rows):
    if pred is None or not np.isfinite(pred).all():
        return None
    norm = float((pred * pred).sum())
    if norm <= 0:
        return {'arm': name, 'cosine': 0.0, 'mse': 1.0, 'scaled_mse': 0.0, 'covered': int(rows)}
    inner = 0.5 * float((pred * ya).sum() + (pred * yb).sum())
    cos = inner / np.sqrt(norm * energy)
    mse = 1.0 - cos ** 2
    # The scale that minimises the expression error for THIS estimator. The campaign has
    # been submitting 0.9; every held-out measurement puts the optimum far below it, and
    # the value is needed directly, not just through the error it produces.
    return {'arm': name, 'cosine': float(cos), 'mse': float(mse), 'alpha': float(inner / norm),
            'scaled_mse': float(min(max((0.989 - mse) / 0.953, 0.0), 1.0)), 'covered': int(rows)}


def run(held_name, screens, n=400, min_cells=100, min_source=50, ranks=(10, 30, 100),
        basis_targets=3000, seed=0, panel='random', keep_essential=False):
    names_all = axis()
    held = Screen.load(screens[held_name])
    sources = {c: Screen.load(s) for c, s in screens.items() if c != held_name}
    # The held-out context's own gene axis, NOT the intersection over every source: K562
    # GWPS measures a third of the panel and intersecting on it threw away 11,046 of the
    # 18,533 scored genes. A source's unmeasured genes are zeroed per source instead.
    genes = np.flatnonzero(held.measured)
    names = names_all[genes]
    # The challenge panel excludes common essentials, so they are excluded by default. A
    # screen built from an essential-gene library (Nadig's Jurkat and HepG2) has no panel
    # left under that rule, and predicting it is the closest proxy we have for context A.
    exclude = set() if keep_essential else essential()
    eligible = [t for t in held.targets.target
                if t != CONTROL and t not in exclude and held.cells.get(t, 0) >= min_cells
                and sum(s.cells.get(t, 0) >= min_source for s in sources.values()) >= 2]
    if panel == 'challenge':
        # The competition's 300 are a deliberately strong set; a random draw of eligible
        # targets is a different and easier-to-be-wrong-about population.
        wanted = set(pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str))
        eligible = sorted(set(eligible) & wanted)
    elif len(eligible) > n:
        eligible = sorted(np.random.default_rng(seed).choice(eligible, size=n, replace=False).tolist())
    else:
        eligible = sorted(eligible)
    if len(eligible) < 20:
        raise ValueError(f'only {len(eligible)} usable targets')
    ya, yb = halves(held, eligible, genes, names)
    energy = float((ya * yb).sum())
    print(f'held out {held_name}: {len(eligible)} targets, {len(genes)} shared genes, energy {energy:.1f}', flush=True)

    plug, shrunk, present, lowrank, share = {}, {}, {}, {}, {}
    for context, screen in sources.items():
        rows = [t for t in eligible if screen.cells.get(t, 0) >= min_source]
        mask = np.array([t in set(rows) for t in eligible])
        a, b = halves(screen, rows, genes, names)
        a[:, ~screen.measured[genes]] = 0.0
        b[:, ~screen.measured[genes]] = 0.0
        full = np.zeros_like(ya)
        full[mask] = 0.5 * (a + b)
        sh = np.zeros_like(ya)
        sh[mask] = shrink(a, b)
        plug[context], shrunk[context], present[context] = full, sh, mask
        # What fraction of this source's measured effect is signal: the two halves agree
        # only on signal, so this is the attenuation every transfer from it suffers.
        m = 0.5 * (a + b)
        share[context] = float((a * b).sum() / max(float((m * m).sum()), 1e-12))
        pool = [t for t in screen.targets.target if t != CONTROL and screen.cells[t] >= min_cells]
        draw = sorted(np.random.default_rng(seed).choice(pool, size=min(basis_targets, len(pool)), replace=False).tolist())
        ba, bb = halves(screen, draw, genes, names)
        lowrank[context] = (shrink(ba, bb), mask)
        print(f'  {context}: {int(mask.sum())} of {len(eligible)} targets covered, '
              f'signal share {share[context]:.3f}, basis from {len(draw)}', flush=True)

    results = []
    for context in sources:
        results.append(evaluate(f'{context}_plugin', plug[context], ya, yb, energy, present[context].sum()))
        results.append(evaluate(f'{context}_shrunk', shrunk[context], ya, yb, energy, present[context].sum()))
    stack = np.stack([plug[c] for c in sources])
    weight = np.stack([present[c].astype(float) for c in sources])
    total = np.maximum(weight.sum(axis=0), 1e-9)
    results.append(evaluate('mean_plugin', np.einsum('st,stg->tg', weight, stack) / total[:, None], ya, yb, energy, len(eligible)))
    stack_s = np.stack([shrunk[c] for c in sources])
    mean_shrunk = np.einsum('st,stg->tg', weight, stack_s) / total[:, None]
    results.append(evaluate('mean_shrunk', mean_shrunk, ya, yb, energy, len(eligible)))
    # Uniform averaging let the noisiest source dilute the best one, so weight each
    # source by its own signal share -- a quantity read from that source alone.
    precision = np.array([share[c] for c in sources])
    pw = weight * precision[:, None]
    pt = np.maximum(pw.sum(axis=0), 1e-9)
    results.append(evaluate('precision_weighted_shrunk',
                            np.einsum('st,stg->tg', pw, stack_s) / pt[:, None], ya, yb, energy, len(eligible)))
    # The weighting the production builder uses, validated here before it ships: sources
    # weighted by how much their cell line resembles the held-out one in DepMap bulk
    # expression, which is the comparison that does not rank chemistry.
    try:
        from build_matched_effects import SCREEN_LINE, line_similarity
        import pandas as _pd
        models = _pd.read_csv(DATA / 'raw/depmap/Model.csv')
        key = 'ModelID' if 'ModelID' in models.columns else models.columns[0]
        label = 'StrippedCellLineName' if 'StrippedCellLineName' in models.columns else 'CellLineName'
        by_name = {str(r[label]).upper(): str(r[key]) for _, r in models.iterrows() if isinstance(r[label], str)}
        held_line = SCREEN_LINE.get(screens[held_name])
        held_model = by_name.get(held_line) if held_line else None
        if held_model:
            similarity = line_similarity(held_model, [screens[c] for c in sources])
            for gamma in (1.0, 2.0, 4.0):
                w = np.array([max(similarity[screens[c]], 0.0) ** gamma for c in sources])
                lw = weight * w[:, None]
                lt = np.maximum(lw.sum(axis=0), 1e-9)
                results.append(evaluate(f'line_weighted_shrunk_g{gamma:g}',
                                        np.einsum('st,stg->tg', lw, stack_s) / lt[:, None],
                                        ya, yb, energy, len(eligible)))
            print('  line similarity: ' + ', '.join(f'{c} {similarity[screens[c]]:.3f}' for c in sources), flush=True)
    except Exception as exc:  # noqa: BLE001 - a missing DepMap must not stop the other arms
        print(f'  line weighting unavailable: {exc}', flush=True)

    for k in ranks:
        projected = []
        for context in sources:
            source_matrix, mask = lowrank[context]
            v = components(source_matrix, k)
            p = np.zeros_like(ya)
            p[mask] = (shrunk[context][mask] @ v.T) @ v
            projected.append(p)
            results.append(evaluate(f'{context}_shrunk_lowrank{k}', p, ya, yb, energy, mask.sum()))
        combined = np.einsum('st,stg->tg', weight, np.stack(projected)) / total[:, None]
        results.append(evaluate(f'mean_shrunk_lowrank{k}', combined, ya, yb, energy, len(eligible)))
    return {'held_out': held_name, 'sources': list(sources), 'targets': len(eligible),
            'genes': int(len(genes)), 'energy': energy, 'results': [r for r in results if r]}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held', required=True)
    p.add_argument('--screens', required=True)
    p.add_argument('--n', type=int, default=400)
    p.add_argument('--ranks', default='10,30,100')
    p.add_argument('--panel', choices=['random', 'challenge'], default='random')
    p.add_argument('--keep-essential', action='store_true')
    p.add_argument('--min-cells', type=int, default=100)
    a = p.parse_args()
    screens = dict(pair.split('=') for pair in a.screens.split(','))
    started = time.time()
    out = run(a.held, screens, n=a.n, ranks=tuple(int(x) for x in a.ranks.split(',')),
              panel=a.panel, keep_essential=a.keep_essential, min_cells=a.min_cells)
    out.update(seconds=round(time.time() - started, 1), code=file_identity(__file__), screens=screens)
    OUT.mkdir(parents=True, exist_ok=True)
    atomic_json(OUT / f'multisource_{a.held}.json', out)
    print()
    print(pd.DataFrame(out['results']).set_index('arm').round(4).to_string())
