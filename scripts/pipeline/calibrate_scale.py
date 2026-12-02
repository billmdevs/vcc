"""The global scale for the production effects, measured on the production code path.

Every published entry has used scale 0.9. The held-out benchmarks put the optimal scale
near 0.39 -- but for THEIR estimator, whose effects live in scored space, while the builder
emits log2 ratios whose median row norm is 217. The two numbers are not interchangeable, so
this measures the multiplier directly on what `build_matched_effects` actually writes.

A held-out atlas screen stands in for a challenge context: its own responses are the truth,
its control cells give the composition the effects are realized against, and the sources and
weights are exactly the production ones with the held-out screen removed.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable

from build_matched_effects import GROUP, SCREEN_LINE, line_similarity, scored_to_lfc, shrunk_effect
from vcc26.atlas import CONTROL, Screen, profile, realize
from vcc26.provenance import atomic_json, file_identity

DATA = DATA_ROOT
OUT = DATA / 'campaign/20260912/calibrate'


def axis():
    return pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()


def held_model(screen_name):
    models = pd.read_csv(DATA / 'raw/depmap/Model.csv')
    key = 'ModelID' if 'ModelID' in models.columns else models.columns[0]
    label = 'StrippedCellLineName' if 'StrippedCellLineName' in models.columns else 'CellLineName'
    by_name = {str(r[label]).upper(): str(r[key]) for _, r in models.iterrows() if isinstance(r[label], str)}
    return by_name.get(SCREEN_LINE.get(screen_name, ''))


def run(held_name, sources, gamma=1.0, panel='challenge', min_cells=100,
        floor_cpm=1.0, clip=3.0):
    names_all = axis()
    held = Screen.load(held_name)
    loaded = {}
    for name in sources:
        if name == held_name:
            continue
        try:
            loaded[name] = Screen.load(name)
        except FileNotFoundError:
            print(f'  skipping {name}', flush=True)
    genes = np.arange(len(names_all))
    wanted = set(pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str))
    targets = sorted(t for t in held.targets.target
                     if t != CONTROL and held.cells.get(t, 0) >= min_cells
                     and (t in wanted if panel == 'challenge' else True))
    if len(targets) < 20:
        raise ValueError(f'only {len(targets)} targets')
    model = held_model(held_name)
    if not model:
        raise ValueError(f'no DepMap line for {held_name}')
    similarity = line_similarity(model, list(loaded))
    # The SAME grouping the builder applies -- one vote per cell type, split among that
    # type's screens. Computing the weights independently here meant this script validated
    # a weighting the builder does not ship, which is the one thing it exists to prevent.
    members = {}
    for name in loaded:
        members.setdefault(GROUP.get(name, name), []).append(name)
    weights = {n: max(similarity[n], 0.0) ** gamma / len(members[GROUP.get(n, n)]) for n in loaded}

    effects, present = {}, {}
    for name, screen in loaded.items():
        effects[name], present[name] = shrunk_effect(screen, targets, genes)
    stack = np.stack([effects[n] for n in loaded])
    mask = np.stack([present[n].astype(float) * weights[n] for n in loaded])
    combined = np.einsum('st,stg->tg', mask, stack) / np.maximum(mask.sum(axis=0), 1e-12)[:, None]

    # Truth and composition from the held-out screen, exactly as the scorer would read them.
    s = held.halves(targets, genes)
    c = held.control_halves(genes)
    a = profile(s[0]) - profile(c[0])[None, :]
    b = profile(s[1]) - profile(c[1])[None, :]
    column = {g: i for i, g in enumerate(names_all)}
    for i, t in enumerate(targets):
        if t in column:
            a[i, column[t]] = b[i, column[t]] = 0.0
    energy = float((a * b).sum())
    control = held.control_proportions(genes)

    print(f'held out {held_name}: {len(targets)} panel targets, energy {energy:.1f}, '
          f'median row norm of effect {np.median(np.linalg.norm(combined, axis=1)):.3f}', flush=True)
    print('  weights: ' + ', '.join(f'{n} {weights[n] / sum(weights.values()):.2f}' for n in loaded), flush=True)
    def measure(pred):
        pred = pred.copy()
        for i, t in enumerate(targets):
            if t in column:
                pred[i, column[t]] = 0.0
        norm = float((pred * pred).sum())
        inner = 0.5 * float((pred * a).sum() + (pred * b).sum())
        cos = inner / np.sqrt(max(norm, 1e-12) * energy)
        return cos, inner / max(norm, 1e-12), (norm - 2 * inner + energy) / energy

    rows = []
    print('  round trip = converted to the emitter\'s gated, clipped multiplier and realized back', flush=True)
    for scale in [0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0]:
        cos, best, at_one = measure(combined * scale)
        # What the submission actually carries: the scored-space effect survives the trip
        # through the emitter's parameterisation only if the gate and clip are harmless.
        trip = realize(control, scored_to_lfc(combined * scale, control, floor_cpm=floor_cpm, clip=clip))
        rcos, rbest, rat = measure(trip)
        rows.append({'scale': scale, 'cosine': round(cos, 4), 'mse_at_this_scale': round(at_one, 4),
                     'further_multiplier': round(best, 4), 'mse_at_best': round(1 - cos ** 2, 4),
                     'roundtrip_cosine': round(rcos, 4), 'roundtrip_mse': round(rat, 4),
                     'scaled_mse_at_this_scale': round(min(max((0.989 - at_one) / 0.953, 0.0), 1.0), 4),
                     'roundtrip_scaled_mse': round(min(max((0.989 - rat) / 0.953, 0.0), 1.0), 4)})
        print(f'  scale {scale:5.2f}: cosine {cos:6.4f} mse {at_one:8.4f} (x{best:5.2f} optimal) '
              f'| round trip cosine {rcos:6.4f} mse {rat:8.4f} scaled {rows[-1]["roundtrip_scaled_mse"]:+.4f}', flush=True)
    best = min(rows, key=lambda r: r['mse_at_this_scale'])
    recommended = best['scale'] * best['further_multiplier']
    print(f'\nrecommended production scale: {recommended:.4f} '
          f'(mse {best["mse_at_best"]:.4f}, scaled {min(max((0.989 - best["mse_at_best"]) / 0.953, 0.0), 1.0):+.4f})', flush=True)
    return {'held_out': held_name, 'gamma': gamma, 'panel': panel, 'targets': len(targets),
            'energy': energy, 'rows': rows, 'recommended_scale': recommended,
            'weights': {n: weights[n] for n in loaded}, 'code': file_identity(__file__)}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held', default='orion_hct116')
    p.add_argument('--sources', default='replogle_k562_gwps,orion_hct116,orion_hek293t,'
                                        'tcell_rest,tcell_stim8hr,tcell_stim48hr,vcc2025_h1')
    p.add_argument('--gamma', type=float, default=1.0)
    p.add_argument('--floor-cpm', type=float, default=1.0)
    p.add_argument('--clip', type=float, default=3.0)
    a = p.parse_args()
    out = run(a.held, a.sources.split(','), gamma=a.gamma, floor_cpm=a.floor_cpm, clip=a.clip)
    OUT.mkdir(parents=True, exist_ok=True)
    atomic_json(OUT / f'scale_{a.held}.json', out)
