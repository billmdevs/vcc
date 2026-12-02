"""Directional accuracy of the production construction, which gates five of six members.

The expression error is settled by the pooled cosine, but `fid`, `reach`, `jac` and `nmae`
are decided by whether the SIGN of the prediction is right on the genes the reference calls
significant, and how deep that stays true down our own confidence ranking. Codex's effects
scored 0.515 there at every depth -- chance -- and the candidate's forecast currently gives
the new construction no credit or debit for it, which leaves the largest term unmeasured.

A held-out screen stands in for a context. Its two halves define the reference set without a
DE table: a gene counts as confidently non-null for a target when the halves agree on its
sign and the full effect clears `z` times its split-half noise. That set is a real-side
decision, identical for every predictor compared here.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import sys

import numpy as np
import pandas as pd

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable

from build_matched_effects import SCREEN_LINE, line_similarity, scored_to_lfc, shrunk_effect
from vcc26.atlas import CONTROL, Screen, profile, realize
from vcc26.provenance import atomic_json, file_identity

DATA = DATA_ROOT
OUT = DATA / 'campaign/20260912/direction'


def axis():
    return pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()


def held_model(screen_name):
    models = pd.read_csv(DATA / 'raw/depmap/Model.csv')
    key = 'ModelID' if 'ModelID' in models.columns else models.columns[0]
    label = 'StrippedCellLineName' if 'StrippedCellLineName' in models.columns else 'CellLineName'
    by_name = {str(r[label]).upper(): str(r[key]) for _, r in models.iterrows() if isinstance(r[label], str)}
    return by_name.get(SCREEN_LINE.get(screen_name, ''))


def run(held_name, sources, gamma=1.0, scale=0.50, z=2.0, min_cells=100, floor_cpm=1.0, clip=3.0):
    names_all = axis()
    held = Screen.load(held_name)
    loaded = {}
    for name in sources:
        if name != held_name:
            try:
                loaded[name] = Screen.load(name)
            except FileNotFoundError:
                print(f'  skipping {name}', flush=True)
    genes = np.arange(len(names_all))
    wanted = set(pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str))
    targets = sorted(t for t in held.targets.target
                     if t != CONTROL and held.cells.get(t, 0) >= min_cells and t in wanted)
    model = held_model(held_name)
    similarity = line_similarity(model, list(loaded))
    weights = {n: max(similarity[n], 0.0) ** gamma for n in loaded}

    effects, present = {}, {}
    for name, screen in loaded.items():
        effects[name], present[name] = shrunk_effect(screen, targets, genes)
    stack = np.stack([effects[n] for n in loaded])
    mask = np.stack([present[n].astype(float) * weights[n] for n in loaded])
    combined = np.einsum('st,stg->tg', mask, stack) / np.maximum(mask.sum(axis=0), 1e-12)[:, None]
    control = held.control_proportions(genes)
    pred = realize(control, scored_to_lfc(combined * scale, control, floor_cpm=floor_cpm, clip=clip))

    s = held.halves(targets, genes)
    c = held.control_halves(genes)
    a = profile(s[0]) - profile(c[0])[None, :]
    b = profile(s[1]) - profile(c[1])[None, :]
    column = {g: i for i, g in enumerate(names_all)}
    for i, t in enumerate(targets):
        if t in column:
            a[i, column[t]] = b[i, column[t]] = pred[i, column[t]] = 0.0
    full = 0.5 * (a + b)
    noise = np.sqrt(np.maximum(((a - b) ** 2) / 4.0, 1e-12))
    # Real-side definition of the reference set, identical for every predictor compared.
    confident = (np.sign(a) == np.sign(b)) & (np.abs(full) > z * noise) & (full != 0)
    budgets = confident.sum(axis=1)
    print(f'held out {held_name}: {len(targets)} panel targets; confident set median '
          f'{np.median(budgets):.0f} genes per target (quartiles '
          f'{np.quantile(budgets, 0.25):.0f}/{np.quantile(budgets, 0.75):.0f})', flush=True)

    # Centring each target's effect across genes, as a second arm. Renormalising a profile
    # after concentrating change on a few genes pushes every other gene the other way, so if
    # our few genes differ from the truth's, the bulk signs anti-correlate while the cosine
    # stays positive on the minority that carry the magnitude. That is exactly the shape of
    # the measured 0.375 at full depth, and `fid` draws from the bulk.
    arms = {'raw': pred, 'centred': pred - pred.mean(axis=1, keepdims=True)}
    for i, t in enumerate(targets):
        if t in column:
            arms['centred'][i, column[t]] = 0.0

    report = {}
    for name, matrix in arms.items():
        rows, hits_by_depth = [], {}
        for depth in (0.05, 0.1, 0.25, 0.5, 1.0):
            hits = []
            for i in range(len(targets)):
                pool = np.flatnonzero(confident[i])
                if pool.size < 10:
                    continue
                ranked = pool[np.argsort(-np.abs(matrix[i][pool]))]
                k = max(1, int(round(depth * ranked.size)))
                hits.append(float(np.mean(np.sign(matrix[i][ranked[:k]]) == np.sign(full[i][ranked[:k]]))))
            rows.append({'depth': depth, 'sign_accuracy': float(np.mean(hits)), 'targets': len(hits)})
            hits_by_depth[depth] = float(np.mean(hits))
        everywhere = []
        for i in range(len(targets)):
            ranked = np.argsort(-np.abs(matrix[i]))[:6000]
            ok = full[i][ranked] != 0
            everywhere.append(float(np.mean(np.sign(matrix[i][ranked][ok]) == np.sign(full[i][ranked][ok]))))
        inner = 0.5 * float((matrix * a).sum() + (matrix * b).sum())
        norm = float((matrix * matrix).sum())
        energy = float((a * b).sum())
        cosine = inner / np.sqrt(max(norm, 1e-12) * max(energy, 1e-12))
        print(f'  [{name}] ' + '  '.join(f'{d:.0%}:{v:.4f}' for d, v in hits_by_depth.items())
              + f'  | top6000 {np.mean(everywhere):.4f}  cosine {cosine:.4f}', flush=True)
        report[name] = {'depths': rows, 'sign_accuracy_top6000': float(np.mean(everywhere)),
                        'cosine': float(cosine)}
    return {'held_out': held_name, 'targets': len(targets), 'z': z, 'gamma': gamma, 'scale': scale,
            'arms': report, 'weights': {n: weights[n] for n in loaded}, 'code': file_identity(__file__)}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held', default='orion_hct116')
    p.add_argument('--sources', default='replogle_k562_gwps,orion_hct116,orion_hek293t,'
                                        'tcell_rest,tcell_stim8hr,tcell_stim48hr,vcc2025_h1')
    p.add_argument('--gamma', type=float, default=1.0)
    p.add_argument('--scale', type=float, default=0.50)
    p.add_argument('--z', type=float, default=2.0)
    a = p.parse_args()
    out = run(a.held, a.sources.split(','), gamma=a.gamma, scale=a.scale, z=a.z)
    OUT.mkdir(parents=True, exist_ok=True)
    atomic_json(OUT / f'direction_{a.held}.json', out)
