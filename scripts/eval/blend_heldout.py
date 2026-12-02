"""Blend the incumbent pooled direction with multi-source count fusion, scored held out.

Effect space only (no emission), in the scorer's pooled log1p(CPM/20) space, against a
held-out screen's two disjoint halves: C is the noise-corrected panel cosine that sets the
board's raw mse at the optimum amplitude, pds the scorer's retrieval rule with all panel
genes excluded. The incumbent direction is the production HybridPredictor config with any
corpus from the truth's own cell line removed; the fused direction never sees the truth's
cell line either. Directions are unit-normalised per target and blended; the per-target
amplitude is the fused norm.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd

from vcc26.hybrid import HybridPredictor
from vcc26.pooled_fusion import TS, denoise, fuse, load_source, source_programs

DATA = DATA_ROOT
LINE = {'viperturb_k562': 'K562', 'replogle_k562_gwps': 'K562', 'orion_hct116': 'HCT116',
        'orion_hek293t': 'HEK293T', 'kolf2026': 'iPSC', 'tcell_rest': 'T', 'tcell_stim8hr': 'T',
        'tcell_stim48hr': 'T', 'vcc2025_h1': 'H1'}
CORPUS_LINE = {'replogle_k562_gwps': 'K562', 'xatlas_hct116': 'HCT116', 'xatlas_hek293t': 'HEK293T'}
WEIGHTS = {'replogle_k562_gwps': 1, 'viperturb_k562': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
           'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}


def pds(pred, truth):
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    tn = truth / np.maximum(np.linalg.norm(truth, axis=1, keepdims=True), 1e-12)
    s = pn @ tn.T
    d = np.diag(s)[:, None]
    r = (s > d).sum(1) + ((s == d).sum(1) - 1) / 2
    return float(np.mean(1 - r / (len(pred) - 1)))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('truth')
    p.add_argument('--center', type=int, default=1)
    p.add_argument('--pc', type=int, default=0, help='denoise each source onto its own top-k programs')
    p.add_argument('--gate-cpm', type=float, default=0.0,
                   help='soft gate on the fused effect by destination expression: cpm/(cpm+tau)')
    a = p.parse_args()
    axis = pd.read_csv(DATA / 'challenge2026/gene_names.csv').iloc[:, 0].astype(str).to_numpy()
    panel = pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str).to_numpy()
    T = load_source(a.truth, panel, axis, center=False)
    targets = panel[T.rows]
    line = LINE[a.truth]
    cfg = json.loads((DATA / 'submissions/20260929_cap_grade/effects/config.json').read_text())
    cfg = cfg.get('identity', {}).get('config', cfg)
    cfg = dict(cfg)
    cfg['corpora'] = [c for c in cfg.get('corpora', ['replogle_k562_gwps', 'xatlas_hct116'])
                      if CORPUS_LINE.get(c) != line]
    if line == 'T':
        cfg['mix'] = 0.0
    lfc = HybridPredictor(cfg).predict(list(targets), T.control)
    scale = float(cfg.get('scale', 1.0))
    cap = float(cfg.get('trans_cap', 8.0))
    lfc = np.clip(lfc * scale, -cap, cap)
    q = T.control[None, :] * np.exp2(lfc)
    q /= q.sum(1, keepdims=True)
    base = np.log1p(TS * T.control)
    inc = np.log1p(TS * q) - base[None, :]
    sources = [load_source(n, panel, axis, center=bool(a.center)) for n in WEIGHTS if LINE[n] != line]
    if a.pc > 0:
        cache = DATA / 'campaign/20261002/programs'
        cache.mkdir(parents=True, exist_ok=True)
        for s in sources:
            f = cache / f'{s.name}_k{a.pc}.npz'
            if not f.exists():
                mean, V = source_programs(s.name, axis, a.pc)
                np.savez(f, mean=mean, V=V)
            with np.load(f) as z:
                mean, V = z['mean'], z['V']
            if a.center:
                mean = np.zeros_like(mean)    # the loader already removed the common mode
            denoise(s, mean, V)
    fused, _ = fuse(sources, WEIGHTS, len(panel), len(axis))
    if a.gate_cpm > 0:
        cpm = T.control * 1e6
        fused = fused * (cpm / (cpm + a.gate_cpm))[None, :]
    fused = np.maximum(base[None, :] + fused[T.rows], 0.0) - base[None, :]
    keep = T.measured & ~np.isin(axis, panel)
    ta, tb = T.da[:, keep].astype(float), T.db[:, keep].astype(float)
    tt, et = 0.5 * (ta + tb), float((ta * tb).sum())
    I, F = inc[:, keep], fused[:, keep]
    nI = np.linalg.norm(I, axis=1, keepdims=True)
    nF = np.linalg.norm(F, axis=1, keepdims=True)
    live = (nI[:, 0] > 0) & (nF[:, 0] > 0)
    print(f'{a.truth}: {int(live.sum())} targets with both directions; incumbent corpora {cfg["corpora"]}, '
          f'T-cell mix {cfg.get("mix")}', flush=True)
    for lam in (0.0, 0.2, 0.35, 0.5, 0.65, 0.8, 1.0):
        U = (1 - lam) * I / np.maximum(nI, 1e-12) + lam * F / np.maximum(nF, 1e-12)
        U = U / np.maximum(np.linalg.norm(U, axis=1, keepdims=True), 1e-12) * nF
        U, t, A, B = U[live], tt[live], ta[live], tb[live]
        C = float((U * t).sum() / np.sqrt((U * U).sum() * (A * B).sum()))
        print(f'  lam {lam:.2f}  C {C:.4f}  pds {pds(U, t):.4f}', flush=True)
    U = I[live]
    print(f'  incumbent with its own amplitude  C {float((U * tt[live]).sum() / np.sqrt((U * U).sum() * (ta[live] * tb[live]).sum())):.4f}', flush=True)


if __name__ == '__main__':
    main()
