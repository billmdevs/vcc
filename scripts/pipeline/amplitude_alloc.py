"""Per-target amplitude allocation for the pooled moment, scored held out.

The blend direction (lambda 0.35) is fixed; only each target's amplitude changes. pds is
invariant to it; the panel-level cosine C (mse) is not: the optimal amplitude of a unit
direction u_p is its expected projection <u_p, d_p>, so energy belongs on targets whose
response is both large and predictable. Candidate rule a_p = m_p^beta * A_p^gamma, with m_p the
fused-source norm and A_p the mean pairwise cosine between sources (clipped at a floor).
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd

from vcc26.hybrid import HybridPredictor
from vcc26.pooled_fusion import TS, agreement, fuse, load_source

DATA = DATA_ROOT
LINE = {'viperturb_k562': 'K562', 'replogle_k562_gwps': 'K562', 'orion_hct116': 'HCT116',
        'orion_hek293t': 'HEK293T', 'kolf2026': 'iPSC', 'tcell_rest': 'T', 'tcell_stim8hr': 'T',
        'tcell_stim48hr': 'T', 'vcc2025_h1': 'H1'}
CORPUS_LINE = {'replogle_k562_gwps': 'K562', 'xatlas_hct116': 'HCT116', 'xatlas_hek293t': 'HEK293T'}
WEIGHTS = {'replogle_k562_gwps': 1, 'viperturb_k562': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
           'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}


DEPMAP_ID = {'orion_hct116': 'ACH-000971', 'viperturb_k562': 'ACH-000551', 'orion_hek293t': 'ACH-000049'}


def essentiality(targets, model_id):
    """-(CRISPR gene effect) of each target in a DepMap line, and the pan-line mean, clipped at 0."""
    import pandas as pd
    ge = pd.read_csv(DATA / 'raw/depmap/CRISPRGeneEffect.csv', index_col=0)
    ge.columns = [c.split(' (')[0] for c in ge.columns]
    ge = ge.loc[:, ~ge.columns.duplicated()]
    pan = (-ge.mean(axis=0)).clip(lower=0).reindex(targets).fillna(0).to_numpy()
    if model_id is None or model_id not in ge.index:
        return pan, pan
    own = (-ge.loc[model_id]).clip(lower=0).reindex(targets).fillna(0).to_numpy()
    return own, pan


def run(truth, lam=0.35):
    axis = pd.read_csv(DATA / 'challenge2026/gene_names.csv').iloc[:, 0].astype(str).to_numpy()
    panel = pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str).to_numpy()
    if truth == 'vcc2025_h1':
        inc = np.load(DATA / 'campaign/20261001/corpus3/incumbent.npz')
        panel = inc['targets'].astype(str)
    T = load_source(truth, panel, axis, center=False)
    targets = panel[T.rows]
    line = LINE[truth]
    cfg = json.loads((DATA / 'submissions/20260929_cap_grade/effects/config.json').read_text())
    cfg = dict(cfg.get('identity', {}).get('config', cfg))
    cfg['corpora'] = [c for c in cfg.get('corpora', ['replogle_k562_gwps', 'xatlas_hct116']) if CORPUS_LINE.get(c) != line]
    lfc = np.clip(HybridPredictor(cfg).predict(list(targets), T.control) * float(cfg.get('scale', 1.0)),
                  -float(cfg.get('trans_cap', 8.0)), float(cfg.get('trans_cap', 8.0)))
    q = T.control[None, :] * np.exp2(lfc)
    q /= q.sum(1, keepdims=True)
    base = np.log1p(TS * T.control)
    inc_d = np.log1p(TS * q) - base[None, :]
    srcs = [load_source(n, panel, axis, center=True) for n in WEIGHTS if LINE[n] != line]
    fused, _ = fuse(srcs, WEIGHTS, len(panel), len(axis))
    A = np.nan_to_num(agreement(srcs, len(panel))[T.rows], nan=0.0)
    fused = np.maximum(base[None, :] + fused[T.rows], 0.0) - base[None, :]
    keep = T.measured & ~np.isin(axis, panel)
    I, F = inc_d[:, keep], fused[:, keep]
    ta, tb = T.da[:, keep].astype(float), T.db[:, keep].astype(float)
    nI, nF = np.linalg.norm(I, axis=1), np.linalg.norm(F, axis=1)
    live = (nI > 0) & (nF > 0)
    U = (1 - lam) * I / np.maximum(nI, 1e-12)[:, None] + lam * F / np.maximum(nF, 1e-12)[:, None]
    U = U / np.maximum(np.linalg.norm(U, axis=1), 1e-12)[:, None]
    U, ta, tb, nF, nI, A = U[live], ta[live], tb[live], nF[live], nI[live], A[live]
    tt = 0.5 * (ta + tb)
    proj = np.einsum('ij,ij->i', U, tt)            # unbiased per-target projection on the truth
    e_true = float((ta * tb).sum())
    out = {}
    for beta in (0.5, 1.0):
        for gamma in (0.5, 1.0):
            amp = nF ** beta * np.clip(A, 0.02, None) ** gamma
            C = float((amp * proj).sum() / np.sqrt((amp ** 2).sum() * e_true))
            out[(beta, gamma)] = C
    own, pan = essentiality(targets[live], DEPMAP_ID.get(truth))
    base_amp = nF ** 0.5 * np.clip(A, 0.02, None)
    for kappa in (0.5, 1.0, 2.0, 4.0):
        for tag, ess in (('own', own), ('pan', pan)):
            amp = base_amp * (1 + kappa * ess)
            out[f'ess_{tag}_k{kappa}'] = float((amp * proj).sum() / np.sqrt((amp ** 2).sum() * e_true))
    amp_inc = nI
    out['incumbent_norm'] = float((amp_inc * proj).sum() / np.sqrt((amp_inc ** 2).sum() * e_true))
    oracle = np.clip(proj, 0, None)
    out['oracle'] = float((oracle * proj).sum() / np.sqrt((oracle ** 2).sum() * e_true))
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--truths', default='vcc2025_h1,orion_hct116,orion_hek293t,viperturb_k562')
    a = p.parse_args()
    res = {t: run(t) for t in a.truths.split(',')}
    keys = list(next(iter(res.values())).keys())
    print(f'{"rule":22s} ' + ' '.join(f'{t[:10]:>10s}' for t in res) + '      mean')
    for k in keys:
        vals = [res[t][k] for t in res]
        print(f'{str(k):22s} ' + ' '.join(f'{v:10.4f}' for v in vals) + f'  {np.mean(vals):8.4f}')
