"""Leave-one-source-out benchmark for the pooled moment (pds, mse).

Each truth source is held out and predicted from the others, excluding any source from the
same cell line. Scored in the scorer's pooled space on the panel targets the truth covers:

  C    panel-level cosine, sum_t <dhat_t, d_t> / sqrt(sum ||dhat_t||^2 * sum <d_t^a, d_t^b>),
       with the truth's two disjoint halves giving an unbiased ||d_t||^2. At the budget
       boundary the board's raw mse is ~ 1 - 2 C sqrt(rho), so C is the mse readout.
  pds  retrieval of the true target among all truth targets by cosine, all panel genes
       excluded, the scorer's own rank rule.

Per-target amplitude allocation is scored separately: pds is invariant to it, C is not.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import itertools
import json
import time

import numpy as np
import pandas as pd

from vcc26.pooled_fusion import TS, agreement, fuse, load_source

DATA = DATA_ROOT
CELL_LINE = {'viperturb_k562': 'K562', 'replogle_k562_gwps': 'K562', 'orion_hct116': 'HCT116',
             'orion_hek293t': 'HEK293T', 'kolf2026': 'iPSC', 'tcell_rest': 'T', 'tcell_stim8hr': 'T',
             'tcell_stim48hr': 'T', 'vcc2025_h1': 'H1'}


def pds_score(pred, truth):
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    tn = truth / np.maximum(np.linalg.norm(truth, axis=1, keepdims=True), 1e-12)
    sim = pn @ tn.T
    diag = np.diag(sim)[:, None]
    closer = (sim > diag).sum(axis=1)
    ties = (sim == diag).sum(axis=1) - 1
    rank = closer + ties / 2.0
    return float(np.mean(1.0 - rank / (len(pred) - 1)))


def panel_cosine(pred, ta, tb, amp=None):
    t = 0.5 * (ta + tb)
    if amp is not None:
        pred = pred * amp[:, None]
    num = float(np.einsum('ij,ij->', pred, t))
    e_pred = float(np.einsum('ij,ij->', pred, pred))
    e_true = float(np.einsum('ij,ij->', ta, tb))
    return num / np.sqrt(max(e_pred, 1e-30) * max(e_true, 1e-30))


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--truths', default='viperturb_k562,tcell_rest,orion_hek293t,kolf2026')
    p.add_argument('--sources', default='viperturb_k562,replogle_k562_gwps,orion_hct116,orion_hek293t,'
                                        'kolf2026,tcell_rest,tcell_stim8hr,tcell_stim48hr')
    p.add_argument('--prior', type=float, default=1e5)
    p.add_argument('--out', type=Path, default=DATA / 'campaign/20261002/pooled_loso.json')
    a = p.parse_args()
    panel = pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str).to_numpy()
    genes = pd.read_csv(DATA / 'challenge2026/gene_names.csv').iloc[:, 0].astype(str).to_numpy()
    panel_cols = np.array([g in set(panel) for g in genes])
    names = sorted(set(a.sources.split(',')) | set(a.truths.split(',')))
    started = time.time()
    src = {}
    for n in names:
        src[n] = load_source(n, panel, genes, prior=a.prior)
        print(f'loaded {n}: {len(src[n].rows)} panel targets, {src[n].measured.sum()} genes, '
              f'{time.time() - started:.0f}s', flush=True)
    results = []
    for truth in a.truths.split(','):
        T = src[truth]
        allowed = [n for n in a.sources.split(',') if CELL_LINE[n] != CELL_LINE[truth]]
        keep_genes = T.measured & ~panel_cols
        rows = T.rows
        ta, tb, td = T.da[:, keep_genes], T.db[:, keep_genes], T.d[:, keep_genes]
        arms = {f'only:{n}': {n: 1.0} for n in allowed}
        arms['equal:all'] = {n: 1.0 for n in allowed}
        prod = [n for n in ('replogle_k562_gwps', 'orion_hct116') if n in allowed]
        if prod:
            arms['equal:' + '+'.join(prod)] = {n: 1.0 for n in prod}
        flex = [n for n in allowed if n in ('viperturb_k562', 'tcell_rest', 'tcell_stim8hr', 'tcell_stim48hr')]
        if flex:
            arms['flex3x'] = {n: (3.0 if n in flex else 1.0) for n in allowed}
            arms['flex_only'] = {n: 1.0 for n in flex}
        for tag, weights in arms.items():
            fused, den = fuse([src[n] for n in allowed], weights, len(panel), len(genes))
            covered = den[rows][:, keep_genes].sum(axis=1) > 0
            pred = fused[rows][:, keep_genes]
            # Transfer into the truth's own baseline, as the emitter does for a context.
            base = np.log1p(TS * T.control[keep_genes])
            pred = np.maximum(base[None, :] + pred, 0.0) - base[None, :]
            m = covered
            rec = {'truth': truth, 'arm': tag, 'n': int(m.sum()),
                   'C': panel_cosine(pred[m], ta[m], tb[m]), 'pds': pds_score(pred[m], td[m])}
            if tag == 'equal:all':
                A = agreement([src[n] for n in allowed], len(panel))[rows][m]
                A = np.nan_to_num(A, nan=0.0)
                norms = np.linalg.norm(pred[m], axis=1)
                for gamma in (0.5, 1.0, 2.0):
                    amp = np.clip(A, 0, None) ** gamma / np.maximum(norms, 1e-12)
                    rec[f'C_alloc_agree{gamma}'] = panel_cosine(pred[m], ta[m], tb[m], amp=amp)
                rec['C_unitnorm'] = panel_cosine(pred[m], ta[m], tb[m], amp=1.0 / np.maximum(norms, 1e-12))
                # Oracle-free reliability check: correlation of agreement with realised cosine.
                tt = 0.5 * (ta[m] + tb[m])
                real = np.einsum('ij,ij->i', pred[m], tt) / np.maximum(norms * np.sqrt(np.maximum(np.einsum('ij,ij->i', ta[m], tb[m]), 1e-30)), 1e-30)
                rec['corr_agree_realcos'] = float(np.corrcoef(A, real)[0, 1])
            results.append(rec)
            print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rec.items()}), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(results, indent=1))


if __name__ == '__main__':
    main()
