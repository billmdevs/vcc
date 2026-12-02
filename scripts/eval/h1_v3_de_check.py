"""Safety check before the v3 entry model enters the per-cell (DE) head: H1 fixture, official Wilcoxon table.

Journal rule since S7 (-0.049 on the board from a DE-head change): every DE-head change goes through the H1 fixture's
official tables first. The fixture has no predictive value for the board's DE MAGNITUDE (G2: x700 over), so this is a
direction/safety check only: does mixing the model's held-out H1 prediction into the production head's `call_lfc`
raise sign accuracy and reach on H1's reference-significant genes, or collapse them the way S7's generic did?

The model is trained leave-one-out exactly as in `panel_screen_v3.py` (no H1-family context trains, no H1-family
source is a feature). Its prediction lives in the scored space; arms mix it in as is and after mapping it to the head's
log2-ratio space at the head's 5 CPM pseudocount (d lfc / d log1p(TS x) at H1's control expression).
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import json
import sys

import numpy as np
import polars as pl
import scipy.sparse as sp
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from blend_bulk_abc import TS  # noqa: E402
from h1_operator_de_check import ANCH_FID, ANCH_REACH, DEST, HEAD, REAL, kstar  # noqa: E402
from panel_screen_v3 import model_predictions  # noqa: E402
from xcontext_entry_model_v2 import expr_profile  # noqa: E402
from xcontext_gate import Corpus, unit  # noqa: E402


def main():
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    c = Corpus(DATA_ROOT / 'corpus_xctx')
    axis = challenge.axis()
    f = np.load(HEAD)
    targets, hgenes = f['targets'].astype(str), f['genes'].astype(str)
    call = f['call_lfc'].astype(np.float64)
    hpos = {g: i for i, g in enumerate(hgenes)}
    genes = np.flatnonzero(c.mask(DEST))
    hosts = [s for s in c.screens if (ATLAS / s / 'controls.npz').exists() and expr_profile(s, np.arange(10)) is not None]
    tg = [t for t in targets if any(t in c.rows(s) for s in c.allowed_sources(DEST))]
    cache = DATA_ROOT / 'campaign/20261018/v3_preds/h1_head_lam2_s012.npz'
    if cache.exists():
        Pm = np.load(cache)['pred'].astype(np.float64)
    else:
        Pm, _ = model_predictions(c, DEST, tg, genes, hosts, 2.0, 0.1, 400, [0, 1, 2], dev)
        np.savez_compressed(cache, pred=Pm.astype(np.float32), targets=np.array(tg))
    ens = unit(Pm).mean(axis=0)
    z = np.load(ATLAS / DEST / 'controls.npz')
    counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
    share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
    share /= share.sum()
    jac = (1 + TS * share) / (TS * (share + 5e-6) * np.log(2))
    cols = np.array([hpos.get(g, -1) for g in axis[genes]])
    ok = cols >= 0
    tpos = {t: i for i, t in enumerate(targets)}
    M = np.zeros((2, len(targets), len(hgenes)))
    for r, t in enumerate(tg):
        M[0, tpos[t], cols[ok]] = ens[r, ok]
        M[1, tpos[t], cols[ok]] = (ens[r] * jac[genes])[ok]
    has = np.linalg.norm(M[0], axis=1) > 0

    df = pl.read_parquet(REAL, columns=['target', 'feature', 'log2_fold_change', 'p_adj'])
    rows = {t[0] if isinstance(t, tuple) else t: s for t, s in df.partition_by('target', as_dict=True).items()}

    def score(P):
        accs, reaches = [], []
        for ti, t in enumerate(targets):
            sub = rows.get(t)
            if sub is None or not has[ti]:
                continue
            feat = sub['feature'].to_numpy()
            rl = sub['log2_fold_change'].to_numpy().astype(np.float64)
            padj = sub['p_adj'].to_numpy().astype(np.float64)
            gi = np.array([hpos.get(g, -1) for g in feat])
            m = (gi >= 0) & (feat != t) & (padj < 0.05)
            gi, rl = gi[m], rl[m]
            if len(gi) < 10:
                continue
            v = P[ti, gi]
            den = np.isfinite(rl) & (rl != 0)
            accs.append(float(np.mean(np.sign(v[den]) == np.sign(rl[den]))))
            o = np.argsort(-np.abs(v))
            mt = den[o] & (np.sign(v[o]) != 0) & (np.sign(v[o]) == np.sign(rl[o]))
            reaches.append(kstar(mt.astype(float), den[o].astype(float)) / len(rl))
        return float(np.mean(accs)), float(np.mean(reaches)), len(accs)

    nI = np.linalg.norm(call, axis=1, keepdims=True)
    # today's head is the incumbent blended with the plain centred source fusion at mu 0.75 (G2); rebuild that
    # direction on H1 (as `h1_operator_de_check.py` does) so the model is measured on top of it, not of the 10-06 head
    plain = np.zeros((len(targets), len(hgenes)))
    cov = np.zeros(len(targets))
    for s_ in c.allowed_sources(DEST):
        r = c.rows(s_)
        mine = [t for t in targets if t in r]
        if len(mine) < 10:
            continue
        Aa, Bb = c.halves(s_, mine, genes)
        raw = (Aa + Bb) / 2
        sm = c.mask(s_)[genes]
        raw[:, ~sm] = 0.0
        raw[:, sm] -= raw[:, sm].mean(axis=0, keepdims=True)
        pos = {t: i for i, t in enumerate(mine)}
        for i, t in enumerate(targets):
            j = pos.get(t)
            if j is not None:
                plain[i, cols[ok]] += unit(raw[j])[ok]
                cov[i] += 1
    plain[cov > 0] /= cov[cov > 0, None]
    nP = np.linalg.norm(plain, axis=1, keepdims=True)
    cur = 0.25 * call / np.maximum(nI, 1e-12) + 0.75 * plain / np.maximum(nP, 1e-12)
    cur = cur / np.maximum(np.linalg.norm(cur, axis=1, keepdims=True), 1e-12) * nI
    out = {}
    print(f'{int(has.sum())} of {len(targets)} head targets covered by the model\n'
          f'{"arm":>16s} {"sign":>8s} {"fid_sc":>8s} {"reach":>8s} {"reach_sc":>9s} {"n":>5s}')
    for label, F, H in (('scored', M[0], call), ('lfc', M[1], call), ('cur+lfc', M[1], cur)):
        for mix in (0.0, 0.25, 0.5, 0.75, 1.0):
            if label == 'cur+lfc' and mix == 1.0:
                continue
            nF = np.linalg.norm(F, axis=1, keepdims=True)
            P = (1 - mix) * H / np.maximum(nI, 1e-12) + mix * F / np.maximum(nF, 1e-12)
            P = P / np.maximum(np.linalg.norm(P, axis=1, keepdims=True), 1e-12) * nI
            key = ('base' if label != 'cur+lfc' else 'cur (G2 head)') if mix == 0 else f'{label}_{mix:g}'
            if key in out:
                continue
            s, r, n = score(P)
            out[key] = {'sign': s, 'reach': r, 'n': n}
            print(f'{key:>16s} {s:8.4f} {(s - ANCH_FID[0]) / (ANCH_FID[1] - ANCH_FID[0]):8.4f} '
                  f'{r:8.4f} {(r - ANCH_REACH[0]) / (ANCH_REACH[1] - ANCH_REACH[0]):9.4f} {n:5d}', flush=True)
    dest = DATA_ROOT / 'campaign/20261018/h1_v3_de_check.json'
    dest.write_text(json.dumps(out, indent=1))
    print('\nwrote', dest)


if __name__ == '__main__':
    main()
