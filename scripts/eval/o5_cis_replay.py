"""O5 (pre-registered JOURNAL 2026-11-02 06:13Z): restore erased cis-neighbour knockdowns in the pooled moment.

`blend_bulk_abc.py` saves bulk_lfc = log2(qq / share) with nan_to_num(neginf=0.0), so an entry predicted past zero
expression (qq = 0) is emitted as NO change. O5 changes only those entries, only on cis neighbours of the row's target
(within 50 kb, share > 0): emitted log2 change = the H1 Flex spreading profile (fraction remaining 0.17 / 0.53 / 0.75 /
0.85 / 0.92 at <= 0.5 / 1 / 2 / 10 / 50 kb), stored as log2(remaining) / alpha so alpha * lfc equals the profile.
Variant F2 (reported only): the same entries at the emitter floor (complete loss).

Replay in the scorer's pseudobulk space for each CRISPRi production-path fixture: realise q = share * 2^clip(alpha *
lfc, -8, 8) (the carriers realise the bulk at cosine 0.998, audit 11-02), delta_hat = log1p(5e4 q) - log1p(5e4
share_ref) with the fixture's REFERENCE controls, and score against the truth pseudobulk:
  * truth check at the changed entries (true log2 change, cells' summed counts vs reference controls);
  * raw pds (all fixture targets' genes dropped, midrank ties, as the scorer);
  * disattenuated mse at the emitted scale (own gene dropped; split-half truth, as `xcontext_gate.mse_at`).
    o5_cis_replay.py <out.json>
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import json
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

TS = 5e4
ANN = DATA_ROOT / 'raw/annotation/ensembl110_genes.tsv'
PROFILE = [(0.5, 0.17), (1, 0.53), (2, 0.75), (10, 0.85), (50, 0.92)]   # blend_bulk_abc.H1FLEX_PROFILE
PP = DATA_ROOT / 'campaign/20261031/prodpath'
AS = DATA_ROOT / 'campaign/20261101/prodpath_astro/both/pp'
FIXTURES = [('FIB', PP / 'FIB', PP / 'FIB/runs/P1/bulk/F.npz', PP / 'FIB/runs/P10/prediction.build.json', 'F'),
            ('THPR1', PP / 'THPR1', PP / 'THPR1/runs/P0/bulk/D.npz', PP / 'THPR1/runs/P5/prediction.build.json', 'D'),
            ('THPR2', PP / 'THPR2', PP / 'THPR2/runs/P0/bulk/D.npz', PP / 'THPR2/runs/P5/prediction.build.json', 'D'),
            ('HCA', PP / 'HCA', PP / 'HCA/runs/P0/bulk/F.npz', PP / 'HCA/runs/P0/prediction.build.json', 'F'),
            ('ASTRO', AS, AS / 'runs/A0/bulk/E.npz', AS / 'runs/A0_s0/prediction.build.json', 'E')]


def cis_remaining(targets, genes, max_kb=50):
    """(n_targets, n_genes) fraction remaining by distance to the target's TSS (1.0 = not a neighbour)."""
    ann = pd.read_csv(ANN, sep='\t').drop_duplicates('gene_name').set_index('gene_name')
    chrom = ann.chrom.astype(str).reindex(genes).to_numpy()
    tss = ann.tss.reindex(genes).to_numpy(dtype=np.float64)
    rem = np.ones((len(targets), len(genes)))
    dist = np.full((len(targets), len(genes)), np.inf)
    for r, t in enumerate(targets):
        if t not in ann.index:
            continue
        d = np.abs(tss - float(ann.at[t, 'tss']))
        near = np.flatnonzero((chrom == str(ann.at[t, 'chrom'])) & np.isfinite(d) & (d <= max_kb * 1000) & (genes != t))
        lo = 0.0
        f = np.ones(len(near))
        for edge, frac in PROFILE:
            m = (d[near] > lo * 1000 - 1e-9) & (d[near] <= edge * 1000)
            f[m] = frac
            lo = edge
        rem[r, near] = f
        dist[r, near] = d[near]
    return rem, dist


def on_axis(adata, genes):
    """CSR counts reindexed to `genes` (absent genes = 0)."""
    X = sp.csr_matrix(adata.X)
    vn = list(adata.var_names.astype(str))
    if vn == list(genes):
        return X
    pos = {g: i for i, g in enumerate(genes)}
    cols = np.array([pos.get(g, -1) for g in vn])
    ok = cols >= 0
    X = X[:, np.flatnonzero(ok)].tocoo()
    return sp.csr_matrix((X.data, (X.row, cols[ok][X.col])), shape=(X.shape[0], len(genes)))


def shares(X):
    s = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    return s / max(s.sum(), 1.0)


def realise(lfc, share, alpha):
    q = share[None, :] * np.exp2(np.clip(alpha * lfc, -8, 8))
    q /= q.sum(axis=1, keepdims=True)
    return np.log1p(TS * q)


def pds_raw(P, T):
    Pn = P / np.maximum(np.linalg.norm(P, axis=1, keepdims=True), 1e-30)
    Tn = T / np.maximum(np.linalg.norm(T, axis=1, keepdims=True), 1e-30)
    C = Pn @ Tn.T
    n = len(P)
    out = np.empty(n)
    for i in range(n):
        d = 1 - C[i]
        k = np.sum(d < d[i]) + 0.5 * (np.sum(d == d[i]) - 1)
        out[i] = 1 - k / (n - 1)
    return out


def main():
    out = Path(sys.argv[1])
    res = {}
    for name, fx, bulk_path, build_path, ctx in FIXTURES:
        z = np.load(bulk_path)
        targets, genes, L = z['targets'].astype(str), z['genes'].astype(str), z['lfc'].astype(np.float64)
        alpha = float(json.loads(Path(build_path).read_text())['contexts'][ctx]['alpha'])
        vis = ad.read_h5ad(fx / 'bundle' / f'context_{ctx}.h5ad')
        share_vis = shares(on_axis(vis, genes))
        ev = ad.read_h5ad(fx / 'fixture/evaluation.h5ad')
        Xe = on_axis(ev, genes)
        lab = ev.obs['target_gene'].astype(str).to_numpy()
        share_ref = shares(Xe[lab == 'non-targeting'])
        base_ref = np.log1p(TS * share_ref)
        keep_t = [i for i, t in enumerate(targets) if (lab == t).sum() >= 4]
        targets_k = targets[keep_t]
        T, A, B = [], [], []
        for t in targets_k:
            idx = np.flatnonzero(lab == t)
            T.append(np.log1p(TS * shares(Xe[idx])) - base_ref)
            A.append(np.log1p(TS * shares(Xe[idx[0::2]])) - base_ref)
            B.append(np.log1p(TS * shares(Xe[idx[1::2]])) - base_ref)
        T, A, B = np.array(T), np.array(A), np.array(B)
        Lk = L[keep_t]
        rem, dist = cis_remaining(list(targets_k), genes)
        erased = (Lk == 0) & (share_vis > 0)[None, :]
        change = erased & (rem < 1.0)
        L5 = np.where(change, np.log2(rem) / alpha, Lk)
        L2 = np.where(change, -8.0 / alpha, Lk)
        # truth check at the changed entries: true log2 change of summed counts vs reference controls
        tr_l2 = []
        cpm_c = []
        for r, t in enumerate(targets_k):
            g = np.flatnonzero(change[r])
            if g.size == 0:
                continue
            idx = np.flatnonzero(lab == t)
            sp_ = shares(Xe[idx])
            tr_l2 += list(np.log2((sp_[g] + 1e-7) / (share_ref[g] + 1e-7)))
            cpm_c += list(share_ref[g] * 1e6)
        tr_l2, cpm_c = np.array(tr_l2), np.array(cpm_c)
        ex = cpm_c >= 5
        drop = np.isin(genes, targets)            # pds: every fixture target's gene removed (exclusion_scope: panel)
        feat = ~drop
        gi = {g: i for i, g in enumerate(genes)}
        own = np.array([gi.get(t, -1) for t in targets_k])
        arms = {}
        for k, Lx in (('as_emitted', Lk), ('O5', L5), ('F2_floor', L2)):
            D = realise(Lx, share_vis, alpha) - base_ref[None, :]
            pv = pds_raw(D[:, feat], T[:, feat])
            D0, A0, B0 = D.copy(), A.copy(), B.copy()
            for r, j in enumerate(own):
                if j >= 0:
                    D0[r, j] = A0[r, j] = B0[r, j] = 0.0
            den = float(np.einsum('ij,ij->i', A0, B0).sum())
            cross = np.einsum('ij,ij->i', D0, (A0 + B0) / 2)
            ownn = np.einsum('ij,ij->i', D0, D0)
            mse = float((ownn.sum() - 2 * cross.sum() + den) / den)
            arms[k] = {'pds': float(pv.mean()), 'mse_disatt': mse, 'pds_t': pv, 'mse_t': (ownn - 2 * cross) / den}
        rows_ch = change.any(axis=1)
        d_pds = arms['O5']['pds_t'] - arms['as_emitted']['pds_t']
        d_mse = arms['O5']['mse_t'] - arms['as_emitted']['mse_t']
        res[name] = {
            'ctx': ctx, 'alpha': alpha, 'targets': int(len(targets_k)), 'rows_changed': int(rows_ch.sum()),
            'entries_changed': int(change.sum()), 'entries_changed_cpm5': int(ex.sum()),
            'truth_l2_changed_mean': float(tr_l2.mean()) if len(tr_l2) else None,
            'truth_l2_changed_cpm5_mean': float(tr_l2[ex].mean()) if ex.any() else None,
            'truth_l2_changed_cpm5_median': float(np.median(tr_l2[ex])) if ex.any() else None,
            'pds': {k: v['pds'] for k, v in arms.items()}, 'mse_disatt': {k: v['mse_disatt'] for k, v in arms.items()},
            'd_pds_O5': float(d_pds.mean()), 'd_pds_changed_rows_mean': float(d_pds[rows_ch].mean()) if rows_ch.any() else None,
            'pds_up_rows': int((d_pds > 0).sum()), 'pds_down_rows': int((d_pds < 0).sum()),
            'd_mse_O5': float(d_mse.sum()), 'd_pds_F2': float((arms['F2_floor']['pds_t'] - arms['as_emitted']['pds_t']).mean()),
            'd_mse_F2': float(arms['F2_floor']['mse_disatt'] - arms['as_emitted']['mse_disatt'])}
        print(name, json.dumps(res[name]), flush=True)
    out.write_text(json.dumps(res, indent=1))
    print('wrote', out)


if __name__ == '__main__':
    main()
