"""Finish the per-cell (DE) head for a set of contexts: control-PCA smoothing, then optional L1-optimal fold changes.

Input is a `cell_blend_effects.py` output directory (`<ctx>.npz` with targets, genes, lfc). Per context:
  1. control-PCA smoothing (`--cpca-k/--cpca-retain/--cpca-fraction`): the strongest rows' lfc is pulled toward the top-k
     PCs of the context's own control cells in the scored space, keeping `retain` of the orthogonal part, row norm restored
     (S4: k100 / 0.5 / 0.2; H1 +0.0022 overall).
  2. L1-optimal, rank-neutral fold changes (`--l1opt`): nmae scores |lfc_hat - lfc_real| only on genes the reference calls
     significant, so the L1-optimal per-cell lfc is the median of the real lfc given DE: on the predicted side, at the
     tau = (p - 0.5) / p quantile of |lfc_real| given DE, p = P(sign right | DE) read from the |c| decile and the |lfc|
     quantiles from the gene's control-expression decile. Both tables come from the H1 fixture (Arc, Flex, 400 cells per
     target) and the H1 twin of this head; they are rank-based, so they transfer across contexts. The smoothed lfc is kept
     as `call_lfc`, which sets the call set and the p-value order (only the per-cell means move). H1: +0.011 overall.
Only released control cells and the H1 public truth are read.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import glob
import json
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from blend_bulk_abc import control_pca_smooth  # noqa: E402
from vcc26 import challenge  # noqa: E402

DATA = DATA_ROOT
H1_DE = 'campaign/20261006/cclamp_h1/arms/x20_a12-*/score/de_real.parquet'
H1_HEAD = DATA / 'campaign/20261006/cellse_h1/se2_cpca.npz'
H1_TARGETS = DATA / 'campaign/20261001/corpus3/incumbent.npz'
CALIBRATION = DATA / 'campaign/20261007/l1opt_h1_calibration.npz'
H1_JZ = DATA / 'campaign/20261019/h1_consensus.npz'      # `l1opt_consensus_check.py`: H1 joint z, H1 family excluded
JZ_EDGES = [-1.0, 0.0, 1.0, 2.0, 3.0]


def h1_jz_table(nbins=10):
    """Sign accuracy given DE by |c| decile x joint-evidence bin on H1 (10-19: nmae 0.9115 -> 0.9042 held out)."""
    import polars as pl
    real = pl.read_parquet(sorted(glob.glob(str(DATA / H1_DE)))[0]).select(
        'target', 'feature', pl.col('log2_fold_change').alias('l'), pl.col('p_adj').alias('p')).to_pandas()
    head = np.load(H1_HEAD)
    jz = np.load(H1_JZ)
    targets, genes = head['targets'].astype(str), head['genes'].astype(str)
    assert (jz['targets'].astype(str) == targets).all() and (jz['genes'].astype(str) == genes).all()
    gi = {g: i for i, g in enumerate(genes)}
    ti = {t: i for i, t in enumerate(targets)}
    real = real[real.target.isin(ti) & real.feature.isin(gi) & (real.feature != real.target)]
    r, g = real.target.map(ti).to_numpy(), real.feature.map(gi).to_numpy()
    c, z = head['lfc'][r, g], jz['stouffer'][r, g]
    l, sig = real.l.to_numpy(), (real.p < 0.05).to_numpy()
    nz = c != 0
    cedges = np.quantile(np.abs(c[nz]), np.linspace(0, 1, nbins + 1))
    cb = np.clip(np.digitize(np.abs(c), cedges[1:-1]), 0, nbins - 1)
    zb = np.clip(np.digitize(z, JZ_EDGES), 0, len(JZ_EDGES))
    de = sig & nz & np.isfinite(l)
    acc = np.full((nbins, len(JZ_EDGES) + 1), np.nan)
    for b in range(nbins):
        for k in range(len(JZ_EDGES) + 1):
            m = de & (cb == b) & (zb == k)
            if m.sum() >= 20:
                acc[b, k] = np.mean(np.sign(c[m]) == np.sign(l[m]))
    return acc


def calibrate(c, l, sig, ex_log10cpm, nbins=10):
    """Sign accuracy by |c| decile and |lfc| quantiles given DE by control-expression decile (flat (target, gene) arrays)."""
    nz = c != 0
    cedges = np.quantile(np.abs(c[nz]), np.linspace(0, 1, nbins + 1))
    eedges = np.quantile(ex_log10cpm, np.linspace(0, 1, nbins + 1))
    cb = np.clip(np.digitize(np.abs(c), cedges[1:-1]), 0, nbins - 1)
    eb = np.clip(np.digitize(ex_log10cpm, eedges[1:-1]), 0, nbins - 1)
    de = sig & nz
    acc = np.array([np.mean(np.sign(c[de & (cb == b)]) == np.sign(l[de & (cb == b)])) if (de & (cb == b)).any() else 0.5
                    for b in range(nbins)])
    qs = np.linspace(0, 1, 101)
    qtab = np.array([np.quantile(np.abs(l[de & (eb == b)]), qs) if (de & (eb == b)).sum() > 20 else np.zeros_like(qs)
                     for b in range(nbins)])
    return dict(acc=acc, eedges=eedges, qtab=qtab, qs=qs, nbins=np.array(nbins))


def h1_calibration():
    if CALIBRATION.exists():
        with np.load(CALIBRATION) as f:
            return {k: f[k] for k in f.files}
    import polars as pl
    path = sorted(glob.glob(str(DATA / H1_DE)))[0]
    real = pl.read_parquet(path).select('target', 'feature', pl.col('log2_fold_change').alias('l'),
                                         pl.col('p_adj').alias('p'), pl.col('ref_mean').alias('cpm')).to_pandas()
    head = np.load(H1_HEAD)
    targets = np.load(H1_TARGETS)['targets'].astype(str)
    genes = np.load(H1_TARGETS)['genes'].astype(str)
    gi = {g: i for i, g in enumerate(genes)}
    ti = {t: i for i, t in enumerate(targets)}
    real = real[real.target.isin(ti) & real.feature.isin(gi) & (real.feature != real.target)]
    c = head['lfc'][real.target.map(ti).to_numpy(), real.feature.map(gi).to_numpy()]
    cal = calibrate(c, real.l.to_numpy(), (real.p < 0.05).to_numpy(), np.log10(real.cpm.to_numpy() + 1e-9))
    CALIBRATION.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(CALIBRATION, **cal)
    return cal


def l1opt(c_rows, ex_log10cpm_genes, cal, kappa=1.0, eps=0.01, tested=None, generic=None, generic_p=0.65, own_top=0.9,
          jz=None, acc_jz=None, edge_mask=None):
    """Per-cell lfc at the L1-optimal size; |c| deciles are taken within `c_rows` (rank-based).

    With `generic` (a per-gene direction for the context, e.g. PIE's mean predicted lfc over the panel), the sign of every
    entry outside our own top (1 - own_top) by |c| is taken from it, at direction confidence `generic_p` instead of the |c|
    decile's. With `edge_mask` (bool, broadcastable to `c_rows`) the |c| decile edges are taken over the non-zero entries
    inside it only (default: every non-zero entry); sizes are still assigned to every non-zero entry. Returns (lfc, sign)
    so the call set can follow the same directions."""
    nb = int(cal['nbins'])
    nz = c_rows != 0
    pop = nz if edge_mask is None else (nz & edge_mask)
    cedges = np.quantile(np.abs(c_rows[pop]), np.linspace(0, 1, nb + 1))
    cb = np.clip(np.digitize(np.abs(c_rows), cedges[1:-1]), 0, nb - 1)
    p = cal['acc'][cb]
    if jz is not None and acc_jz is not None:
        # joint public evidence for our sign sharpens P(sign right | DE); cells too sparse on H1 keep the |c| decile's
        pj = acc_jz[cb, np.clip(np.digitize(jz, JZ_EDGES), 0, len(JZ_EDGES))]
        p = np.where(np.isfinite(pj), pj, p)
    sign = np.sign(c_rows)
    if generic is not None:
        top = np.abs(c_rows) >= np.quantile(np.abs(c_rows[nz]), own_top)
        use = ~top & np.isfinite(generic)[None, :] & (np.nan_to_num(generic) != 0)[None, :] & nz
        sign = np.where(use, np.sign(np.nan_to_num(generic))[None, :], sign)
        p = np.where(use, generic_p, p)
    tau = np.clip((p - 0.5) / np.maximum(p, 1e-9), 0, 1)
    eb = np.clip(np.digitize(ex_log10cpm_genes, cal['eedges'][1:-1]), 0, nb - 1)
    qi = np.clip(np.round(tau * 100).astype(int), 0, 100)
    mag = cal['qtab'][eb[None, :].repeat(len(c_rows), 0), qi]
    out = np.where(nz, sign * np.maximum(mag * kappa, eps), 0.0)
    if tested is not None:
        out = np.where(tested[None, :], out, c_rows)
        sign = np.where(tested[None, :], sign, np.sign(c_rows))
    return out, sign


def main():
    p = argparse.ArgumentParser()
    p.add_argument('src', type=Path, help='cell_blend_effects.py output directory')
    p.add_argument('out', type=Path)
    p.add_argument('--contexts', default='')
    p.add_argument('--cpca-k', type=int, default=100)
    p.add_argument('--cpca-retain', type=float, default=0.5)
    p.add_argument('--cpca-fraction', type=float, default=0.2)
    p.add_argument('--l1opt', action='store_true')
    p.add_argument('--kappa', type=float, default=1.0)
    p.add_argument('--generic', type=Path, default=None,
                   help="npz with '<ctx>_generic' per-gene directions (PIE's mean predicted lfc over the panel); with it the "
                        "per-cell signs outside our own top decile follow the context-wide response (journal 10-07)")
    p.add_argument('--generic-p', type=float, default=0.65)
    p.add_argument('--own-top', type=float, default=0.9)
    p.add_argument('--l1opt-edge-cpm', type=float, default=0.0,
                   help="l1opt's |c| decile edges over non-zero entries of genes with control CPM >= this only (0 = all "
                        "non-zero entries, as every board-tested head). For heads made dense by an unmasked model mix "
                        "(VM1): the H1 table was calibrated, and r20b/r21a were scored, with deciles over the incumbent "
                        "support; journal 10-23 14:32")
    p.add_argument('--jz-file', type=Path, default=None,
                   help="`abc_call_consensus.py --joint-z`'s panel_zsum.npz: condition l1opt's sign confidence on joint "
                        "public evidence for our sign (|c| decile x joint-z bin, calibrated on H1)")
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    cal = h1_calibration() if a.l1opt else None
    meta = {'source': str(a.src), 'ctrl_pca': [a.cpca_k, a.cpca_retain, a.cpca_fraction],
            'generic': ({'path': str(a.generic), 'p': a.generic_p, 'own_top': a.own_top} if a.generic else None),
            'l1opt': ({'calibration': 'H1 fixture truth (se2_cpca head)', 'kappa': a.kappa, 'eps': 0.01,
                       'acc': cal['acc'].tolist()} if a.l1opt else None), 'contexts': {}}
    for ctx in (a.contexts or ''.join(challenge.contexts())):
        with np.load(a.src / f'{ctx}.npz') as f:
            targets, genes, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
        counts = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X, dtype=np.float64)
        if a.cpca_k > 0:
            lfc = control_pca_smooth(lfc, counts, targets, genes, a.cpca_k, a.cpca_retain, a.cpca_fraction)
        out = {'targets': targets, 'genes': genes}
        if a.l1opt:
            depth = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1.0)
            cpm = np.asarray((sp.diags(1e6 / depth) @ counts).mean(axis=0)).ravel()
            tested = cpm > 5.0
            generic = None
            if a.generic is not None:
                with np.load(a.generic) as g:
                    if not np.array_equal(g['genes'].astype(str), genes):
                        raise ValueError('generic: gene axis differs')
                    generic = g[f'{ctx}_generic'].astype(np.float64)
            jz = acc_jz = None
            if a.jz_file is not None:
                with np.load(a.jz_file) as zf:
                    if list(zf['targets'].astype(str)) != list(targets) or not np.array_equal(zf['genes'].astype(str), genes):
                        raise ValueError('jz-file: targets/genes differ from the effects')
                    jz = np.sign(lfc) * zf['zsum'] / np.sqrt(np.maximum(zf['ncov'], 1.0))
                acc_jz = h1_jz_table()
                meta['l1opt_jz'] = {'file': str(a.jz_file), 'edges': JZ_EDGES}
            edge_mask = (cpm >= a.l1opt_edge_cpm)[None, :] if a.l1opt_edge_cpm > 0 else None
            out['lfc'], sign = l1opt(lfc, np.log10(cpm + 1e-9), cal, kappa=a.kappa, tested=tested, generic=generic,
                                     generic_p=a.generic_p, own_top=a.own_top, jz=jz, acc_jz=acc_jz, edge_mask=edge_mask)
            out['call_lfc'] = sign * np.abs(lfc)      # call set and p-value order by our |c|, directions as the means
            if a.l1opt_edge_cpm > 0:
                meta['l1opt_edge_cpm'] = a.l1opt_edge_cpm
            meta['contexts'][ctx] = {'tested_genes': int(tested.sum()),
                                     'median_abs_lfc_tested': float(np.median(np.abs(out['lfc'][:, tested][out['lfc'][:, tested] != 0])))}
        else:
            out['lfc'] = lfc
        np.savez_compressed(a.out / f'{ctx}.npz', **out)
        print(ctx, json.dumps(meta['contexts'].get(ctx, {})), flush=True)
    (a.out / 'config.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
