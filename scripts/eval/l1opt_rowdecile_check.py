"""Does l1opt's GLOBAL |c| decile scale per-cell fold changes with the row norm, and would per-row deciles do better?

Colleague review, 10-18: `percell_finish.l1opt` takes |c| deciles over the whole context matrix, and the per-cell head's
rows carry the incumbent's norms, so a target with a small norm gets low deciles -> low sign confidence p -> magnitudes
shrunk toward eps; on H1 the DE genes of weak targets are LARGER (median |lfc| 0.56 vs 0.27), so this may be backwards.
Proposed: deciles within each row (or after unit-normalising rows).

Measured on the H1 fixture's official DE table with the official member's arithmetic (issue #208/#172):
nmae_t = mean|lfc_hat - lfc_real| / mean|lfc_real| over real-significant genes (p_adj < 0.05, own gene excluded,
>= 10 genes), averaged over targets. The calibration tables (sign accuracy per decile, |lfc| quantiles per expression
decile) are fitted on one half of the targets and the arms scored on the other, both ways round, so no arm grades itself.
Signs (hence fid / reach / jac and the call set) are identical across arms: only magnitudes move.
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import sys

import numpy as np
import polars as pl

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from percell_finish import H1_HEAD  # noqa: E402

REAL = DATA_ROOT / 'campaign/20261006/cclamp_h1/arms/x20_a12-49935e9f5d77/score/de_real.parquet'
NB = 10


def deciles(absc, scheme, nz):
    """Decile index per entry: global over all nonzero entries, within each row, or global on unit-norm rows."""
    if scheme == 'global':
        e = np.quantile(absc[nz], np.linspace(0, 1, NB + 1))
        return np.clip(np.digitize(absc, e[1:-1]), 0, NB - 1)
    if scheme == 'unit rows':
        u = absc / np.maximum(np.linalg.norm(absc, axis=1, keepdims=True), 1e-12)
        e = np.quantile(u[nz], np.linspace(0, 1, NB + 1))
        return np.clip(np.digitize(u, e[1:-1]), 0, NB - 1)
    out = np.zeros(absc.shape, dtype=int)                      # within each row
    for i in range(len(absc)):
        m = nz[i]
        if m.sum() < NB:
            continue
        e = np.quantile(absc[i, m], np.linspace(0, 1, NB + 1))
        out[i] = np.clip(np.digitize(absc[i], e[1:-1]), 0, NB - 1)
    return out


def main():
    head = np.load(H1_HEAD)
    targets, genes = head['targets'].astype(str), head['genes'].astype(str)
    C = head['lfc'].astype(np.float64)
    gi = {g: i for i, g in enumerate(genes)}
    ti = {t: i for i, t in enumerate(targets)}
    real = pl.read_parquet(REAL, columns=['target', 'feature', 'log2_fold_change', 'p_adj', 'ref_mean']).filter(
        pl.col('target').is_in(list(ti)) & pl.col('feature').is_in(list(gi)) & (pl.col('feature') != pl.col('target')))
    r = real['target'].map_elements(ti.get, return_dtype=pl.Int64).to_numpy()
    g = real['feature'].map_elements(gi.get, return_dtype=pl.Int64).to_numpy()
    L = np.full(C.shape, np.nan)
    L[r, g] = real['log2_fold_change'].to_numpy()
    S = np.zeros(C.shape, bool)
    S[r, g] = (real['p_adj'].to_numpy() < 0.05)
    ex = np.full(len(genes), np.nan)
    ex[g] = np.log10(real['ref_mean'].to_numpy() + 1e-9)
    ex = np.nan_to_num(ex, nan=np.nanmin(ex))
    eedges = np.quantile(ex, np.linspace(0, 1, NB + 1))
    eb = np.clip(np.digitize(ex, eedges[1:-1]), 0, NB - 1)
    nz = C != 0
    absc = np.abs(C)
    qs = np.linspace(0, 1, 101)
    gate_ok = S.sum(axis=1) >= 10
    rng = np.random.default_rng(0)
    order = rng.permutation(np.flatnonzero(gate_ok))
    folds = [order[: len(order) // 2], order[len(order) // 2:]]
    print(f'{len(targets)} H1 targets, {int(gate_ok.sum())} with >= 10 significant genes (scored); 2 folds')

    def nmae(P, rows):
        vals = []
        for i in rows:
            m = S[i] & np.isfinite(L[i])
            vals.append(np.mean(np.abs(P[i, m] - L[i, m])) / np.mean(np.abs(L[i, m])))
        return np.array(vals)

    res = {}
    for scheme in ('global', 'within row', 'unit rows'):
        cb = deciles(absc, scheme, nz)
        for kappa in (1.0, 1.15):
            per = np.zeros(len(targets))
            for k in (0, 1):
                cal_rows, test_rows = folds[1 - k], folds[k]
                cm = np.zeros(C.shape, bool)
                cm[cal_rows] = True
                de = cm & S & nz & np.isfinite(L)
                acc = np.array([np.mean(np.sign(C[de & (cb == b)]) == np.sign(L[de & (cb == b)]))
                                if (de & (cb == b)).any() else 0.5 for b in range(NB)])
                qtab = np.array([np.quantile(np.abs(L[de & (eb[None, :] == b)]), qs)
                                 if (de & (eb[None, :] == b)).sum() > 20 else np.zeros_like(qs) for b in range(NB)])
                p = acc[cb]
                tau = np.clip((p - 0.5) / np.maximum(p, 1e-9), 0, 1)
                mag = qtab[np.broadcast_to(eb[None, :], C.shape), np.clip(np.round(tau * 100).astype(int), 0, 100)]
                P = np.where(nz, np.sign(C) * np.maximum(mag * kappa, 0.01), 0.0)
                per[test_rows] = nmae(P, test_rows)
                if kappa == 1.0:
                    res.setdefault(scheme + ' acc', []).append(np.round(acc, 3))
            res[(scheme, kappa)] = per[gate_ok]
    zero = nmae(np.zeros(C.shape), np.flatnonzero(gate_ok))
    print(f'predict-zero nmae {zero.mean():.4f} (the 1.0 anchor)\n')
    base = res[('global', 1.15)]
    n_real = S.sum(axis=1)[gate_ok]
    weak = n_real <= np.median(n_real)
    for key in [k for k in res if isinstance(k, tuple)]:
        v = res[key]
        d = v - base
        print(f'{key[0]:11s} kappa {key[1]:4.2f}: nmae {v.mean():.4f}  vs production (global, 1.15) {d.mean():+.4f} '
              f'| better on {int((d < 0).sum())}/{len(d)} targets | weak half {d[weak].mean():+.4f}, strong half {d[~weak].mean():+.4f}')
    for scheme in ('global', 'within row', 'unit rows'):
        print(f'sign accuracy by decile ({scheme}, calibration folds): {res[scheme + " acc"][0]} / {res[scheme + " acc"][1]}')
    # does row norm predict sign accuracy on DE genes? (the premise of global deciles)
    nr = np.linalg.norm(C, axis=1)
    accs = []
    for i in np.flatnonzero(gate_ok):
        m = S[i] & nz[i] & np.isfinite(L[i])
        accs.append(np.mean(np.sign(C[i, m]) == np.sign(L[i, m])))
    from scipy.stats import spearmanr
    print(f'\nper-target: Spearman(row norm, sign accuracy on DE genes) {spearmanr(nr[gate_ok], accs).correlation:+.3f}; '
          f'Spearman(row norm, n_real) {spearmanr(nr[gate_ok], n_real).correlation:+.3f}')


if __name__ == '__main__':
    main()
