"""A richer reliability calibration, and an honest test of whether the extra features earn it.

The binned version (|effect| decile x internal half-agreement x expression decile) came back
nearly flat -- 0.0095 to 0.0495, non-monotone -- around an unconditional cross-study reliability
of 0.0241. A flat surface across three weak features is not evidence that reliability has no
exploitable structure, so this fits a gradient-boosted model on ten continuous features.

The output is CONSTRAINED to the form `yhat = w(features) * x`: the calibrated effect is always a
rescaling of the effect that screen actually measured. That matters more than the extra capacity.
A model free to predict `y` from features alone would learn gene-level structure shared by every
target, which inflates between-target cosine and destroys pds -- precisely how co-dependency
pooling failed (0.026 -> 0.589, -0.0334 on the board). Under this constraint the prediction
cannot acquire a component the observation did not have.

Fitting `w` by minimising `sum (w*x - y)^2` is, sample-wise, a weighted regression of `y/x` with
weights `x^2`: identical objective, standard estimator, and the weights suppress the blow-up as
x -> 0. Fitted on half the shared targets and validated on the other half, so the reported gain
is out-of-sample in TARGETS as well as later out-of-context.
"""
from pathlib import Path
import argparse, csv, sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mse_optimize import halves, ATLAS                       # noqa: E402

FEATURES = ['log_abs_x', 'sign_x', 'half_cos', 'half_sign', 'gene_log_cpm', 'gene_mean_abs',
            'gene_std', 'target_log_norm', 'target_log_cells', 'abs_over_target_norm',
            'abs_over_gene_mean']


def screen_block(name, mask):
    t, da, db = halves(name, mask)
    ctrl = sp.load_npz(ATLAS / name / 'controls.npz')
    pooled = np.asarray(ctrl.sum(axis=0)).ravel()[mask].astype(np.float64)
    cpm = 1e6 * pooled / max(pooled.sum(), 1.0)
    rows = {r['target']: r for r in csv.DictReader((ATLAS / name / 'targets.csv').open())}
    cells = np.array([float(rows[x].get('cells_a', 0)) + float(rows[x].get('cells_b', 0)) for x in t])
    return t, da, db, cpm, cells


def build_features(da, db, cpm, cells):
    """All eleven features are computable from ONE screen, so the fit transfers to screens
    that have no replicate -- which is every source we own besides K562."""
    x = (da + db) / 2.0
    a = np.abs(x)
    gene_mean_abs = a.mean(axis=0)
    gene_std = x.std(axis=0)
    target_norm = np.linalg.norm(x, axis=1)
    hn = np.sqrt(np.maximum((da ** 2) * (db ** 2), 1e-30))
    half_cos = (da * db) / np.maximum(hn, 1e-30)
    n_t, n_g = x.shape
    cols = [
        np.log10(a + 1e-6),
        np.sign(x),
        np.clip(half_cos, -1, 1),
        np.sign(da * db),
        np.broadcast_to(np.log10(cpm + 1e-3)[None, :], x.shape),
        np.broadcast_to(np.log10(gene_mean_abs + 1e-6)[None, :], x.shape),
        np.broadcast_to(np.log10(gene_std + 1e-6)[None, :], x.shape),
        np.broadcast_to(np.log10(target_norm + 1e-6)[:, None], x.shape),
        np.broadcast_to(np.log10(cells + 1.0)[:, None], x.shape),
        a / np.maximum(target_norm[:, None], 1e-9),
        a / np.maximum(np.broadcast_to(gene_mean_abs[None, :], x.shape), 1e-9),
    ]
    F = np.stack([np.asarray(c, dtype=np.float32).ravel() for c in cols], axis=1)
    return x, F


def reliability(x, y):
    return float((x * y).sum() / max((x * x).sum(), 1e-30))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--a', default='replogle_k562_gwps')
    p.add_argument('--b', default='viperturb_k562')
    p.add_argument('--sample', type=int, default=4_000_000)
    p.add_argument('--out', default=str(Path.home() / 'vcc-data/campaign/20260930/rich_reliability.pkl'))
    args = p.parse_args()
    genes = np.array([r[0] for r in csv.reader(open(Path.home() / 'vcc-data/challenge2026/gene_names.csv'))])
    if str(genes[0]).lower() in ('gene', 'gene_name', 'gene_names'):
        genes = genes[1:]
    mask = np.load(ATLAS / args.a / 'measured.npy') & np.load(ATLAS / args.b / 'measured.npy')
    ta, Aa, Ab, cpma, cella = screen_block(args.a, mask)
    tb, Ba, Bb, cpmb, cellb = screen_block(args.b, mask)
    ia = {t: i for i, t in enumerate(ta)}; ib = {t: i for i, t in enumerate(tb)}
    deep = {}
    for nm in (args.a, args.b):
        deep[nm] = {r['target'] for r in csv.DictReader((ATLAS / nm / 'targets.csv').open())
                    if float(r.get('cells_a', 0)) >= 25 and float(r.get('cells_b', 0)) >= 25}
    shared = sorted(set(ta) & set(tb) & deep[args.a] & deep[args.b])
    rng = np.random.default_rng(0)
    perm = rng.permutation(len(shared))
    fit_t = [shared[i] for i in perm[:len(shared) // 2]]
    val_t = [shared[i] for i in perm[len(shared) // 2:]]
    print(f'{int(mask.sum())} genes; {len(shared)} shared deep targets -> '
          f'{len(fit_t)} fit / {len(val_t)} validate (disjoint TARGETS)')
    gi = {g: j for j, g in enumerate(genes[mask])}

    def pack(targets):
        ra = np.array([ia[t] for t in targets]); rb = np.array([ib[t] for t in targets])
        x, F = build_features(Aa[ra], Ab[ra], cpma, cella[ra])
        y = (Ba[rb] + Bb[rb]) / 2.0
        own = np.array([gi.get(t, -1) for t in targets]); ok = own >= 0
        r_ = np.arange(len(own))[ok]
        x[r_, own[ok]] = 0.0; y[r_, own[ok]] = 0.0
        return x.ravel(), y.ravel(), F

    xf, yf, Ff = pack(fit_t)
    xv, yv, Fv = pack(val_t)
    print(f'fit pairs {xf.size:,}  validate pairs {xv.size:,}')
    base = reliability(xf, yf)
    print(f'\nconstant calibration on the FIT half:      w = {base:.4f}')
    print(f'constant calibration on the VALIDATE half: w = {reliability(xv, yv):.4f}')

    keep = np.flatnonzero(np.abs(xf) > 1e-9)
    if keep.size > args.sample:
        keep = rng.choice(keep, args.sample, replace=False)
    from sklearn.ensemble import HistGradientBoostingRegressor
    gbm = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.06, max_depth=6,
                                        min_samples_leaf=200, l2_regularization=1.0,
                                        random_state=0)
    # w fitted by minimising sum (w*x - y)^2, i.e. regressing y/x with weights x^2
    gbm.fit(Ff[keep], (yf[keep] / xf[keep]), sample_weight=(xf[keep] ** 2))
    print(f'fitted on {keep.size:,} nonzero pairs, {len(FEATURES)} features')

    def sse(w, x, y):
        return float((((w * x) - y) ** 2).sum())

    wv = np.clip(gbm.predict(Fv), -0.5, 1.5)
    zero = sse(np.zeros_like(xv), xv, yv)
    const = sse(np.full_like(xv, base), xv, yv)
    rich = sse(wv, xv, yv)
    print(f'\nout-of-sample squared error on the held-out TARGET half (lower is better):')
    print(f'  predict nothing (w = 0)      {zero:.4f}')
    print(f'  constant w = {base:.4f}          {const:.4f}   ({100*(zero-const)/zero:+.3f}% vs nothing)')
    print(f'  rich calibration             {rich:.4f}   ({100*(const-rich)/const:+.3f}% vs constant)')
    print(f'\nw spread out of sample: min {wv.min():.4f} p5 {np.quantile(wv,0.05):.4f} '
          f'median {np.median(wv):.4f} p95 {np.quantile(wv,0.95):.4f} max {wv.max():.4f}')
    import pickle
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, 'wb') as fh:
        pickle.dump({'gbm': gbm, 'features': FEATURES, 'const': base}, fh)
    print(f'wrote {args.out}')
