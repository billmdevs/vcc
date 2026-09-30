"""Learn how much of a measured effect survives an INDEPENDENT study, then shrink by it.

The whole mse gate is an estimation-noise problem: sources reproduce themselves at split-half
reliability 0.04-0.10 on the challenge panel while disattenuated cross-context conservation is
0.23-0.39. Averaging more measurements of the same context does not fix it -- naive inclusion of
the new K562 screen slightly LOWERED transfer cosine (0.1046 -> 0.1019 and 0.1665 -> 0.1597), the
same rejection Codex reached from its own mixtures.

What the second K562 study makes possible is supervision. Two independent studies of the same
biology give a regression target: with x one study's effect and y the other's, and their noise
independent, E[xy] = ||signal||^2 while E[x^2] = ||signal||^2 + noise, so

    w = sum(x*y) / sum(x^2)

is the least-squares optimal multiplier -- exactly the reliability of x. Conditioning w on
features OBSERVABLE FROM ONE SCREEN turns it into a calibration that can be applied to screens
that have no replicate, which is every other source we own.

Cross-study disagreement is the right supervision rather than split-half: it contains lab, guide
and chemistry differences as well as sampling, and transferring to an unseen cell line faces all
of those. Split-half sees only the last one and would overstate reliability.

The shrinkage is per (target, gene) and multiplicative, so unlike neighbour pooling it cannot
inject a component shared across targets -- but between-target cosine is reported anyway, because
that is the constraint that killed pooling (0.026 -> 0.589, -0.0334 on the board).
"""
from pathlib import Path
import argparse, csv, sys

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mse_optimize import halves, ATLAS, bulk                 # noqa: E402

N_ABS, N_EXP = 10, 10


def screen(name, mask):
    t, da, db = halves(name, mask)
    ctrl = sp.load_npz(ATLAS / name / 'controls.npz')
    pooled = np.asarray(ctrl.sum(axis=0)).ravel()[mask].astype(np.float64)
    cpm = 1e6 * pooled / max(pooled.sum(), 1.0)
    return t, da, db, cpm


def features(da, db, cpm):
    """Per (target, gene) bin indices, all computable from ONE screen.

    `abs_bin`   within-screen rank of |effect|: signal-to-noise rises with magnitude.
    `agree`     whether the screen's own two halves agree in sign -- cheap internal evidence.
    `exp_bin`   the gene's control expression rank: low-expression genes are counting noise.
    Ranks rather than raw values, so the bins mean the same thing in a screen with different
    depth or a different gene panel.
    """
    x = (da + db) / 2.0
    a = np.abs(x)
    abs_bin = np.clip((np.argsort(np.argsort(a, axis=None)) * N_ABS) // a.size, 0, N_ABS - 1).reshape(a.shape)
    agree = (np.sign(da) == np.sign(db)).astype(np.int64)
    order = np.argsort(np.argsort(cpm))
    exp_bin = np.clip((order * N_EXP) // max(len(cpm), 1), 0, N_EXP - 1)
    exp_bin = np.broadcast_to(exp_bin[None, :], a.shape)
    return x, abs_bin * (2 * N_EXP) + agree * N_EXP + exp_bin


def fit(x, y, bins, n_bins):
    """Least-squares multiplier per bin: w = sum(x*y)/sum(x^2)."""
    num = np.bincount(bins.ravel(), weights=(x * y).ravel(), minlength=n_bins)
    den = np.bincount(bins.ravel(), weights=(x * x).ravel(), minlength=n_bins)
    cnt = np.bincount(bins.ravel(), minlength=n_bins)
    w = np.where(den > 0, num / np.maximum(den, 1e-30), 0.0)
    return np.clip(w, 0.0, 1.5), cnt


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--a', default='replogle_k562_gwps')
    p.add_argument('--b', default='viperturb_k562')
    p.add_argument('--out', default=str(Path.home() / 'vcc-data/campaign/20260930/reliability.npz'))
    args = p.parse_args()
    genes = np.array([r[0] for r in csv.reader(open(Path.home() / 'vcc-data/challenge2026/gene_names.csv'))])
    if str(genes[0]).lower() in ('gene', 'gene_name', 'gene_names'):
        genes = genes[1:]
    mask = np.load(ATLAS / args.a / 'measured.npy') & np.load(ATLAS / args.b / 'measured.npy')
    print(f'{args.a} vs {args.b}; {int(mask.sum())} common genes')
    ta, Aa, Ab, cpma = screen(args.a, mask)
    tb, Ba, Bb, cpmb = screen(args.b, mask)
    ia = {t: i for i, t in enumerate(ta)}
    ib = {t: i for i, t in enumerate(tb)}
    rows = list(csv.DictReader((ATLAS / args.a / 'targets.csv').open()))
    deep_a = {r['target'] for r in rows if float(r.get('cells_a', 0)) >= 25 and float(r.get('cells_b', 0)) >= 25}
    rows = list(csv.DictReader((ATLAS / args.b / 'targets.csv').open()))
    deep_b = {r['target'] for r in rows if float(r.get('cells_a', 0)) >= 25 and float(r.get('cells_b', 0)) >= 25}
    shared = sorted((set(ta) & set(tb) & deep_a & deep_b))
    print(f'{len(shared)} targets deep in both')
    ra = np.array([ia[t] for t in shared]); rb = np.array([ib[t] for t in shared])
    # own-gene column dropped, as every metric does
    gi = {g: j for j, g in enumerate(genes[mask])}
    own = np.array([gi.get(t, -1) for t in shared])
    keep_own = own >= 0
    xa, bins = features(Aa[ra], Ab[ra], cpma)
    y = ((Ba[rb] + Bb[rb]) / 2.0)
    xa[np.arange(len(own))[keep_own], own[keep_own]] = 0.0
    y[np.arange(len(own))[keep_own], own[keep_own]] = 0.0

    n_bins = N_ABS * 2 * N_EXP
    w, cnt = fit(xa, y, bins, n_bins)
    # overall reliability, for reference
    print(f'\nunconditional w = {float((xa*y).sum()/max((xa*xa).sum(),1e-30)):.4f}   '
          f'(1.0 would mean one study reproduces the other exactly)')
    print(f'pairs {xa.size:,}; bins populated {int((cnt>0).sum())}/{n_bins}\n')
    print('learned multiplier by |effect| decile (rows) x half-agreement (cols), '
          'averaged over expression deciles:')
    W = w.reshape(N_ABS, 2, N_EXP); C = cnt.reshape(N_ABS, 2, N_EXP)
    print(f'{"|eff|":>6s} {"disagree":>9s} {"agree":>9s}   {"n_agree%":>9s}')
    for i in range(N_ABS):
        wd = float((W[i,0]*C[i,0]).sum()/max(C[i,0].sum(),1))
        wa = float((W[i,1]*C[i,1]).sum()/max(C[i,1].sum(),1))
        fa = C[i,1].sum()/max(C[i].sum(),1)
        print(f'{i:6d} {wd:9.4f} {wa:9.4f}   {100*fa:8.1f}%')
    print('\nlearned multiplier by expression decile (agreeing pairs only):')
    for j in range(N_EXP):
        wj = float((W[:,1,j]*C[:,1,j]).sum()/max(C[:,1,j].sum(),1))
        print(f'  expr decile {j}: w = {wj:.4f}   n = {int(C[:,1,j].sum()):,}')
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.out, w=w, counts=cnt, n_abs=N_ABS, n_exp=N_EXP,
             source=args.a, target=args.b, genes=genes[mask].astype(str))
    print(f'\nwrote {args.out}')
