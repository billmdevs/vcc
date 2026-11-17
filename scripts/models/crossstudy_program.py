"""Audit cross-study slopes and learn target-specific, reproducible gene programs.

Only K562 studies fit/select this model. Held-out cell-context responses never
enter fitting. A target hash reserves validation and test targets; all challenge
targets are excluded from fitting and selection. Reported metrics are pseudobulk
diagnostics, not official challenge scores or information-theoretic bounds.
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import torch

from mse_optimize import halves, ATLAS
from vcc26.challenge import axis, panel
from vcc26.bench import pds


def fold(t):
    return int(hashlib.sha256(('crossstudy-program-v1:' + t).encode()).hexdigest()[:8], 16) % 10


def diagnostics(x, y, genes, targets):
    xx = np.einsum('ij,ij->', x, x)
    yy = np.einsum('ij,ij->', y, y)
    xy = np.einsum('ij,ij->', x, y)
    return dict(slope=float(xy / max(xx, 1e-20)), cosine=float(xy / np.sqrt(max(xx * yy, 1e-20))),
                error_vs_zero=float(np.sum((x-y)**2) / max(yy, 1e-20)),
                pds=pds(x, y, np.isin(genes, targets)))


def main(args):
    args.out.mkdir(parents=True, exist_ok=True)
    torch.set_num_threads(8)
    torch.manual_seed(0)
    # Keep float32 matmul accurate for small cross-study covariances.
    torch.set_float32_matmul_precision('highest')
    mask = np.load(ATLAS / args.source / 'measured.npy') & np.load(ATLAS / args.destination / 'measured.npy')
    genes = axis()[mask]
    ta, aa, ab = halves(args.source, mask)
    tb, ba, bb = halves(args.destination, mask)
    ia, ib = {t:i for i,t in enumerate(ta)}, {t:i for i,t in enumerate(tb)}
    targets = np.array(sorted((set(ta) & set(tb)) - {'non-targeting'}))
    x = ((aa[[ia[t] for t in targets]] + ab[[ia[t] for t in targets]]) * .5).astype('float32')
    y = ((ba[[ib[t] for t in targets]] + bb[[ib[t] for t in targets]]) * .5).astype('float32')
    del aa, ab, ba, bb
    gi = {g:i for i,g in enumerate(genes)}
    for i,t in enumerate(targets):
        if t in gi:
            x[i,gi[t]] = y[i,gi[t]] = 0
    # Sampling-independent target-label null preserves each study's gene averages.
    rng = np.random.default_rng(7101)
    xx = np.sum(x.astype('float64')**2)
    xy = np.einsum('ij,ij->i', x.astype('float64'), y.astype('float64'))
    xx_rows = np.einsum('ij,ij->i', x.astype('float64'), x.astype('float64'))
    boots = rng.integers(len(targets), size=(2000, len(targets)))
    cis = np.quantile(xy[boots].sum(1) / xx_rows[boots].sum(1), [.025,.975])
    perm = [float(np.einsum('ij,ij->', x.astype('float64'), y[rng.permutation(len(y))].astype('float64')) / xx) for _ in range(32)]
    xc, yc = x - x.mean(0), y - y.mean(0)
    audit = dict(source=args.source, destination=args.destination, genes=len(genes), targets=len(targets),
                 raw=diagnostics(x,y,genes,targets), centered=diagnostics(xc,yc,genes,targets),
                 slope_target_bootstrap_ci=cis.tolist(), shuffled_target_slopes=perm,
                 fraction_cross_product_explained_by_gene_means=float(len(x)*np.dot(x.mean(0).astype('float64'), y.mean(0).astype('float64')) / xy.sum()),
                 caution='Slope is scale dependent and is not a ceiling for learned predictors. Bootstrap targets share controls; CI is conditional on these studies.')
    selected = np.isin(targets, panel())
    if selected.sum()>1:
        audit['challenge_panel'] = dict(n=int(selected.sum()), **diagnostics(x[selected], y[selected], genes, targets[selected]))
    (args.out/'audit.json').write_text(json.dumps(audit,indent=2))
    print('AUDIT',json.dumps(audit),flush=True)
    if args.audit_only:
        return
    folds = np.array([fold(t) for t in targets])
    train = (folds < 6) & ~selected
    valid = (folds >= 6) & (folds < 8) & ~selected
    test = (folds >= 8) & ~selected
    mux, muy = x[train].mean(0), y[train].mean(0)
    xt = torch.as_tensor(x[train]-mux,device='cuda')
    yt = torch.as_tensor(y[train]-muy,device='cuda')
    # A supervised regression in source principal coordinates. It learns gene
    # combinations, not an independent multiplier for every observed entry.
    _, s, v = torch.pca_lowrank(xt, q=min(384,len(xt)-1), center=False, niter=4)
    candidates=[]
    baseline = diagnostics(x[valid], y[valid], genes, targets[valid])
    best=None
    for rank in [32,128,384]:
        rank=min(rank,v.shape[1]); vv=v[:,:rank]; z=xt@vv
        for strength in [.1,1.,10.]:
            ridge=float((s[:rank]**2).median())*strength
            coef=torch.linalg.solve(z.T@z + ridge*torch.eye(rank,device='cuda'), z.T@yt)
            encoder=vv.cpu().numpy(); decoder=coef.cpu().numpy()
            predicted=(x[valid]-mux)@encoder@decoder
            # The zero-intercept arm deliberately excludes the study-wide mean.
            for intercept in [False,True]:
                pv=predicted+(muy if intercept else 0)
                metric=diagnostics(pv,y[valid],genes,targets[valid])
                rec=dict(rank=rank,ridge=ridge,strength=strength,intercept=intercept,validation=metric)
                candidates.append(rec);print('VALIDATION',json.dumps(rec),flush=True)
                # Predeclared validation selection: PDS loss at most .01 and
                # minimum prediction MSE among eligible source-study candidates.
                if metric['pds'] >= baseline['pds']-.01 and (best is None or metric['error_vs_zero']<best['validation']['error_vs_zero']):
                    best=rec.copy();state=dict(encoder=encoder,decoder=decoder,source_mean=mux,destination_mean=muy,genes=genes.astype(str),intercept=intercept)
    report=dict(train_targets=targets[train].tolist(),validation_targets=targets[valid].tolist(),test_targets=targets[test].tolist(),baseline_validation=baseline,candidates=candidates,selected=best)
    if best is not None:
        np.savez(args.out/'model.npz',**state)
        pp=(x[test]-state['source_mean'])@state['encoder']@state['decoder']+(state['destination_mean'] if state['intercept'] else 0)
        report['test_baseline']=diagnostics(x[test],y[test],genes,targets[test])
        report['test_candidate']=diagnostics(pp,y[test],genes,targets[test])
        np.savez_compressed(args.out/'test_predictions.npz',targets=targets[test],genes=genes.astype(str),baseline=x[test],candidate=pp,truth=y[test])
    (args.out/'program_results.json').write_text(json.dumps(report,indent=2))
    print('FINAL',json.dumps({k:v for k,v in report.items() if not k.endswith('_targets') and k!='candidates'}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True)
    p.add_argument('--source',default='replogle_k562_gwps');p.add_argument('--destination',default='viperturb_k562')
    p.add_argument('--audit-only',action='store_true');main(p.parse_args())
