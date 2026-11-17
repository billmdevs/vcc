"""Source-calibrated covariance response model, with unseen-context controls.

Motivated by CIPHER (https://github.com/GoyalLab/CIPHER). Unlike its forward
gene-holdout benchmark, no treated cells from the held context fit amplitudes.
Source perturbations fit their own amplitudes, then those amplitudes multiply
covariance columns computed only from the new context's controls.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import torch

from vcc26.atlas import ATLAS, Screen, profile, realize
from vcc26.challenge import axis
from vcc26.evalx.local_suite import suite


def covariance_columns(name, targets, genes):
    """Log-normalized control covariance / target variance, GPU block multiply."""
    control=sp.load_npz(ATLAS/name/'controls.npz')[:,genes].astype('float32').tocsr()
    control=sp.diags(1e4/np.maximum(np.asarray(control.sum(1)).ravel(),1))@control
    control.data=np.log1p(control.data)
    x=torch.from_numpy(control.toarray()).cuda()
    x-=x.mean(0,keepdim=True)
    lookup={g:i for i,g in enumerate(axis()[genes])}
    own=np.array([lookup.get(t,-1) for t in targets]);have=own>=0
    result=np.zeros((len(targets),len(genes)),dtype='float32')
    for start in range(0,len(targets),128):
        rows=np.arange(start,min(start+128,len(targets)));rows=rows[have[rows]]
        if not len(rows):continue
        columns=x[:,own[rows]]
        cov=columns.T@x
        var=columns.square().sum(0).clamp_min(1e-6)
        result[rows]=(cov/var[:,None]).cpu().numpy()
    del x
    return result,have


def main(args):
    args.out.mkdir(parents=True,exist_ok=True);torch.set_num_threads(8)
    torch.set_float32_matmul_precision('highest')
    files=sorted(args.inputs.glob('*_inputs.npz'))
    targets=sorted(set(t for f in files for t in np.load(f)['targets']))
    allgenes=axis();coef_sum=np.zeros(len(targets));weights=np.zeros(len(targets));source_report=[]
    for name in ['replogle_k562_gwps','orion_hct116']:
        s=Screen.load(name);gs=np.flatnonzero(s.measured)
        ts=[t for t in targets if t in s.row and s.cells[t]>=50]
        c,have=covariance_columns(name,ts,gs);effects,_=s.effects(ts,gs)
        gi={g:i for i,g in enumerate(allgenes[gs])}
        for i,t in enumerate(ts):
            if t in gi:c[i,gi[t]]=effects[i,gi[t]]=0
        den=np.sum(c*c,axis=1);num=np.sum(c*effects,axis=1)
        # Regularization from source control geometry only; no held responses.
        prior=np.median(den[den>0])*.1 if np.any(den>0) else 1.
        coefficients=num/(den+prior)
        limit=np.quantile(np.abs(coefficients),.95)
        coefficients=np.clip(coefficients,-limit,limit)
        ix=np.array([targets.index(t) for t in ts]);coef_sum[ix]+=coefficients*have;weights[ix]+=have
        source_report.append(dict(source=name,targets=len(ts),ridge=float(prior),amplitude_cap=float(limit),positive_fraction=float(np.mean(coefficients>0))))
    coefficients=coef_sum/np.maximum(weights,1)
    np.savez(args.out/'source_amplitudes.npz',targets=np.array(targets),coefficients=coefficients,weights=weights)
    (args.out/'sources.json').write_text(json.dumps(source_report,indent=2))
    records=[]
    for f in files:
        held=f.name.removesuffix('_inputs.npz');d=np.load(f);ts=d['targets'];genes=d['genes'];p=d['control_p']
        gs=np.array([{g:i for i,g in enumerate(allgenes)}[g] for g in genes])
        c,have=covariance_columns(held,ts,gs);cc=coefficients[[targets.index(t) for t in ts]]
        covpred=c*cc[:,None];base=realize(p,d['baseline'])
        own={g:i for i,g in enumerate(genes)}
        for tag,pred in [('baseline',base),('cov_only',covpred)]+[(f'cov_mix{mix:g}',(1-mix)*base+mix*covpred) for mix in [.1,.25,.5]]:
            pred=pred.copy()
            for i,t in enumerate(ts):
                if t in own:pred[i,own[t]]=0
            raw,sc=suite(pred,d['truth_a'],d['truth_b'],genes=genes,targets=ts)
            rec=dict(held=held,tag=tag,n_targets=len(ts),genes=len(genes),**raw,between=sc['between']);records.append(rec);print(json.dumps(rec),flush=True)
        np.savez_compressed(args.out/f'{held}_covariance.npz',targets=ts,genes=genes,prediction=covpred)
        (args.out/'results.json').write_text(json.dumps(records,indent=2))


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);main(ap.parse_args())
