"""Learn target-specific RNA effects from independent PERISCOPE morphology.

Only GWPS/HCT116 RNA responses fit/select ridge models. All challenge targets
are excluded from fitting and source validation. Morphology is CRISPR knockout,
so transfer to CRISPRi is an experimental assumption, not established equivalence.
Outer-context outputs are development proxies, not official six-metric scores.
"""
from vcc26.paths import DATA_ROOT
import argparse
import hashlib
import json
from pathlib import Path
import time
import numpy as np
import pandas as pd
import torch
from vcc26.atlas import Screen, realize
from vcc26.challenge import axis, panel
from vcc26.evalx.local_suite import suite
from vcc26.bench import pds


def fold(target):
    return int(hashlib.sha256(('morph-ridge-v1:'+target).encode()).hexdigest()[:8],16)%5


def features(root):
    tables=[]
    for condition in ['DMEM','HPLM']:
        d=pd.read_csv(root/f'HeLa_{condition}_PCA_gene_level_profiles.csv.gz',index_col=0)
        if not d.index.is_unique:raise ValueError('Duplicate morphology target')
        d=d.apply(pd.to_numeric,errors='raise');d.columns=[condition+'_'+str(c) for c in d.columns];tables.append(d)
    joined=tables[0].join(tables[1],how='inner').dropna()
    if not np.isfinite(joined.to_numpy()).all():raise ValueError('Nonfinite features')
    return joined


def main(args):
    args.out.mkdir(parents=True,exist_ok=True);torch.set_num_threads(8);torch.set_float32_matmul_precision('highest')
    started=time.time();data=DATA_ROOT;genes=axis();gi={g:i for i,g in enumerate(genes)};challenge=set(panel())
    feat=features(data/'raw/periscope');models={};reports=[]
    for name in ['replogle_k562_gwps','orion_hct116']:
        s=Screen.load(name);ts=sorted(t for t in s.row if t in feat.index and s.cells[t]>=100 and t not in challenge)
        gs=np.flatnonzero(s.measured);x=feat.loc[ts].to_numpy(dtype='float32')
        y,ya,yb=s.log_ratio_halves(ts,gs,prior_cells=5);y=np.clip(y,-3,3).astype('float32');yb=np.clip(yb,-3,3).astype('float32')
        own={g:i for i,g in enumerate(genes[gs])}
        for i,t in enumerate(ts):
            if t in own:y[i,own[t]]=yb[i,own[t]]=0
        valid=np.array([fold(t)==0 for t in ts]);train=~valid
        center=x[train].mean(0);scale=np.maximum(x[train].std(0),1e-5);x=(x-center)/scale
        x=np.clip(x,-10,10);mean=y[train].mean(0);xx=torch.as_tensor(x[train],device='cuda');yy=torch.as_tensor(y[train]-mean,device='cuda')
        xtx=xx.T@xx;xty=xx.T@yy;val_rows=np.flatnonzero(valid)
        # Bound diagnostic cost; the validation subset is metadata/hash selected.
        val_rows=sorted(val_rows,key=lambda i:hashlib.sha256(ts[i].encode()).hexdigest())[:500]
        best=-np.inf;best_state=None
        for strength in [.01,.1,1.,10.]:
            ridge=strength*len(xx)
            coef=torch.linalg.solve(xtx+ridge*torch.eye(xx.shape[1],device='cuda'),xty).cpu().numpy()
            pred=x[val_rows]@coef;truth=yb[val_rows]-mean
            held_targets=np.array(ts)[val_rows];score=pds(pred,truth,np.isin(genes[gs],held_targets))
            cosine=float(np.sum(pred*truth)/max(np.linalg.norm(pred)*np.linalg.norm(truth),1e-10))
            row=dict(source=name,train=int(train.sum()),validation=int(valid.sum()),checked=len(val_rows),strength=strength,pds=score,cosine=cosine)
            reports.append(row);print('SOURCE',json.dumps(row),flush=True)
            if score>best:best=score;best_state=dict(coef=coef,center=center,scale=scale,genes=gs,strength=strength)
        models[name]=best_state
        np.savez_compressed(args.out/f'{name}_model.npz',**best_state)
        del y,ya,yb,xx,yy,xtx,xty
    results=[]
    for path in sorted(args.inputs.glob('*_inputs.npz')):
        d=np.load(path);ts=d['targets'];hg=d['genes'];cols=np.array([gi[g] for g in hg]);cp=d['control_p'];base=d['baseline']
        have=np.array([t in feat.index for t in ts]);prediction=np.zeros((len(ts),len(genes)));weights=np.zeros_like(prediction)
        for name,m in models.items():
            x=np.clip((feat.loc[ts[have]].to_numpy(dtype='float32')-m['center'])/m['scale'],-10,10)
            pred=x@m['coef'];rows=np.flatnonzero(have)
            prediction[np.ix_(rows,m['genes'])]+=pred;weights[np.ix_(rows,m['genes'])]+=1
        prediction/=np.maximum(weights,1);prediction=prediction[:,cols]
        # Relative scale is fixed per target by its production LFC norm, without
        # consulting any held-out responses. No shared source mean is added.
        prediction*=np.linalg.norm(base,axis=1,keepdims=True)/np.maximum(np.linalg.norm(prediction,axis=1,keepdims=True),1e-10)
        arms={'baseline':base}
        for weight in [.1,.25,.5,1.]:
            candidate=np.where(have[:,None],(1-weight)*base+weight*prediction,base)
            candidate*=np.linalg.norm(base,axis=1,keepdims=True)/np.maximum(np.linalg.norm(candidate,axis=1,keepdims=True),1e-10)
            arms[f'morph_{weight:g}']=np.clip(candidate,-3,3)
        own={g:i for i,g in enumerate(hg)}
        for tag,lfc in arms.items():
            pred=realize(cp,lfc)
            for i,t in enumerate(ts):
                if t in own:pred[i,own[t]]=0
            raw,sc=suite(pred,d['truth_a'],d['truth_b'],genes=hg,targets=ts)
            rec=dict(context=path.stem,tag=tag,targets=len(ts),covered=int(have.sum()),genes=len(hg),**raw,between=sc['between'])
            results.append(rec);print('RESULT',json.dumps(rec),flush=True)
        np.savez_compressed(args.out/f'{path.stem}_prediction.npz',targets=ts,genes=hg,baseline=base,morphology=prediction,have=have)
    (args.out/'results.json').write_text(json.dumps(dict(source_validation=reports,outer_results=results,seconds=time.time()-started,notes='Full measured gene axes. Frozen source-only ridge selection. Outer blend weights are exploratory. No claims about six official scores.'),indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--inputs',type=Path,required=True);main(p.parse_args())
