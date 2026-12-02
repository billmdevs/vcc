"""Guide-efficacy weighting using only source on-target expression.

The scored trans-gene responses do not choose the weights. Weak on-target
measurements shrink toward equal weighting. A matched equal-guide mean is the
control; this is exploratory and does not imply CRISPRi/KO equivalence.
"""
from vcc26.paths import DATA_ROOT
import argparse,json
from pathlib import Path
import numpy as np,pandas as pd
from vcc26.provenance import atomic_json,file_identity
from vcc26.atlas import profile


def main(a):
    root=DATA_ROOT;guides=root/'corpora/kolf2026/guides'
    m=pd.read_csv(guides/'guides.csv');raw=np.load(guides/'raw.npy',mmap_mode='r');fullgenes=np.load(guides/'genes.npy');measured=np.load(guides/'measured.npy');refs=np.load(root/'campaign/20261001/kolf_batch_controls.npz')
    axes=np.load(a.model/'axes.npz');genes=axes['genes'];ts=axes['targets'];batch=axes['batches'];deploy=axes['deploy_targets'];db=axes['deploy_batch'];p=axes['control_p'];effects=np.load(a.model/'guide_effects.npy',mmap_mode='r');base=np.load(a.model/'deploy_profiles.npy')
    gi={g:i for i,g in enumerate(fullgenes)};rows={t:part.sort_values('guide').index.to_numpy() for t,part in m.groupby('target')};rr=np.array([rows[t] for t in ts]);assert rr.shape==(len(ts),3)
    columns=np.array([gi.get(t,0) for t in ts]);have=np.array([t in gi and measured[gi[t]] for t in ts]);guide_depth=np.asarray(raw.sum(1),dtype=float)[rr];cells=m.cells.to_numpy()[rr]
    pooled=(refs['raw']*refs['cells'][:,:,None]).sum(1)/refs['cells'].sum(1)[:,None];ntc=pooled[batch,columns];depth=pooled.sum(1)[batch];count=np.asarray(raw[rr,columns[:,None]],dtype=float)
    expected=guide_depth*(ntc/depth)[:,None];prior=5*ntc[:,None];ratio=((count+prior)/(guide_depth+5*depth[:,None]))/np.maximum((ntc/depth)[:,None],1e-15)
    reliability=expected/(expected+20);kd=np.clip(1-ratio,0,1)*reliability;kd[~have]=0
    weights=.25+kd;weights/=weights.sum(1,keepdims=True)
    # Only redistribute guide deviations; retain the exact pooled-reference
    # baseline when weights are uniform, including its normalization.
    index={t:i for i,t in enumerate(deploy)};delta=np.sum((effects-effects.mean(1,keepdims=True))*weights[:,:,None],axis=1)
    for i,t in enumerate(ts):base[index[t]]+=delta[i]
    lfc=np.empty_like(base)
    for b in np.unique(db):
        keep=db==b;control=p[b];q=np.maximum(np.expm1(profile(control)[None,:]+a.profile_scale*base[keep]),0);q/=np.maximum(q.sum(1,keepdims=True),1e-12)
        with np.errstate(divide='ignore',invalid='ignore'):v=np.log2(q/np.maximum(control[None,:],1e-15))
        v=np.clip(np.nan_to_num(v,nan=0,posinf=3,neginf=-3),-3,3);v[:,control==0]=0;lfc[keep]=v
    a.out.mkdir(parents=True,exist_ok=True);np.savez_compressed(a.out/'effects.npz',targets=deploy,genes=genes,lfc=lfc)
    np.savez_compressed(a.out/'guide_weights.npz',targets=ts,weights=weights,knockdown=kd,on_target_ratio=ratio,expected=expected)
    atomic_json(a.out/'metadata.json',dict(source=file_identity(a.model/'axes.npz'),script=file_identity(__file__),profile_scale=a.profile_scale,targets=len(deploy),weighted_targets=int(have.sum()),median_max_weight=float(np.median(weights.max(1))),median_effective_guides=float(np.median(1/(weights**2).sum(1))),formula='weights proportional to .25 + clip(1-on-target ratio,0,1)*expected/(expected+20); five control-pseudocell prior',notes='Exploratory fixed rule. Not trained using transfer-evaluation truth.'))
    print('COMPLETE',a.out,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--model',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--profile-scale',type=float,default=.5);main(p.parse_args())
