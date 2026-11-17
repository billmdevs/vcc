"""Train a masked target/context factor model on the full challenge gene axis.

Targets may be observed in training contexts: the competition holds out contexts,
not target identities. Source validation removes a whole (context family,target)
block, including duplicate studies and related T-cell conditions. The outer
context is excluded before data loading and source-only checkpoint selection.
"""
import argparse
import copy
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import torch
from torch import nn
from torch.nn import functional as F

from vcc26.atlas import Screen,profile
from vcc26.challenge import axis
from vcc26.evalx.local_suite import suite
from vcc26.bench import pds


SCREENS=['replogle_k562_gwps','viperturb_k562','orion_hct116','orion_hek293t',
         'replogle_rpe1','nadig_jurkat','nadig_hepg2','tcell_rest','tcell_stim8hr','tcell_stim48hr']


def family(name):
    if 'k562' in name:return 'k562'
    if name.startswith('tcell'):return 'tcell'
    return name


def validation_pair(context,target):
    return int(hashlib.sha256(('factor-val-v1:'+family(context)+':'+target).encode()).hexdigest()[:8],16)%10==0


class ContextFactor(nn.Module):
    def __init__(self,n_targets,n_genes,n_contexts,rank):
        super().__init__()
        self.target=nn.Embedding(n_targets,rank)
        self.shared=nn.Parameter(torch.randn(rank,n_genes)*.01)
        self.interaction=nn.Parameter(torch.randn(rank,n_genes)*.01)
        self.context=nn.Linear(n_contexts,rank,bias=False)
        nn.init.normal_(self.target.weight,std=.05);nn.init.zeros_(self.context.weight)
    def forward(self,ids,context):
        t=self.target(ids)
        modulation=torch.tanh(self.context(context))
        return t@self.shared+(t*modulation)@self.interaction


def main(args):
    args.out.mkdir(parents=True,exist_ok=True)
    torch.set_num_threads(8);torch.set_float32_matmul_precision('high');torch.manual_seed(args.seed)
    rng=np.random.default_rng(args.seed);started=time.time();genes=axis();g=len(genes)
    names=[s for s in SCREENS if family(s)!=family(args.held_out)]
    # Metadata/counts of the held-out context are not accessed here.
    data={};alltargets=set()
    for name in names:
        s=Screen.load(name);targets=sorted(t for t in s.row if t!='non-targeting' and s.cells[t]>=50)
        c=s.control_halves(np.arange(g)).sum(0);ctx=profile(c).astype('float32')
        out=np.zeros((len(targets),g),dtype='float32')
        for start in range(0,len(targets),128):
            ts=targets[start:start+128];counts=s.halves(ts,np.arange(g)).sum(0)
            out[start:start+len(ts)]=(profile(counts)-ctx).astype('float32')
        mask=np.broadcast_to(s.measured,(len(targets),g)).copy()
        gi={gene:i for i,gene in enumerate(genes)}
        for i,t in enumerate(targets):
            if t in gi:mask[i,gi[t]]=False;out[i,gi[t]]=0
        data[name]=dict(targets=targets,y=out,mask=mask,context=ctx,valid=np.array([validation_pair(name,t) for t in targets]))
        alltargets.update(targets)
        print('LOAD',name,len(targets),int(s.measured.sum()),flush=True)
    targets=sorted(alltargets);ti={t:i for i,t in enumerate(targets)}
    contexts=np.stack([data[n]['context'] for n in names]);center=contexts.mean(0)
    centered=contexts-center;norm=np.maximum(np.linalg.norm(centered,axis=1),1e-8);anchors=centered/norm[:,None]
    def descriptor(control):
        centered=control-center
        return (anchors@centered/max(float(np.linalg.norm(centered)),1e-8)).astype('float32')
    for name,d in data.items():
        d['desc']=torch.from_numpy(descriptor(d['context'])).cuda()
        d['ids']=np.array([ti[t] for t in d['targets']]);d['training']=np.flatnonzero(~d['valid'])
        val=np.flatnonzero(d['valid']);d['val_rows']=val[:200]
    model=ContextFactor(len(targets),g,len(names),args.rank).cuda()
    opt=torch.optim.AdamW(model.parameters(),lr=.004,weight_decay=.005)
    history=[];best=-1e9;state=None;best_epoch=0
    def validate():
        metrics=[]
        with torch.no_grad():
            for name,d in data.items():
                rows=d['val_rows']
                if len(rows)<3:continue
                pred=model(torch.as_tensor(d['ids'][rows],device='cuda'),d['desc']).cpu().numpy()
                gs=np.flatnonzero(d['mask'].any(0));truth=d['y'][rows][:,gs];pred=pred[:,gs]
                exclude=np.isin(genes[gs],[d['targets'][i] for i in rows])
                score=pds(pred,truth,exclude)
                ratio=float(np.sum((pred-truth)**2)/max(np.sum(truth*truth),1e-8))
                metrics.append(dict(context=name,pds=score,mse_vs_zero=ratio,selection=score-.05*np.log1p(ratio)))
        return float(np.mean([m['selection'] for m in metrics])),metrics
    groups={f:[n for n in names if family(n)==f] for f in {family(n) for n in names}}
    group_names=sorted(groups)
    for epoch in range(1,args.epochs+1):
        model.train();losses=[]
        for step in range(args.steps):
            family_name=group_names[step%len(group_names)];name=groups[family_name][rng.integers(len(groups[family_name]))];d=data[name]
            rows=rng.choice(d['training'],min(128,len(d['training'])),replace=False)
            y=torch.from_numpy(d['y'][rows]).cuda();mask=torch.from_numpy(d['mask'][rows]).cuda()
            pred=model(torch.as_tensor(d['ids'][rows],device='cuda'),d['desc'])
            # Fit observed genes only. Masking missing measurements prevents them
            # from being treated as evidence of a zero effect.
            residual=(pred-y)*mask
            mse=residual.square().sum()/mask.sum()
            contrast_mask=mask.all(0)
            logits=F.normalize(pred[:,contrast_mask],dim=1)@F.normalize(y[:,contrast_mask],dim=1).T/.15
            ce=F.cross_entropy(logits,torch.arange(len(rows),device='cuda'))
            loss=mse+.025*ce
            opt.zero_grad(set_to_none=True);loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),2);opt.step();losses.append(float(loss.detach()))
        model.eval();score,vm=validate();history.append(dict(epoch=epoch,loss=float(np.mean(losses)),selection=score,validation=vm))
        if score>best:best=score;state=copy.deepcopy(model.state_dict());best_epoch=epoch
        print('EPOCH',epoch,'loss',round(np.mean(losses),5),'validation',round(score,6),'best',best_epoch,'seconds',round(time.time()-started),flush=True)
        (args.out/'history.json').write_text(json.dumps(history,indent=2))
    model.load_state_dict(state);model.eval()
    torch.save(dict(state=state,targets=targets,genes=genes.tolist(),source_contexts=names,center=center,anchors=anchors,rank=args.rank,selected_epoch=best_epoch,seed=args.seed),args.out/'model.pt')
    # Only after the checkpoint is selected do we open the held-out responses.
    d=np.load(args.eval_inputs);ts=d['targets'];hg=d['genes'];cols=np.array([{gene:i for i,gene in enumerate(genes)}[gene] for gene in hg]);p=d['control_p']
    ctrl=np.zeros(g,dtype='float32');ctrl[cols]=profile(p)
    desc=torch.from_numpy(descriptor(ctrl)).cuda();ids=np.array([ti.get(t,-1) for t in ts]);have=ids>=0
    candidate=np.zeros((len(ts),len(hg)))
    with torch.no_grad():
        candidate[have]=model(torch.as_tensor(ids[have],device='cuda'),desc).cpu().numpy()[:,cols]
    from vcc26.atlas import realize
    base=realize(p,d['baseline']);candidate[~have]=base[~have]
    output=[]
    for tag,pred in [('baseline',base),('factor',candidate),('factor_quarter',.75*base+.25*candidate),('factor_half',.5*base+.5*candidate)]:
        pred=pred.copy();gene_index={gene:i for i,gene in enumerate(hg)}
        for i,t in enumerate(ts):
            if t in gene_index:pred[i,gene_index[t]]=0
        raw,sc=suite(pred,d['truth_a'],d['truth_b'],genes=hg,targets=ts)
        rec=dict(tag=tag,held_out=args.held_out,n_targets=len(ts),covered=int(have.sum()),genes=len(hg),**raw,between=sc['between']);output.append(rec);print('RESULT',json.dumps(rec),flush=True)
    np.savez_compressed(args.out/'held_predictions.npz',targets=ts,genes=hg,baseline=base,candidate=candidate,truth_a=d['truth_a'],truth_b=d['truth_b'])
    (args.out/'results.json').write_text(json.dumps(dict(selected_epoch=best_epoch,source_contexts=names,results=output,seconds=time.time()-started,notes='Context-held-out development proxies, not official metrics. Related T-cell conditions/K562 studies share validation masks. No filtered VIP duplicate included.'),indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--held-out',required=True);p.add_argument('--eval-inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--seed',type=int,default=0);p.add_argument('--rank',type=int,default=128);p.add_argument('--epochs',type=int,default=20);p.add_argument('--steps',type=int,default=200);main(p.parse_args())
