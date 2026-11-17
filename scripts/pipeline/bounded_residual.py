"""Leakage-isolated residual experiment; select using SOURCE validation targets only.

This produces development diagnostics, not a forecast of leaderboard overall.
All challenge-panel target IDs are excluded from fitting and checkpoint selection.
Held-out responses are loaded only after a checkpoint has been selected.
"""
import argparse, copy, hashlib, json, os, sys, time
from pathlib import Path
os.environ.setdefault('OMP_NUM_THREADS','8')
import numpy as np
import torch
from torch import nn
from torch.nn import functional as F
sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from mse_optimize import halves,ATLAS
from esm_model import control_profile,ESM,SCREENS
from vcc26.challenge import axis,panel
from vcc26.deep.context_transfer import transfer_features
from vcc26.evalx.local_suite import suite,pds_raw

class BoundedResidual(nn.Module):
    def __init__(self,g,bound=.35):
        super().__init__();self.bound=bound
        self.seq=nn.Sequential(nn.Linear(5120,128),nn.GELU())
        self.tr=nn.Sequential(nn.Linear(g,256),nn.LayerNorm(256),nn.GELU(),nn.Linear(256,128))
        self.ctx=nn.Sequential(nn.Linear(g,64),nn.GELU())
        self.head=nn.Sequential(nn.Linear(320,128),nn.GELU(),nn.Linear(128,64))
        self.basis=nn.Parameter(torch.randn(64,g)*.01)
        nn.init.zeros_(self.head[-1].weight);nn.init.zeros_(self.head[-1].bias)
    def forward(self,x,c,t):
        norm=t.norm(dim=1,keepdim=True).clamp_min(1e-8);u=t/norm
        h=self.head(torch.cat((self.seq(x),self.ctx(c),self.tr(u)),dim=1))
        r=h@self.basis
        r=r-(r*u).sum(1,keepdim=True)*u
        r=self.bound*norm*r/(1+r.square().sum(1,keepdim=True)).sqrt()
        p=t+r
        return torch.where(t.norm(dim=1,keepdim=True)>0, p*norm/p.norm(dim=1,keepdim=True).clamp_min(1e-8), torch.zeros_like(p))

def hashval(t):return int(hashlib.sha256(('source-validation-v1:'+t).encode()).hexdigest()[:8],16)%10==0

def load_context(s,mask,esm):
    targets,a,b=halves(s,mask)
    ix=[i for i,t in enumerate(targets) if t in esm]
    targets=[targets[i] for i in ix];a=a[ix].astype('float32');b=b[ix].astype('float32')
    gi={g:i for i,g in enumerate(axis()[mask])}
    for i,t in enumerate(targets):
        if t in gi:a[i,gi[t]]=b[i,gi[t]]=0
    return dict(targets=targets,a=a,b=b,mean=(a+b)*.5,ctx=control_profile(s,mask).astype('float32'))

def predict(net,x,c,t,batch=256):
    with torch.no_grad():return torch.cat([net(x[i:i+batch],c.expand(min(batch,len(x)-i),-1),t[i:i+batch]) for i in range(0,len(x),batch)])

def query_pds(p,y,exclude):
    p=p[:,~exclude].astype('float64');y=y[:,~exclude].astype('float64')
    p/=np.maximum(np.linalg.norm(p,axis=1,keepdims=True),1e-12);y/=np.maximum(np.linalg.norm(y,axis=1,keepdims=True),1e-12)
    sim=p@y.T;diag=np.diag(sim);eq=np.isclose(sim,diag[:,None],rtol=1e-12,atol=1e-12)
    greater=(sim>diag[:,None])&~eq
    return 1-(greater.sum(1)+.5*(eq.sum(1)-1))/(len(p)-1)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,required=True);ap.add_argument('--held-out',default='orion_hek293t');ap.add_argument('--seed',type=int,default=0);ap.add_argument('--epochs',type=int,default=20);ap.add_argument('--bound',type=float,default=.35)
    args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    torch.set_num_threads(8);torch.set_float32_matmul_precision('high');torch.manual_seed(args.seed)
    rng=np.random.default_rng(args.seed);started=time.time();banned=set(panel())
    names=[s for s in SCREENS if s!=args.held_out]
    mask=np.logical_and.reduce([np.load(ATLAS/s/'measured.npy') for s in SCREENS]);genes=axis()[mask];gi={g:i for i,g in enumerate(genes)}
    esm=torch.load(ESM,map_location='cpu',weights_only=False)
    data={s:load_context(s,mask,esm) for s in names}
    esm_train=sorted(set(t for s in names for t in data[s]['targets'])-banned)
    emb=torch.stack([esm[t].float() for t in esm_train]);xm=emb.mean(0);xs=emb.std(0).clamp_min(.05);del emb
    records=[]
    for s in names:
        d=data[s];tr,ok=transfer_features(data,s,d['targets'],source_contexts=names,forbidden_contexts=[args.held_out])
        sel=[i for i,t in enumerate(d['targets']) if ok[i] and t not in banned]
        ts=[d['targets'][i] for i in sel]
        records.append(dict(name=s,targets=ts,x=((torch.stack([esm[t].float() for t in ts])-xm)/xs).to('cuda'),c=torch.from_numpy(d['ctx']).to('cuda'),t=torch.from_numpy(tr[sel]).to('cuda'),y=torch.from_numpy(d['mean'][sel]).to('cuda'),valid=np.array([hashval(t) for t in ts])))
    net=BoundedResidual(len(genes),args.bound).cuda();opt=torch.optim.AdamW(net.parameters(),lr=3e-4,weight_decay=.01)
    def validation():
        vals=[]
        for r in records:
            ix=np.flatnonzero(r['valid']);p=predict(net,r['x'][ix],r['c'],r['t'][ix]).cpu().numpy();y=r['y'][ix].cpu().numpy()
            excluded=np.isin(genes,[r['targets'][i] for i in ix])
            pds=pds_raw(p,y,exclude=excluded)
            ratio=float(np.sum((p-y)**2)/max(np.sum(y*y),1e-9))
            vals.append(dict(context=r['name'],pds=pds,mse_ratio=ratio,selection=pds-.02*np.log1p(ratio)))
        return float(np.mean([v['selection'] for v in vals])),vals
    best,bv=validation();best_state=copy.deepcopy(net.state_dict());best_epoch=0;history=[dict(epoch=0,selection=best,validation=bv)]
    print('source-only baseline',history[-1],flush=True)
    print('fit records',[(r['name'],len(r['targets']),int(r['valid'].sum())) for r in records],flush=True)
    for epoch in range(1,args.epochs+1):
        net.train();losses=[]
        for r in records:
            order=rng.permutation(np.flatnonzero(~r['valid']))
            for off in range(0,len(order),192):
                ix=order[off:off+192]
                if len(ix)<8:continue
                p=net(r['x'][ix],r['c'].expand(len(ix),-1),r['t'][ix]);y=r['y'][ix]
                exclude=np.isin(genes,[r['targets'][i] for i in ix]);keep=torch.from_numpy(~exclude).cuda()
                pn=F.normalize(p[:,keep],dim=1);yn=F.normalize(y[:,keep],dim=1)
                ce=F.cross_entropy(pn@yn.T/.15,torch.arange(len(ix),device='cuda'))
                # Cap dominance of large responders without amplifying nearly zero responses.
                energy=y.square().sum(1).detach();den=energy.clamp_min(energy.median())
                err=((p-y).square().sum(1)/den.clamp_min(1e-8)).mean()
                contrast=(pn.mean(0)-yn.mean(0)).square().sum()
                loss=ce+.1*err+.5*contrast
                opt.zero_grad(set_to_none=True);loss.backward();torch.nn.utils.clip_grad_norm_(net.parameters(),1);opt.step();losses.append(float(loss.detach()))
        net.eval();score,vs=validation()
        history.append(dict(epoch=epoch,loss=float(np.mean(losses)),selection=score,validation=vs))
        if score>best+1e-5:best=score;best_epoch=epoch;best_state=copy.deepcopy(net.state_dict())
        print('epoch',epoch,'loss',round(np.mean(losses),4),'source_validation',round(score,6),'selected',best_epoch,flush=True)
    net.load_state_dict(best_state);net.eval()
    torch.save(dict(state=best_state,mean=xm,std=xs,genes=genes.tolist(),config=vars(args)|{'out':str(args.out)},source_contexts=names,selected_epoch=best_epoch),args.out/'model.pt')
    # This is the first read of any held-out perturbation responses in this experiment.
    ho=load_context(args.held_out,mask,esm)
    sel=[i for i,t in enumerate(ho['targets']) if t in banned];ts=[ho['targets'][i] for i in sel]
    tr,ok=transfer_features(data,args.held_out,ts,source_contexts=names,forbidden_contexts=[args.held_out])
    sel=np.array(sel)[ok];ts=np.array(ts)[ok];tr=tr[ok]
    x=((torch.stack([esm[t].float() for t in ts])-xm)/xs).cuda();c=torch.from_numpy(ho['ctx']).cuda();tt=torch.from_numpy(tr).cuda()
    pred=predict(net,x,c,tt).cpu().numpy();ta,tb=ho['a'][sel],ho['b'][sel]
    br,bs=suite(tr,ta,tb,genes=genes,targets=ts);nr,ns=suite(pred,ta,tb,genes=genes,targets=ts)
    qp=query_pds(pred,(ta+tb)*.5,np.isin(genes,ts));qb=query_pds(tr,(ta+tb)*.5,np.isin(genes,ts));d=qp-qb
    assert np.isclose(d.mean(),nr['pds']-br['pds'],atol=1e-6)
    boots=np.random.default_rng(20260930).choice(d,(5000,len(d)),replace=True).mean(1);ci=np.quantile(boots,[.025,.975])
    result=dict(held_out=args.held_out,seed=args.seed,selected_epoch=best_epoch,targets=len(ts),baseline=br,candidate=nr,pds_delta=float(d.mean()),pds_delta_ci_conditional_on_fixed_competitors=ci.tolist(),baseline_between=bs['between'],candidate_between=ns['between'],elapsed_seconds=time.time()-started,validation=history,notes='MSE and NMAE are development proxies; no official six-metric score. CI bootstraps queries with fixed competitors; one seed is not replication.')
    (args.out/'result.json').write_text(json.dumps(result,indent=2));np.savez_compressed(args.out/'held_predictions.npz',targets=np.asarray(ts,dtype=str),genes=np.asarray(genes,dtype=str),baseline=tr,candidate=pred,truth_a=ta,truth_b=tb,pds_delta_per_target=d)
    print('FINAL',json.dumps({k:v for k,v in result.items() if k!='validation'}),flush=True)
