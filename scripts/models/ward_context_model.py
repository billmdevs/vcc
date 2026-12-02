"""Supervised context-conditioned calibration learned from 16 public cell lines.

A small shared MLP predicts a bounded multiplier for each target/readout effect
from the baseline prediction and the target context's CONTROL expression. No
readout/target identities are learned, so it can extrapolate to the competition
panel, whose overlap with this training study is zero. Validation holds out
entire contexts and a target subset. Cas9-to-CRISPRi transfer needs a separate
external test and all six official metrics; these are development diagnostics.
"""
from vcc26.paths import DATA_ROOT
import argparse,json,time,copy
from pathlib import Path
import numpy as np
import torch
from torch import nn
from vcc26.atlas import profile,realize
from vcc26.hybrid import HybridPredictor
from vcc26.bench import pds
from vcc26.provenance import atomic_json,file_identity,stable_seed

DATA=DATA_ROOT
ROOT=DATA/'campaign/20261001_blog_review/ward'
FEATURES=['lfc','abs_lfc','readout_logcpm','target_logcpm','readout_context_deviation','target_context_deviation','target_log_norm']

class Calibrator(nn.Module):
    def __init__(self):
        super().__init__();self.net=nn.Sequential(nn.Linear(7,32),nn.SiLU(),nn.Linear(32,32),nn.SiLU(),nn.Linear(32,1))
        nn.init.zeros_(self.net[-1].weight);nn.init.zeros_(self.net[-1].bias)
    def forward(self,x):return 2*torch.sigmoid(self.net(x).squeeze(-1))

def features(lfc,p,targets,genes,center):
    lc=np.log1p(p*1e6).astype('float32');ix={g:i for i,g in enumerate(genes)};own=np.array([ix.get(t,-1) for t in targets]);tc=np.where(own>=0,lc[np.maximum(own,0)],0)
    rel=lc-center;tr=np.where(own>=0,rel[np.maximum(own,0)],0);norm=np.log1p(np.linalg.norm(lfc,axis=1)).astype('float32')
    return np.stack([lfc,np.abs(lfc),np.broadcast_to(lc,lfc.shape),np.broadcast_to(tc[:,None],lfc.shape),np.broadcast_to(rel,lfc.shape),np.broadcast_to(tr[:,None],lfc.shape),np.broadcast_to(norm[:,None],lfc.shape)],axis=-1).astype('float32')

def metrics(q,y,genes,ts):
    mask=~np.isin(genes,ts);a=q[:,mask].astype(float);b=y[:,mask].astype(float)
    return dict(pds=pds(q,y,~mask),sse=float(np.sum((a-b)**2)/np.maximum(np.sum(b*b),1e-12)),cosine=float(np.mean(np.sum(a*b,1)/np.maximum(np.linalg.norm(a,axis=1)*np.linalg.norm(b,axis=1),1e-12))))

@torch.no_grad()
def predict(model,F,p,mean,std,device, normmatch=False):
    out=[]
    for start in range(0,len(F),16):
        f=torch.as_tensor(F[start:start+16],device=device);w=model((f-mean)/std);lfc=f[:,:,0]*w
        if normmatch:lfc=lfc*torch.linalg.vector_norm(f[:,:,0],dim=1,keepdim=True)/torch.clamp(torch.linalg.vector_norm(lfc,dim=1,keepdim=True),min=1e-10)
        out.append(torch.clamp(lfc,-6,6).cpu().numpy())
    return np.concatenate(out)

def main(a):
    torch.set_num_threads(8);torch.set_float32_matmul_precision('highest');torch.manual_seed(a.seed);rng=np.random.default_rng(a.seed);device='cuda'
    out=a.out;out.mkdir(parents=True,exist_ok=True);started=time.time();z=np.load(ROOT/'counts.npz');contexts=z['contexts'];targets=z['targets'];fullgenes=z['genes'];measured=z['measured'];genes=fullgenes[measured]
    guide=z['guide'][:,:,:,measured].astype(float);controls=z['control'][:,:,measured];counts=z['cells'];nctx,nt,_,ng=guide.shape
    cp=controls.sum(1);cp/=cp.sum(1,keepdims=True);truth=profile(guide.sum(2))-profile(controls.sum(1))[:,None,:]
    # Fixed, prospective splits. Context labels were selected alphabetically,
    # before computing any outcome metric. Targets use a stable hash split.
    val_ctx=np.isin(contexts,['KYSE450','SLR23','U343']);test_ctx=np.isin(contexts,['C4I','T3M5','UMRC3']);train_ctx=~(val_ctx|test_ctx)
    val_target=np.array([stable_seed(20261001,'ward-target',str(t))%5==0 for t in targets]);train_target=~val_target
    valid=(counts.min(2)>=10)&(guide.sum(3).min(2)>0)
    cfgpath=DATA/'submissions/20260929_cap_grade/effects/config.json';cfg=json.loads(cfgpath.read_text())['identity']['config']
    if (ROOT/'hybrid_base.npy').exists():basefull=np.load(ROOT/'hybrid_base.npy')
    else:
        basefull=HybridPredictor(cfg).predict(targets,np.ones(len(fullgenes))/len(fullgenes));np.save(ROOT/'hybrid_base.npy',basefull)
    base=np.broadcast_to(basefull[:,measured],(nctx,nt,ng)).copy();base*=cp[:,None,:]*1e6>=.5
    center=np.log1p(cp[train_ctx]*1e6).mean(0).astype('float32')
    F=np.stack([features(base[c],cp[c],targets,genes,center) for c in range(nctx)])
    train_rows=np.argwhere(valid&train_ctx[:,None]&train_target[None,:]);val_rows=np.argwhere(valid&val_ctx[:,None]);test_rows=np.argwhere(valid&test_ctx[:,None])
    # Fit standardization to a reproducibly sampled subset of TRAINING inputs.
    fr=F[train_rows[:,0],train_rows[:,1]][:,::23].reshape(-1,7);mean=torch.as_tensor(fr.mean(0),device=device);std=torch.as_tensor(np.maximum(fr.std(0),.05),device=device)
    exclude=torch.as_tensor(np.isin(genes,targets),device=device)
    tp=torch.as_tensor(cp,dtype=torch.float32,device=device);ty=torch.as_tensor(truth,dtype=torch.float32,device=device)
    ident=dict(script=file_identity(__file__),data=file_identity(ROOT/'manifest.json'),counts=file_identity(ROOT/'counts.npz'),baseline=file_identity(cfgpath),seed=a.seed,objective=a.objective,normmatch=a.normmatch,train_contexts=contexts[train_ctx].tolist(),validation_contexts=contexts[val_ctx].tolist(),test_contexts=contexts[test_ctx].tolist(),training_targets=targets[train_target].tolist(),held_targets=targets[val_target].tolist(),features=FEATURES,architecture='7-32-32-1; SiLU; 2*sigmoid; output multiplier applied to LFC; no gene/context/target ID embeddings',genes=int(ng),train_rows=len(train_rows),validation_rows=len(val_rows),test_rows=len(test_rows))
    atomic_json(out/'experiment.json',ident);np.savez_compressed(out/'feature_parameters.npz',genes=genes,center=center,mean=mean.cpu().numpy(),std=std.cpu().numpy())
    print('DESIGN',json.dumps(ident),flush=True)
    def assess(model,which):
        rec=[];preds={}
        for c in np.flatnonzero(which):
            rows=np.flatnonzero(valid[c]);ts=targets[rows];lfc=base[c,rows] if model is None else predict(model,F[c,rows],cp[c],mean,std,device,a.normmatch);q=realize(cp[c],lfc)
            m=metrics(q,truth[c,rows],genes,ts);m.update(context=str(contexts[c]),targets=len(rows));rec.append(m);preds[str(contexts[c])]=lfc
        return rec,preds
    baseline,_=assess(None,val_ctx);print('BASELINE_VALID',json.dumps(baseline),flush=True);history=[];best=None
    for weight in ([.02,.2,2.] if a.objective=='rank' else [0.,.02,.2]):
        torch.manual_seed(a.seed);model=Calibrator().to(device);opt=torch.optim.AdamW(model.parameters(),lr=.001,weight_decay=.01)
        for epoch in range(1,a.epochs+1):
            order=rng.permutation(len(train_rows));model.train();losses=[]
            if a.objective=='rank':
                # Retrieval negatives must come from the SAME context.
                order=np.concatenate([rng.permutation(np.flatnonzero(train_rows[:,0]==c)) for c in rng.permutation(np.flatnonzero(train_ctx))])
            batches=[order[start:start+16] for start in range(0,len(order),16)]
            if a.objective=='rank':
                batches=[]
                for c in rng.permutation(np.flatnonzero(train_ctx)):
                    ix=rng.permutation(np.flatnonzero(train_rows[:,0]==c));batches.extend(ix[start:start+32] for start in range(0,len(ix),32))
            for batch in batches:
                rr=train_rows[batch];c=torch.as_tensor(rr[:,0],device=device);t=torch.as_tensor(rr[:,1],device=device);f=torch.as_tensor(F[rr[:,0],rr[:,1]],device=device)
                lfc=f[:,:,0]*model((f-mean)/std)
                if a.normmatch:lfc=lfc*torch.linalg.vector_norm(f[:,:,0],dim=1,keepdim=True)/torch.clamp(torch.linalg.vector_norm(lfc,dim=1,keepdim=True),min=1e-10)
                q=tp[c]*torch.exp2(torch.clamp(lfc,-6,6));q=q/q.sum(1,keepdim=True);delta=torch.log1p(5e4*q)-torch.log1p(5e4*tp[c]);x=delta[:,~exclude];y=ty[c,t][:,~exclude]
                mse=(x-y).square().mean();cos=1-torch.nn.functional.cosine_similarity(x,y,dim=1,eps=1e-8).mean();loss=mse+weight*cos
                if a.objective=='rank':
                    sim=torch.nn.functional.normalize(x,dim=1)@torch.nn.functional.normalize(y,dim=1).T
                    rankloss=torch.nn.functional.cross_entropy(sim/.05,torch.arange(len(rr),device=device));loss=mse+weight*rankloss
                opt.zero_grad(set_to_none=True);loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),1);opt.step();losses.append(float(loss.detach()))
            if epoch%5==0 or epoch==a.epochs:
                model.eval();ms,_=assess(model,val_ctx);gain=np.mean([m['pds']-b['pds'] for m,b in zip(ms,baseline)]);sse=np.mean([m['sse'] for m in ms]);passed=all(m['pds']>=b['pds']-.005 for m,b in zip(ms,baseline)) and gain>.005 and sse<np.mean([b['sse'] for b in baseline])*.99
                r=dict(cos_weight=weight,epoch=epoch,loss=float(np.mean(losses)),metrics=ms,pds_gain=float(gain),mean_sse=float(sse),gate=bool(passed));history.append(r);print('VALID',json.dumps(r),flush=True);atomic_json(out/'history.json',history)
                # Save the best valid candidate. Keep best diagnostic separately if all fail.
                if passed and (best is None or gain>best['pds_gain']):
                    best=r;torch.save(model.state_dict(),out/'model.pt');atomic_json(out/'selected.json',best)
        del model,opt;torch.cuda.empty_cache()
    result=dict(baseline_validation=baseline,selected=best,seconds=time.time()-started)
    if best:
        model=Calibrator().to(device);model.load_state_dict(torch.load(out/'model.pt',weights_only=True));model.eval();testbase,_=assess(None,test_ctx);testpred,lfcs=assess(model,test_ctx);result.update(test_baseline=testbase,test_candidate=testpred)
        testpass=all(q['pds']>=b['pds']-.005 and q['sse']<b['sse'] for q,b in zip(testpred,testbase));result['test_gate']=testpass
        # Independent previously built CRISPRi screens test assay transfer. No fitting here.
        external=[]
        for p in sorted((DATA/'campaign/20261001/kolf_zscore').glob('*_inputs.npz')):
            zz=np.load(p);gs=zz['genes'];ts=zz['targets'];lookup={g:i for i,g in enumerate(genes)};keep=np.array([g in lookup for g in gs]);ix=np.array([lookup.get(g,0) for g in gs]);cent=center[ix]
            f=features(zz['baseline'],zz['control_p'],ts,gs,cent);lfc=predict(model,f,zz['control_p'],mean,std,device,a.normmatch);lfc[:,~keep]=zz['baseline'][:,~keep]
            b=realize(zz['control_p'],zz['baseline']);q=realize(zz['control_p'],lfc);truth_ext=(zz['truth_a']+zz['truth_b'])*.5
            external.append(dict(context=p.stem,baseline=metrics(b,truth_ext,gs,ts),candidate=metrics(q,truth_ext,gs,ts)));np.savez_compressed(out/(p.stem+'_candidate.npz'),targets=ts,genes=gs,lfc=lfc)
        result['external_crispri']=external
    atomic_json(out/'results.json',result);print('COMPLETE',json.dumps(result),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--epochs',type=int,default=25);p.add_argument('--seed',type=int,default=20261001);p.add_argument('--objective',choices=['cosine','rank'],default='cosine');p.add_argument('--normmatch',action='store_true');main(p.parse_args())
