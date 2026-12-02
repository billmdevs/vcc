"""Reproducible atlas benchmark: target panels selected from metadata only.

Model fits exclude every benchmark target and every challenge target. Full held-out
contexts are excluded from each prediction's source pool. T-cell conditions are grouped
as one context and never split between training sources and evaluation.
"""
from vcc26.paths import DATA_ROOT
import argparse,json,time
from pathlib import Path
import numpy as np
import pandas as pd
import torch
from vcc26 import challenge
from vcc26.atlas import Screen,realize
from vcc26.bench import mse_ratio,optimal_scale,pooled_cosine
from vcc26.spectral import SpectralModel,inverse_effect,half_effects,masked_mean
from vcc26.provenance import atomic_json,file_identity,stable_seed
from vcc26.transfer import source_lfc

DATA=DATA_ROOT
ROOT=DATA/'campaign/20260911/spectral'
SCREENS=['orion_hct116','orion_hek293t','replogle_k562_gwps','tcell_rest','tcell_stim8hr','tcell_stim48hr']

def group(name):return 'tcell' if name.startswith('tcell') else name

def panels(screens, n=400):
    essential=set(pd.read_parquet(DATA/'signatures/replogle_rpe1.stats.pert.parquet').target)|set(pd.read_parquet(DATA/'signatures/replogle_k562_essential.stats.pert.parquet').target)
    out={}
    for name,s in screens.items():
        if name.startswith('tcell_stim'):continue
        eligible=[t for t in s.targets.target if t!='non-targeting' and s.cells[t]>=200 and t not in essential
                  and min(s.targets.loc[s.row[t],['cells_a','cells_b']])>=50]
        # Non-essential panel membership uses no expression, effect or scorer output.
        out[name]=sorted(np.random.default_rng(stable_seed(20260911,name)).choice(eligible,min(n,len(eligible)),replace=False).tolist())
    return out

def gpu_pds(pred,real,exclude):
    p=torch.as_tensor(np.asarray(pred[:,~exclude],dtype=np.float32),device='cuda')
    r=torch.as_tensor(np.asarray(real[:,~exclude],dtype=np.float32),device='cuda')
    p=torch.nn.functional.normalize(p,dim=1);r=torch.nn.functional.normalize(r,dim=1)
    sim=p@r.T;own=sim.diag()[:,None]
    k=(sim>own).sum(1)+.5*((sim==own).sum(1)-1)
    return float((1-k/(len(p)-1)).mean())

def evaluate(pred,real,var,own,exclude):
    alpha,best=optimal_scale(pred,real,var,own)
    return dict(pds=gpu_pds(pred,real,exclude),mse=mse_ratio(pred,real,var,own),alpha_diagnostic=alpha,
                mse_oracle_scale_diagnostic=best,cosine=pooled_cosine(pred,real,var))

def prepare(n=400):
    ROOT.mkdir(parents=True,exist_ok=True)
    names=challenge.axis();genes=np.arange(len(names));screens={s:Screen.load(s) for s in SCREENS}
    fixed=panels(screens,n=n)
    banned=sorted(set(challenge.panel()).union(*[set(t) for t in fixed.values()]))
    atomic_json(ROOT/'panels.json',dict(panels=fixed,excluded_training_targets=banned,seed=20260911,selection='metadata only; non-essential; cells>=200, each half>=50'))
    all_queries=sorted(set(challenge.panel()).union(*[set(t) for t in fixed.values()]))
    for name,screen in screens.items():
        path=ROOT/(name+'.npz')
        if path.exists():
            with np.load(path) as f:
                if f['targets'].tolist()==all_queries:print('cached',name,flush=True);continue
        start=time.time();lfc,present=source_lfc(screen,all_queries,genes,min_cells=50)
        effects=np.zeros_like(lfc,dtype=np.float32);rows=np.flatnonzero(present)
        effects[rows]=screen.effects([all_queries[i] for i in rows],genes)[0]
        print('fit',name,len(all_queries),flush=True)
        model=SpectralModel.fit(screen,genes,exclude_targets=banned,rank=256,max_targets=5000)
        p=screen.control_proportions(genes)
        saved={'targets':np.asarray(all_queries),'genes':names.astype(str),'present':present,'measured':screen.measured,
               'raw_lfc':lfc.astype(np.float32),'delta':effects,'p_control':p,'basis':model.basis,'reliability':model.reliability,
               'training_targets':np.asarray(model.train_targets)}
        for rank in [16,64,256]:
            denoised=model.predict(effects,rank=rank)
            saved[f'delta_r{rank}']=denoised.astype(np.float32)
            saved[f'lfc_r{rank}']=inverse_effect(p,denoised).astype(np.float32)
        # Cross-half variance for sparse, heavy-tailed residual thresholding.
        a,b=half_effects(screen,[all_queries[i] for i in rows],genes)
        noise=np.zeros_like(effects);noise[rows]=(a-b)**2/4
        for strength in [1,4]:
            # Positive-part empirical signal fraction preserves strong sparse effects.
            fraction=np.maximum(0,1-strength*noise/np.maximum(effects**2,1e-10))
            saved[f'lfc_sparse{strength}']=inverse_effect(p,effects*fraction).astype(np.float32)
        np.savez(path,**saved)
        atomic_json(ROOT/(name+'.json'),dict(screen=name,code=file_identity(__file__),model=file_identity('src/vcc26/spectral.py'),train_targets=model.train_targets,seconds=time.time()-start))
        print('prepared',name,round(time.time()-start,1),'s',flush=True)

def run():
    names=challenge.axis();genes=np.arange(len(names));panels=json.loads((ROOT/'panels.json').read_text())['panels']
    cache={s:np.load(ROOT/(s+'.npz')) for s in SCREENS};query=cache[SCREENS[0]]['targets'].tolist();qidx={t:i for i,t in enumerate(query)}
    results=[]
    for held,targets in panels.items():
        screen=Screen.load(held);ix=np.array([qidx[t] for t in targets]);keep=screen.measured
        real,var=screen.effects(targets,genes);real,var=real[:,keep],var[:,keep]
        index={g:i for i,g in enumerate(names[keep])};own=np.array([index.get(t,-1) for t in targets]);exclude=np.isin(names[keep],targets)
        p=screen.control_proportions(genes)
        denom=float(np.sum(real*real-var))
        print('held',held,'signal',round(denom,3),'targets',len(targets),flush=True)
        source_sets={s:[s] for s in SCREENS if group(s)!=group(held)}
        source_sets['all']=[s for s in SCREENS if group(s)!=group(held)]
        source_sets['legacy']=[s for s in ['orion_hct116','replogle_k562_gwps'] if group(s)!=group(held)]
        source_sets['base3']=[s for s in SCREENS[:3] if group(s)!=group(held)]
        source_sets['tcell']=[s for s in SCREENS[3:] if group(s)!=group(held)]
        for label,sources in source_sets.items():
            if not sources:continue
            weights=[1/3 if s.startswith('tcell') else 1 for s in sources]
            present=[cache[s]['present'][ix] for s in sources];measured=[cache[s]['measured'] & (cache[s]['p_control'] > 5e-6) for s in sources]
            for method in ['raw_lfc','lfc_r16','lfc_r64','lfc_r256','lfc_sparse1','lfc_sparse4','blend64','blend256','delta_r64','delta_r256']:
                xs=[]
                for s in sources:
                    if method.startswith('blend'):
                        rank=method[5:];xs.append(.5*cache[s][f'lfc_r{rank}'][ix]+.5*cache[s]['raw_lfc'][ix])
                    else:xs.append(cache[s][method][ix])
                combined=masked_mean(xs,present,measured,weights)
                if method.startswith('delta'):combined=inverse_effect(p,combined)
                for scale in [.15,.4,.8]:
                    pred=realize(p,combined*scale)[:,keep]
                    result=evaluate(pred,real,var,own,exclude)
                    results.append(dict(held=held,source=label,method=method,scale=scale,signal=denom,**result))
        frame=pd.DataFrame(results);frame.to_csv(ROOT/'benchmark_expr5.csv',index=False)
        view=frame[frame.held==held].sort_values('mse')
        print(view.head(12).round(4).to_string(index=False),flush=True)
    for f in cache.values():f.close()

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--stage',choices=['prepare','run','all'],default='all');p.add_argument('--n',type=int,default=400);a=p.parse_args()
    torch.set_num_threads(8);torch.set_float32_matmul_precision('highest')
    if a.stage in ['prepare','all']:prepare(a.n)
    if a.stage in ['run','all']:run()
