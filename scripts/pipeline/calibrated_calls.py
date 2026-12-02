"""Test Claude's supervised calibrator on DE-call ordering, holding profiles fixed.
A collapse of profile discrimination does not by itself refute a separate call
predictor. This experiment uses only source-study responses and visible controls.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json,pickle
from pathlib import Path
import numpy as np
from scipy.stats import rankdata
from rich_reliability import screen_block,build_features
from vcc26.challenge import axis
from emission_probe import run,parse_arm

def main(args):
 data=DATA_ROOT;args.out.mkdir(parents=True,exist_ok=True)
 with (data/'campaign/20260930/rich_reliability.pkl').open('rb') as f:model=pickle.load(f)['gbm']
 mask=np.load(data/'atlas/replogle_k562_gwps/measured.npy')&np.load(data/'atlas/viperturb_k562/measured.npy');genes=axis()[mask]
 sources={}
 for s in ['replogle_k562_gwps','orion_hct116']:
  targets,da,db,cpm,cells=screen_block(s,mask)
  full=(da+db)/2;gene_mean=np.abs(full).mean(0);gene_std=full.std(0);del full
  sources[s]=(targets,da,db,cpm,cells,gene_mean,gene_std)
  print('SOURCE',s,len(targets),flush=True)
 locations={'H1':(data/'campaign/20260909/fixtures/H1-8b792aeda4504351',data/'campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c'),
  'jurkat':(data/'campaign/20260911/fixtures/jurkat_100',data/'campaign/20260911/confirmation/evaluation/jurkat_100'),
  'hepg2':(data/'campaign/20260911/fixtures/hepg2_100',data/'campaign/20261001/hepg2_scorer')}
 results=[]
 for held in args.contexts.split(','):
  old=(data/'campaign/20261001/confirm_kolf_zscore'/held) if held!='hepg2' else (data/'campaign/20261001/confirm_kolf_norm_hepg2'/held)
  d=np.load(old/'baseline.npz');ts=d['targets'];expected=np.zeros((len(ts),len(genes)));n=np.zeros(len(ts))
  for name,(targets,da,db,cpm,cells,gene_mean,gene_std) in sources.items():
   ix={t:i for i,t in enumerate(targets)};present=np.array([t in ix for t in ts]);rows=np.array([ix[t] for t in ts[present]])
   x,features=build_features(da[rows],db[rows],cpm,cells[rows])
   if args.feature_cohort=='source':
    features[:,5]=np.broadcast_to(np.log10(gene_mean+1e-6),x.shape).ravel()
    features[:,6]=np.broadcast_to(np.log10(gene_std+1e-6),x.shape).ravel()
    features[:,10]=(np.abs(x)/np.maximum(gene_mean,1e-9)).ravel()
   weights=np.clip(model.predict(features),-.5,1.5).reshape(x.shape)
   expected[present]+=weights*x;n+=present
  expected/=np.maximum(n[:,None],1)
  base=d['lfc'];calls=base.copy();lookup={g:i for i,g in enumerate(d['genes'])};present=np.array([g in lookup for g in genes]);cols=np.array([lookup[g] for g in genes[present]])
  for i in range(len(ts)):
   if n[i]==0:continue
   values=expected[i,present]
   # Match the incumbent magnitude distribution on the measured core: change
   # rank and sign without silently changing grading scale or the call budget.
   ranks=rankdata(np.abs(values),method='average')-1
   ordered=np.sort(np.abs(base[i,cols]));magnitude=np.interp(ranks,np.arange(len(ordered)),ordered)
   calls[i,cols]=np.sign(values)*magnitude
  root=args.out/held;root.mkdir(exist_ok=True);path=root/'calls_only.npz'
  np.savez_compressed(path,targets=ts,genes=d['genes'],lfc=base,call_lfc=calls)
  (root/'summary.json').write_text(json.dumps(dict(profile_unchanged=bool(np.array_equal(base,d['lfc'])),feature_cohort=args.feature_cohort,core_genes=len(cols),changed_sign_fraction=float(np.mean(np.sign(calls[:,cols])!=np.sign(base[:,cols]))),note='Exploratory source-only calibration of calls; no profile change; no K562 held-out claim.'),indent=2))
  fixture,scorer=locations[held]
  result=run(parse_arm(f'calibrated_calls_{args.feature_cohort}_seed0=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:0'),fixture,root,path,scorer)
  results.append(dict(context=held,**result));(args.out/'results.json').write_text(json.dumps(results,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--contexts',default='H1,jurkat,hepg2');p.add_argument('--feature-cohort',choices=['source','query'],default='source');main(p.parse_args())
