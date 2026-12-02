"""Separate the observed KOLF discrimination gain from incumbent DE-call ranking.

Uses the frozen norm-preserving KOLF effects already generated from visible
controls. No held-out response enters the prediction. Protected strong entries
are an optional, explicit development arm; a held-out score is still required.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json
from pathlib import Path
import numpy as np
from emission_probe import run,parse_arm
from vcc26.provenance import file_identity,atomic_json

def main(a):
 data=DATA_ROOT;root=data/'campaign/20261001';a.out.mkdir(parents=True,exist_ok=True)
 places={'H1':(root/'confirm_kolf_norm/H1',data/'campaign/20260909/fixtures/H1-8b792aeda4504351',data/'campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c'),
 'jurkat':(root/'confirm_kolf_norm/jurkat',data/'campaign/20260911/fixtures/jurkat_100',data/'campaign/20260911/confirmation/evaluation/jurkat_100'),
 'hepg2':(root/'confirm_kolf_norm_hepg2/hepg2',data/'campaign/20260911/fixtures/hepg2_100',root/'hepg2_scorer')}
 records=[]
 for context in a.contexts.split(','):
  previous,fixture,scorer=places[context];b=np.load(previous/'baseline.npz');k=np.load(previous/'kolf.npz');base=b['lfc'];candidate=k['lfc'].copy()
  np.testing.assert_array_equal(b['genes'],k['genes']);np.testing.assert_array_equal(b['targets'],k['targets'])
  if a.protect:
   strong=np.argpartition(-np.abs(base),a.protect-1,axis=1)[:,:a.protect]
   fixed=np.zeros_like(base,dtype=bool);fixed[np.arange(len(base))[:,None],strong]=True
   # Preserve the weak-coordinate norm separately, so the strong coordinates
   # stay numerically identical rather than moving during global rescaling.
   weak=~fixed;scale=np.linalg.norm(np.where(weak,base,0),axis=1)/np.maximum(np.linalg.norm(np.where(weak,candidate,0),axis=1),1e-10)
   candidate=np.where(fixed,base,candidate*scale[:,None]);candidate=np.clip(candidate,-3,3)
  work=a.out/context;work.mkdir(exist_ok=True);path=work/'effects.npz'
  np.savez_compressed(path,targets=b['targets'],genes=b['genes'],lfc=candidate,call_lfc=base)
  atomic_json(work/'experiment.json',dict(protect=a.protect,base=file_identity(previous/'baseline.npz'),candidate=file_identity(previous/'kolf.npz'),script=file_identity(__file__),calls='incumbent unchanged'))
  for seed in map(int,a.seeds.split(',')):
   tag=f'profile_only_protect{a.protect}_seed{seed}'
   result=run(parse_arm(f'{tag}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:{seed}'),fixture,work,path,scorer)
   records.append(dict(context=context,**result));atomic_json(a.out/'results.json',records)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);p.add_argument('--contexts',default='hepg2,jurkat,H1');p.add_argument('--seeds',default='0');p.add_argument('--protect',type=int,default=0);main(p.parse_args())
