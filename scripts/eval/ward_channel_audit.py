"""Diagnose the frozen Ward model by changing one emission channel at a time.
Exploratory after whole-model rejection; no retraining and no hidden score claim.
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import argparse,json
from pathlib import Path
import numpy as np
from emission_probe import run,parse_arm
from ward_official import LOC,DATA
from vcc26.provenance import atomic_json,file_identity

def main(a):
 a.out.mkdir(parents=True,exist_ok=True)
 atomic_json(a.out/'experiment.json',dict(script=file_identity(__file__),reason='Frozen-model channel attribution after three-context full-model test; all arms fixed before inspecting these scores',seeds=a.seeds,contexts=list(LOC)))
 results=[]
 for context,(fixture,scorer,previous) in LOC.items():
  fixture,scorer,previous=(DATA/p for p in (fixture,scorer,previous))
  root=a.out/context;root.mkdir(exist_ok=True)
  b=np.load(previous/'baseline.npz');c=np.load(a.candidates/context/'candidate.npz')
  assert np.array_equal(b['genes'],c['genes']) and np.array_equal(b['targets'],c['targets'])
  for tag,profile,calls in [('profile_only',c['lfc'],b['lfc']),('calls_only',b['lfc'],c['lfc'])]:
   path=root/(tag+'.npz');np.savez_compressed(path,genes=b['genes'],targets=b['targets'],lfc=profile,call_lfc=calls)
   for seed in map(int,a.seeds.split(',')):
    spec=f'{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:{seed}'
    r=run(parse_arm(spec),fixture,root,path,scorer);results.append(dict(context=context,variant=tag,seed=seed,**r));atomic_json(a.out/'results.json',results)
 print(json.dumps(results),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--candidates',type=Path,default=DATA/'campaign/20261001_blog_review/ward/official');p.add_argument('--out',type=Path,default=DATA/'campaign/20261001_blog_review/ward/channels');p.add_argument('--seeds',default='0');main(p.parse_args())
