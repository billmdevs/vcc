"""Prospectively confirm frozen call-only variant on an additional emission seed."""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import json
from pathlib import Path
from emission_probe import run,parse_arm
from ward_official import LOC,DATA
from vcc26.provenance import atomic_json,file_identity

def main():
 root=DATA/'campaign/20261001_blog_review/ward';out=root/'calls_confirmation';out.mkdir(exist_ok=True);records=[]
 atomic_json(out/'experiment.json',dict(script=file_identity(__file__),decision='After all three seed-0 aggregates improved, freeze call-only variant; confirm with seed 1; retain baseline profile, same call budget and cell generator',selected_model=file_identity(root/'rank_model_bounded/model.pt'),contexts=list(LOC),seeds=[1]))
 for context,(fixture,scorer,previous) in LOC.items():
  fixture,scorer,previous=(DATA/p for p in (fixture,scorer,previous));work=out/context
  for tag,dest,path in [('baseline',previous,previous/'baseline.npz'),('calls_only',work,root/'channels'/context/'calls_only.npz')]:
   r=run(parse_arm(f'{tag}_seed1=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:1'),fixture,dest,path,scorer);records.append(dict(context=context,variant=tag,seed=1,**r));atomic_json(out/'results.json',records)
 print(json.dumps(records),flush=True)
if __name__=='__main__':main()
