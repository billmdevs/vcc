"""Measure the published identical-cell baseline alongside helper defaults.

This creates a separate comparator artifact; it never overwrites prior scores.
"""
from pathlib import Path
import json
from vcc26.evalx.tierA import _run,scale_scores
from vcc26.provenance import atomic_json,file_identity,complete
work=Path.home()/'vcc-data/campaign/20260910'
fixture=Path.home()/'vcc-data/campaign/20260909/fixtures/H1-8b792aeda4504351'
root=work/'anchor_audit/H1_tile';root.mkdir(parents=True,exist_ok=True)
cache=next((Path.home()/'vcc-data/campaign/20260909/evaluation').glob('H1-*/real_cache'))
args=['--preset','vcc2026','--pert-col','target_gene','--control','non-targeting','--cache-real',str(cache)]
_run(['baseline','-ar',str(fixture/'evaluation.h5ad'),'-o',str(root/'baseline'),'--emit','tile','--save-pred',str(root/'baseline_arm.h5ad'),*args])
_run(['prep-real-bundle','--real',str(fixture/'evaluation.h5ad'),'--baseline',str(root/'baseline_arm.h5ad'),'-o',str(root/'bundle'),'--id','H1-tile-audit','--force',*args])
records=[]
for base in [Path.home()/'vcc-data/campaign/20260909/candidates/H1',work/'learned/H1']:
 for p in base.glob('*/result.json'):
  out=p.parent
  if not (out/'score/run_meta.json').exists():continue
  try:
   scores=scale_scores(out/'score',root/'bundle',out/'scaled_tile_audit.csv')
   old=json.loads(p.read_text());records.append({'tag':old['tag'],'directory':str(out),'old_overall':old['overall'],**scores})
  except Exception as e:print('SKIP',out.name,str(e)[:180],flush=True)
atomic_json(root/'rescored.json',records)
complete(root/'complete.json',{'fixture':file_identity(fixture/'complete.json'),'code':file_identity(__file__)},[root/'rescored.json',root/'bundle/manifest.json'])
for r in sorted(records,key=lambda x:x['overall'],reverse=True)[:12]:print(r,flush=True)
