"""Non-essential response-panel test: select on half A, score only half B.

Reports uncorrected expression error relative to the zero prediction and PDS; neither
is labelled an official six-metric score. Half A is never given to the predictor. This
models a response-enriched challenge without selecting on the scored measurements.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import json,numpy as np,pandas as pd
from vcc26.atlas import Screen,profile,realize
from vcc26 import challenge
from vcc26.bench import pds
from vcc26.hybrid import HybridPredictor
from vcc26.provenance import atomic_json,file_identity
ROOT=DATA_ROOT/'campaign/20260911'
axis=challenge.axis();genes=np.arange(len(axis));idx={g:i for i,g in enumerate(axis)}
fixed=json.loads((ROOT/'spectral/panels.json').read_text())['panels'];results=[]
for name,held,corpora in [('orion_hct116','HCT116',['replogle_k562_gwps']),('orion_hek293t','HEK293T',['replogle_k562_gwps','xatlas_hct116']),('replogle_k562_gwps','K562',['xatlas_hct116'])]:
 s=Screen.load(name);targets=fixed[name];sums=s.halves(targets,genes);ctrl=s.control_halves(genes)
 a=profile(sums[0])-profile(ctrl[0]);b=profile(sums[1])-profile(ctrl[1]);own=np.array([idx.get(t,-1) for t in targets]);rows=np.flatnonzero(own>=0)
 selection=a.copy();selection[rows,own[rows]]=0
 chosen=np.argsort(-np.sum(selection**2,axis=1))[:100]
 selected=[targets[i] for i in chosen];real=b[chosen];own=own[chosen];keep=s.measured
 # Control-only composition supplied to prediction; scored effects use the separate B pool.
 p=ctrl[0]/ctrl[0].sum();b_base=profile(ctrl[0])-profile(ctrl[1])
 masks=np.isin(axis,selected);mask=np.ones(real.shape,dtype=bool)
 rows=np.flatnonzero(own>=0);mask[rows,own[rows]]=False;mask[:,~keep]=False
 zero_error=float(np.sum(real[mask]**2))
 for tag,mix,conf in [('base',0,False),('quarter',.25,False),('confident',.5,True)]:
  config=dict(corpora=corpora,mix=mix,scale=.9,confidence_weighted=conf)
  pred=realize(p,HybridPredictor(config,held_out=held).predict(selected,p))+b_base
  result=dict(held=held,method=tag,pds=pds(pred[:,keep],real[:,keep],masks[keep]),
              plugin_mse_ratio=float(np.sum((pred-real)[mask]**2)/zero_error),zero_energy=zero_error,targets=len(selected))
  results.append(result);print(result,flush=True)
  pd.DataFrame(results).to_csv(ROOT/'independent_response_bench.csv',index=False)
 atomic_json(ROOT/f'independent_response_{held}.json',dict(selection_half='A',scoring_half='B',targets=selected,code=file_identity(__file__),caveat='Same guide/batch designs across random halves; plug-in MSE is not official jackknife-corrected MSE'))
