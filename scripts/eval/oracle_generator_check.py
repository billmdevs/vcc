"""Known-answer generator/scorer test. Outputs are NEVER submission candidates."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import gc,json
import anndata as ad
import numpy as np
import scipy.sparse as sp
from vcc26.engine.gpu import GPUGenerator
from vcc26.engine.generate import assemble_prediction
from vcc26.evalx.campaign import bridge_controls,de_diagnostics
from vcc26.evalx.tierA import build_bundle,run_pred,scale_scores
from vcc26.provenance import atomic_json,stable_seed
work=DATA_ROOT/'campaign/20260910';fixture=DATA_ROOT/'campaign/20260909/fixtures/H1-8b792aeda4504351'
root=work/'oracle_diagnostic_DO_NOT_SUBMIT';root.mkdir(parents=True,exist_ok=True)
visible=ad.read_h5ad(fixture/'visible.h5ad');real=ad.read_h5ad(fixture/'evaluation.h5ad');genes=real.var_names.to_numpy().astype(str)
assert list(visible.var_names)==list(genes)
engine=GPUGenerator(visible.X,pooled=True,iterations=4)
control=np.asarray(visible.X.sum(axis=0)).ravel().astype(float);control/=control.sum()
labels=real.obs.target_gene.astype(str).to_numpy();targets=json.loads((fixture/'manifest.json').read_text())['targets'];blocks={}
for t in targets:
 prob=np.asarray(real.X[labels==t].sum(axis=0)).ravel().astype(float);prob/=prob.sum()
 lfc=np.log2((prob+1e-12)/(control+1e-12))
 blocks[t]=engine.generate(lfc,rng=np.random.default_rng(stable_seed(41,'oracle',t)))
a=assemble_prediction(blocks,genes,context='H1');a.obs_names=['oracle_diagnostic_'+str(i) for i in range(len(a))];a.uns['purpose']='Uses evaluation truth. Diagnostic only. Never submit.';a.write_h5ad(root/'prediction.h5ad');del a,blocks,visible,real,engine;gc.collect()
scorer=next((DATA_ROOT/'campaign/20260909/evaluation').glob('H1-*/real_cache')).parent
bundle=build_bundle(fixture/'evaluation.h5ad',scorer,cache_real=scorer/'real_cache')
bridge_controls(root/'prediction.h5ad',fixture/'evaluation.h5ad',root/'scoring_prediction.h5ad')
score=run_pred(root/'scoring_prediction.h5ad',fixture/'evaluation.h5ad',root/'score',cache_real=scorer/'real_cache',write_degenes=True)
result={'purpose':'Oracle diagnostic. Never a candidate.',**scale_scores(score,bundle,root/'scaled.csv'),**de_diagnostics(score)}
atomic_json(root/'result.json',result);print(json.dumps(result),flush=True)
if result['mse']<.8:raise RuntimeError('Known-answer generator failed to reproduce pooled expression')
