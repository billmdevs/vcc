"""Emit and officially score a frozen two-seed residual ensemble on a K562 fixture.

This is a second development panel, not an untouched independent study. It
compares identical source/control inputs and emitter seeds for baseline/candidate.
"""
from pathlib import Path
import sys,json,time,argparse
import numpy as np
import scipy.sparse as sp
import torch
import anndata as ad
sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from bounded_residual import BoundedResidual,load_context,predict
from esm_model import ESM
from vcc26.challenge import axis
from vcc26.deep.context_transfer import transfer_features
from vcc26.spectral import inverse_effect
from mse_optimize import bulk
from emission_probe import run,parse_arm
ap=argparse.ArgumentParser();ap.add_argument('--fixture',type=Path,default=Path.home()/'vcc-data/campaign/20260911/fixtures/k562_response_100');ap.add_argument('--out',type=Path,default=Path.home()/'vcc-data/campaign/20260930/bounded_confirmation');ap.add_argument('--scorer',type=Path);args=ap.parse_args()
ROOT=args.out;ROOT.mkdir(parents=True,exist_ok=True);fixture=args.fixture
torch.set_num_threads(8)
models=[torch.load(Path.home()/f'vcc-data/campaign/20260930/bounded_replogle_k562_gwps_seed{s}/model.pt',map_location='cpu',weights_only=False) for s in [0,1]]
genes=np.array(models[0]['genes']);mask=np.isin(axis(),genes)
assert np.array_equal(axis()[mask],genes)
assert all(m['source_contexts']==models[0]['source_contexts'] and m['genes']==models[0]['genes'] for m in models)
esm=torch.load(ESM,map_location='cpu',weights_only=False)
data={s:load_context(s,mask,esm) for s in models[0]['source_contexts']}
meta=json.loads((fixture/'manifest.json').read_text());targets=meta['targets'];visible=ad.read_h5ad(fixture/'visible.h5ad');counts=sp.csr_matrix(visible.X);fg=visible.var_names.to_numpy().astype(str);mapping={g:i for i,g in enumerate(fg)};cols=np.array([mapping.get(g,-1) for g in genes]);valid_cols=cols>=0;cp=np.zeros(len(genes));cp[valid_cols]=np.asarray(counts.sum(0)).ravel().astype('float64')[cols[valid_cols]];cp/=cp.sum()
tr,ok=transfer_features(data,'replogle_k562_gwps',targets,source_contexts=models[0]['source_contexts'],forbidden_contexts=['replogle_k562_gwps']);print('source coverage',sum(ok),len(ok),flush=True)
c=torch.from_numpy(bulk(cp).astype('float32'));tt=torch.from_numpy(tr);predictions=[]
for m in models:
 net=BoundedResidual(len(genes),m['config']['bound']);net.load_state_dict(m['state']);net.eval()
 x=(torch.stack([esm[t].float() if t in esm else m['mean'] for t in targets])-m['mean'])/m['std']
 out=predict(net,x,c,tt).numpy();out[~ok]=tr[~ok]
 missing=np.array([t not in esm for t in targets]);out[missing]=tr[missing];predictions.append(out)
for tag,delta in [('baseline',tr),('residual_ensemble',np.mean(predictions,axis=0))]:
 lfc=np.zeros((len(targets),len(fg)));lfc[:,cols[valid_cols]]=np.clip(.9*inverse_effect(cp,delta),-3,3)[:,valid_cols]
 np.savez_compressed(ROOT/f'{tag}.npz',targets=np.array(targets),genes=fg,lfc=lfc)
# Serialize with the atlas build, since both need substantial GPU memory.
end=time.monotonic()+900
while not (Path.home()/'vcc-data/atlas/viperturb_k562/complete.json').exists():
 if time.monotonic()>end:raise TimeoutError('Atlas wait expired')
 time.sleep(5)
records=[]
for tag in ['baseline','residual_ensemble']:
 spec=f'{tag}=mode:emit,calls:{min(12000,len(fg))},push:.6,tail:.05,grade:.9,pool:visible,seed:0'
 records.append(run(parse_arm(spec),fixture,ROOT,ROOT/f'{tag}.npz',args.scorer or ROOT/'scorer'))
 (ROOT/'results.json').write_text(json.dumps(records,indent=2))
