"""Test a frozen neural correction on the incumbent; hold call ranking fixed."""
from pathlib import Path
import json,sys
import numpy as np
import torch
import anndata as ad
sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from bounded_residual import BoundedResidual,predict
from esm_model import ESM
from emission_probe import run,parse_arm
from vcc26.challenge import axis
from vcc26.hybrid import HybridPredictor
from vcc26.atlas import profile
ROOT=Path.home()/'vcc-data/campaign/20260930/production_residual';ROOT.mkdir(parents=True,exist_ok=True)
fixture=Path.home()/'vcc-data/campaign/20260909/fixtures/H1-8b792aeda4504351';scorer=Path.home()/'vcc-data/campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c'
torch.set_num_threads(8)
meta=json.loads((fixture/'manifest.json').read_text());targets=meta['targets'];a=ad.read_h5ad(fixture/'visible.h5ad');genes=a.var_names.to_numpy().astype(str);cp=np.asarray(a.X.sum(0)).ravel().astype(float);cp/=cp.sum();allg=axis();idx={g:i for i,g in enumerate(allg)};valid=np.array([g in idx for g in genes]);gi=np.array([idx.get(g,0) for g in genes]);target_p=np.zeros(len(allg));target_p[gi[valid]]=cp[valid];target_p/=target_p.sum()
config=json.loads((Path.home()/'vcc-data/submissions/20260929_cap_grade/effects/config.json').read_text())['identity']['config']
lfc_full=HybridPredictor(config,held_out='H1').predict(targets,target_p);lfc=np.zeros((len(targets),len(genes)));lfc[:,valid]=lfc_full[:,gi[valid]]
models=[torch.load(Path.home()/f'vcc-data/campaign/20260930/bounded_replogle_k562_gwps_seed{s}/model.pt',map_location='cpu',weights_only=False) for s in [0,1]]
esm=torch.load(ESM,map_location='cpu',weights_only=False);modelg=models[0]['genes'];lookup={g:i for i,g in enumerate(genes)};cols=np.array([lookup.get(g,-1) for g in modelg]);present=cols>=0
p=np.zeros(len(modelg));p[present]=cp[cols[present]];p/=p.sum();q=cp[None,:]*np.exp2(lfc);q/=q.sum(1,keepdims=True);qc=np.zeros((len(targets),len(modelg)));qc[:,present]=q[:,cols[present]];mass=qc.sum(1,keepdims=True);qc/=mass
tr=(profile(qc)-profile(p)).astype('float32');tt=torch.from_numpy(tr);c=torch.from_numpy(profile(p).astype('float32'));predictions=[]
for m in models:
 net=BoundedResidual(len(modelg),m['config']['bound']);net.load_state_dict(m['state']);net.eval()
 x=(torch.stack([esm[t].float() if t in esm else m['mean'] for t in targets])-m['mean'])/m['std'];pr=predict(net,x,c,tt).numpy();missing=np.array([t not in esm for t in targets]);pr[missing]=tr[missing];predictions.append(pr)
pr=np.mean(predictions,axis=0);newcore=np.expm1(np.maximum(profile(p)[None,:]+pr,0))/50000;newcore[:,~present]=0;newcore/=np.maximum(newcore.sum(1,keepdims=True),1e-12);newq=q.copy();newq[:,cols[present]]=newcore[:,present]*mass
newlfc=np.zeros_like(lfc);expressed=cp>0;newlfc[:,expressed]=np.log2(np.maximum(newq[:,expressed],1e-12)/cp[expressed]);newlfc=np.clip(newlfc,-3,3)
np.savez_compressed(ROOT/'incumbent.npz',targets=np.array(targets),genes=genes,lfc=lfc)
np.savez_compressed(ROOT/'profile_correction.npz',targets=np.array(targets),genes=genes,lfc=newlfc,call_lfc=lfc)
(ROOT/'experiment.json').write_text(json.dumps(dict(incumbent_config=config,model_sources=models[0]['source_contexts'],checkpoint_epochs=[m['selected_epoch'] for m in models],correction_genes=int(present.sum()),note='Profile correction only; call ranking from incumbent is frozen. H1 is reused development data, not independent confirmation.'),indent=2))
print('profile correction ready',int(present.sum()),'genes',flush=True)
records=[]
for seed in [0,1]:
 for tag in ['incumbent','profile_correction']:
  spec=f'{tag}_seed{seed}=mode:emit,calls:12000,push:.6,tail:.05,grade:.9,pool:visible,seed:{seed}'
  records.append(run(parse_arm(spec),fixture,ROOT,ROOT/f'{tag}.npz',scorer));(ROOT/'results.json').write_text(json.dumps(records,indent=2))
