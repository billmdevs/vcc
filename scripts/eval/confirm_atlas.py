"""Generate cells and confirm frozen atlas candidates with the official six metrics."""
from vcc26.paths import DATA_ROOT
import argparse,gc,json,time
from pathlib import Path
import anndata as ad
import numpy as np
import scipy.sparse as sp
from vcc26 import challenge
from vcc26.atlas_predictor import AtlasPredictor
from vcc26.hybrid import HybridPredictor
from vcc26.engine.calibrated import CalibratedGenerator
from vcc26.provenance import atomic_json,complete,digest,file_identity,stable_seed,source_identity,cache_valid
from vcc26.engine.gpu import GPUGenerator
from vcc26.engine.generate import assemble_prediction
from vcc26.evalx.campaign import bridge_controls,de_diagnostics
from vcc26.evalx.tierA import build_bundle,run_pred,scale_scores

ROOT=DATA_ROOT/'campaign/20260911/confirmation'

def run(fixture,configs,evaluation=None):
    fixture=Path(fixture);meta=json.loads((fixture/'manifest.json').read_text());held=meta['context'];targets=meta['targets']
    evaluation=Path(evaluation) if evaluation else ROOT/'evaluation'/fixture.name
    cache=evaluation/'real_cache'
    bundle=build_bundle(fixture/'evaluation.h5ad',evaluation,cache_real=cache,baseline_emit='tile')
    visible=ad.read_h5ad(fixture/'visible.h5ad');genes=visible.var_names.to_numpy().astype(str)
    if not (visible.obs.target_gene.astype(str)=='non-targeting').all():raise ValueError('Predictor received perturbed controls')
    counts=sp.csr_matrix(visible.X,dtype=np.int32);pool=np.asarray(counts.sum(0)).ravel().astype(float)
    axis=challenge.axis();idx={g:i for i,g in enumerate(axis)};columns=np.array([idx.get(g,-1) for g in genes]);valid=columns>=0
    target_p=np.zeros(len(axis));target_p[columns[valid]]=pool[valid];target_p/=target_p.sum()
    engines={};results=[]
    for config in configs:
        source_files=[Path('src/vcc26')/n for n in ['atlas_predictor.py','atlas.py','spectral.py','transfer.py','engine/gpu.py','engine/calibrated.py','hybrid.py','backbone/library.py','context_response.py','functional_prior.py']]
        identity=dict(config=config,fixture=file_identity(fixture/'complete.json'),code=source_identity(source_files),runner=file_identity(__file__))
        root=ROOT/held/(config['tag']+'-'+digest(identity)[:12]);root.mkdir(parents=True,exist_ok=True)
        if cache_valid(root/'complete.json',identity):results.append(json.loads((root/'result.json').read_text()));continue
        start=time.time();prediction=root/'prediction.h5ad';predid=dict(parent=identity,stage='cells')
        if not cache_valid(root/'prediction.complete.json',predid):
            predictor=(HybridPredictor if config.get('predictor')=='hybrid' else AtlasPredictor)(config,held_out=held);lfc_full=predictor.predict(targets,target_p)
            if config.get('functional_prior'):
                from vcc26.functional_prior import FunctionalPrior
                prior=FunctionalPrior(config['corpora'],held_out=held,k=config.get('functional_k',5))
                neighbor,support=prior.predict(targets,target_p)
                alpha=config.get('functional_strength',.15)*(support>0)
                lfc_full=(1-alpha[:,None])*lfc_full+alpha[:,None]*neighbor*config.get('scale',.9)
            if config.get('context_response'):
                from vcc26.context_response import ContextResponse
                from vcc26.atlas_predictor import context_group
                if context_group(held) in {'hct116','k562'}:raise ValueError('Context model controls overlap held context')
                mapping=sp.csr_matrix((np.ones(valid.sum()),(np.arange(valid.sum()),columns[valid])),shape=(valid.sum(),len(axis)))
                aligned=(counts[:,valid]@mapping).tocsr()
                transport=ContextResponse(aligned,ridge=config.get('cov_ridge',.1),rank=config.get('cov_rank',64))
                lfc_full=transport.transform(lfc_full,strength=config.get('cov_strength',.25))
            lfc=np.zeros((len(targets),len(genes)));lfc[:,valid]=lfc_full[:,columns[valid]]
            pooled=config.get('pooled',True);engine_key=(config.get('engine','gpu'),pooled)
            if engine_key not in engines:engines[engine_key]=CalibratedGenerator(counts) if engine_key[0]=='cpu' else GPUGenerator(counts,pooled=pooled)
            blocks={t:engines[engine_key].generate(lfc[i],rng=np.random.default_rng(stable_seed(config.get('seed',0),held,t))) for i,t in enumerate(targets)}
            pred=assemble_prediction(blocks,genes,context=held);pred.obs_names=['prediction_'+held+'_'+str(i) for i in range(len(pred))];pred.write_h5ad(prediction)
            np.savez(root/'effects.npz',targets=np.asarray(targets),genes=genes,lfc=lfc)
            complete(root/'prediction.complete.json',predid,[prediction,root/'effects.npz']);del blocks,pred,predictor;gc.collect()
        bridge_controls(prediction,fixture/'evaluation.h5ad',root/'scoring_prediction.h5ad')
        run_pred(root/'scoring_prediction.h5ad',fixture/'evaluation.h5ad',root/'score',cache_real=cache,write_degenes=True)
        score=scale_scores(root/'score',bundle,root/'scaled.csv')
        result=dict(held=held,config=config,**score,**de_diagnostics(root/'score'),seconds=time.time()-start,directory=str(root))
        atomic_json(root/'result.json',result);complete(root/'complete.json',identity,[root/'result.json',root/'scaled.csv',prediction])
        results.append(result);atomic_json(ROOT/(held+'_results.json'),results)
        print('RESULT '+json.dumps(result),flush=True)
    return results

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--fixture',required=True);p.add_argument('--configs',required=True);p.add_argument('--evaluation');a=p.parse_args()
    run(a.fixture,json.loads(Path(a.configs).read_text()),a.evaluation)
