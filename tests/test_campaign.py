import csv
import json
import os
import subprocess
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import polars as pl
import pytest
import scipy.sparse as sp
from vcc26.provenance import stable_seed, file_identity, complete, cache_valid
from vcc26.evalx.fixtures import split_rows
from vcc26.evalx.tierA import parse_scaled, SHORT
from vcc26.backbone.library import TransferLibrary, assert_held_out
from vcc26.engine.calibrated import CalibratedGenerator
from vcc26.engine.generate import generate_cells


def test_seed_process_and_target_order_independence():
    script = "from vcc26.provenance import stable_seed; print(stable_seed(7,'A','TP53'))"
    seeds = [subprocess.check_output([sys.executable, '-c', script], env={**os.environ,'PYTHONHASHSEED':str(s)}).strip() for s in [1,2]]
    assert seeds[0] == seeds[1] == str(stable_seed(7,'A','TP53')).encode()
    controls = sp.csr_matrix(np.random.default_rng(0).poisson(3, (100, 8)))
    def draw(order):
        return {t: generate_cells(controls,np.full(8,.3),n_cells=10,rng=np.random.default_rng(stable_seed(7,'A',t))) for t in order}
    first, second = draw(['TP53','MYC']), draw(['MYC','TP53'])
    assert all((first[t] != second[t]).nnz == 0 for t in first)
    assert (first['TP53'] != first['MYC']).nnz > 0


def test_cache_rejects_changed_inputs_corruption_and_partial(tmp_path):
    source = tmp_path/'source'; source.write_text('one')
    output = tmp_path/'output'; output.write_text('prediction')
    marker = tmp_path/'done.json'
    identity = {'source': file_identity(source), 'shrink': .7}
    assert not cache_valid(marker, identity)
    complete(marker, identity, [output])
    assert cache_valid(marker, identity)
    assert not cache_valid(marker, {**identity,'shrink': .9})
    source.write_text('two')
    assert not cache_valid(marker, {**identity,'source':file_identity(source)})
    output.write_text('corruption')
    assert not cache_valid(marker, identity)


def test_entire_batches_and_eval_perturbations_are_disjoint():
    obs = pd.DataFrame({'target_gene':['non-targeting','TP53']*8,
                        'batch': np.repeat(['a','b','c','d'],4)},index=[f'cell{i}' for i in range(16)])
    visible,evaluate,meta=split_rows(obs,seed=11)
    assert not set(visible)&set(evaluate)
    assert not set(obs.iloc[visible].batch)&set(obs.iloc[evaluate].batch)
    assert (obs.iloc[visible].target_gene=='non-targeting').all()
    assert set(obs.iloc[evaluate].target_gene)=={'non-targeting','TP53'}
    assert meta['mode']=='held_out_batch'


def test_cell_fallback_and_duplicate_id_rejection():
    obs=pd.DataFrame({'target_gene':['non-targeting']*8+['TP53']*4})
    vis,ev,meta=split_rows(obs)
    assert not set(vis)&set(ev)
    assert meta['mode']=='disjoint_control_cells'
    obs.index=['duplicate']*len(obs)
    with pytest.raises(ValueError,match='unique'):split_rows(obs)


def test_source_gate_preserves_nonsignificant_effect_and_missingness(tmp_path):
    pl.DataFrame({'target':['T','T','T'],'gene':['a','b','c'],
                  'log2_fold_change':[.5,.4,float('nan')],'sig':[True,False,False]}).write_parquet(tmp_path/'replogle_k562_gwps.de.parquet')
    lib=TransferLibrary(['replogle_k562_gwps'],['T'],tmp_path,held_out='H1')
    genes=np.array(['b','missing','a','c']);cpm=np.ones(4)*10
    sig=lib.predict('T',genes,cpm,require_significance=True,max_genes=0,shrink=1)
    full=lib.predict('T',genes,cpm,require_significance=False,max_genes=0,shrink=1)
    np.testing.assert_allclose(sig,[0,0,.5,0]);np.testing.assert_allclose(full,[.4,0,.5,0])
    with pytest.raises(ValueError,match='Held-out'):assert_held_out(['replogle_k562_essential'],'K562')


def test_scoring_requires_every_metric_and_correct_average(tmp_path):
    p=tmp_path/'score.csv'
    def write(missing=False,wrong=False):
        with p.open('w') as f:
            w=csv.writer(f);w.writerow(['metric','from_replicate'])
            for i,key in enumerate(SHORT):
                if not missing or i!=0:w.writerow([key,.2])
            w.writerow(['avg_score',.5 if wrong else .2])
    write();assert parse_scaled(p)['overall']==.2
    write(missing=True)
    with pytest.raises(ValueError,match='Incomplete'):parse_scaled(p)
    write(wrong=True)
    with pytest.raises(ValueError,match='mean'):parse_scaled(p)


def test_calibrated_generator_zero_activation_depth_and_effect_direction():
    rng=np.random.default_rng(42)
    controls=sp.csr_matrix(rng.poisson([.15,10,20,5,0],(2000,5)))
    engine=CalibratedGenerator(controls)
    effects=np.array([1.,-.5,0.,0.,0.])
    a=engine.generate(effects,n_cells=1500,rng=np.random.default_rng(5))
    b=engine.generate(effects,n_cells=1500,rng=np.random.default_rng(5))
    assert (a!=b).nnz==0
    assert a[:,0].nnz>0 and a[:,4].nnz==0
    assert (a.data>=0).all() and np.equal(a.data,np.floor(a.data)).all()
    assert np.max(a.sum(axis=1))<=1_000_000
    observed=np.asarray(a.multiply(1/np.asarray(a.sum(axis=1)).ravel()[:,None]).mean(axis=0)).ravel()
    expected=engine.proportions*np.exp2(effects);expected/=expected.sum()
    np.testing.assert_allclose(observed[:4],expected[:4],atol=.012,rtol=.15)
    assert observed[1]/observed[2] < engine.proportions[1]/engine.proportions[2]


def test_scorer_log_survives_atomic_output_replacement(tmp_path, monkeypatch):
    import vcc26.evalx.tierA as tier
    out=tmp_path/'bundle';out.mkdir()
    def fake_run(args, **kwargs):
        out.rename(tmp_path/'old_bundle')
        out.mkdir()
        kwargs['stdout'].write('completed successfully\n')
        return subprocess.CompletedProcess(args,0)
    monkeypatch.setattr(tier.subprocess,'run',fake_run)
    result=tier._run(['prep-real-bundle','-o',str(out)])
    assert result.returncode==0 and 'completed successfully' in result.stdout


def test_orion_vectorized_sparse_axis_and_count_validation():
    from vcc26.signatures.orion_resumable import frame_to_csr
    frame=pl.DataFrame({'gene_token_id':[[2,0],[1]],'gene_expression':[[5.,3.],[2.]]})
    matrix=frame_to_csr(frame,np.array([1,2,0],dtype=np.int32),3)
    np.testing.assert_array_equal(matrix.toarray(),[[5,3,0],[0,0,2]])
    invalid=pl.DataFrame({'gene_token_id':[[0]],'gene_expression':[[.5]]})
    with pytest.raises(ValueError,match='integer'):frame_to_csr(invalid,np.array([0]),1)


def test_de_diagnostics_accepts_official_feature_schema_and_excludes_target(tmp_path):
    from vcc26.evalx.campaign import de_diagnostics
    for side in ['pred','real']:
        pl.DataFrame({'target':['T','T','T'],'feature':['T','a','b'],
                      'p_adj':[.001,.02,.8]}).write_parquet(tmp_path/f'de_{side}.parquet')
    result=de_diagnostics(tmp_path)
    assert result['median_pred_n_sig']==1 and result['median_real_n_sig']==1


def test_submission_context_aligns_gene_values_not_just_names(tmp_path, monkeypatch):
    import anndata as ad
    import vcc26.submit.build as build
    obs=pd.DataFrame({'context':['A']*8,'target_gene':['non-targeting']*8},index=[f'c{i}' for i in range(8)])
    ctrl=ad.AnnData(sp.csr_matrix(np.tile([7,3],(8,1))),obs=obs)
    ctrl.var_names=['g2','g1'];ctrl.write_h5ad(tmp_path/'context_A.h5ad')
    monkeypatch.setattr(build,'CHALLENGE',tmp_path)
    class Library:
        def predict(self,*args,**kwargs):return np.zeros(2)
    pred=build.build_context('A',['T'],np.array(['g1','g2']),corpora=[],mode='zero',n_cells=4,library=Library())
    np.testing.assert_array_equal(pred.X.toarray(),np.tile([3,7],(4,1)))
    assert list(pred.var_names)==['g1','g2']


def test_disk_assembly_preserves_sparse_cells_and_axis(tmp_path):
    import anndata as ad
    from anndata.experimental import concat_on_disk
    files=[]
    for context in ['A','B']:
        obs=pd.DataFrame({'context':[context]*2,'target_gene':['T']*2},index=[context+str(i) for i in range(2)])
        a=ad.AnnData(sp.csr_matrix([[1,0],[0,2]],dtype=np.float32),obs=obs)
        a.var_names=['z','a'];p=tmp_path/(context+'.h5ad');a.write_h5ad(p);files.append(str(p))
    out=tmp_path/'joined.h5ad';concat_on_disk(files,str(out),join='inner',merge='same',max_loaded_elems=4)
    a=ad.read_h5ad(out)
    assert list(a.var_names)==['z','a'] and a.shape==(4,2) and a.X.nnz==4
    assert a.obs.context.tolist()==['A','A','B','B']


def test_orion_quotas_are_exact_and_never_duplicate_cells():
    from vcc26.evalx.orion_fixture import quotas
    files=['a','b','c'];counts={'a':10,'b':0,'c':40}
    q=quotas(files,counts,37,123)
    assert sum(q.values())==37 and all(0<=q[f]<=counts[f] for f in files)
    assert q==quotas(files,counts,37,123)
    assert sum(quotas(files,counts,100,123).values())==50
