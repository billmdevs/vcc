import numpy as np
from vcc26.atlas import realize
from vcc26.spectral import inverse_effect,masked_mean
from vcc26.bench import pds
from cell_eval2.metrics.discrimination import discrimination_score


def test_inverse_preserves_a_valid_composition_and_unexpressed_genes():
    p=np.array([.5,.3,.2,0.])
    lfc=np.array([[.5,-.4,.2,0.],[-.7,.2,.5,0.]])
    delta=realize(p,lfc)
    reconstructed=inverse_effect(p,delta)
    np.testing.assert_allclose(realize(p,reconstructed),delta,atol=1e-10)
    assert np.all(reconstructed[:,3]==0)


def test_missing_gene_and_missing_target_do_not_dilute_measured_evidence():
    a=np.array([[2.,0.],[7.,0.]])
    b=np.array([[8.,6.],[9.,8.]])
    result=masked_mean([a,b],[np.array([True,False]),np.array([True,True])],
                       [np.array([True,False]),np.array([True,True])])
    np.testing.assert_allclose(result,[[5.,6.],[9.,8.]])


def test_pds_matches_official_midrank_and_panel_exclusion():
    rng=np.random.default_rng(11)
    genes=np.array(['T0','T1','T2','T3','T4',*['G'+str(i) for i in range(15)]])
    labels=np.array(['non-targeting','T0','T1','T2','T3','T4'])
    real=rng.normal(size=(5,20));pred=real+rng.normal(size=(5,20))
    pred[1]=0;pred[2]=pred[3]
    rb=(labels,np.vstack([np.zeros(20),real]));pb=(labels,np.vstack([np.zeros(20),pred]))
    official=discrimination_score(pred_bulk=pb,real_bulk=rb,genes=genes,control='non-targeting',
        distance='cosine',rank_denominator='n-1',tie_policy='midrank',exclusion_scope='panel',control_source='real')
    assert abs(pds(pred,real,np.isin(genes,labels[1:]))-np.mean(list(official.values())))<1e-12
