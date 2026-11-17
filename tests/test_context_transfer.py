import numpy as np
import pytest
from vcc26.deep.context_transfer import transfer_features
from vcc26.evalx.local_suite import pds_raw,suite
from cell_eval2.metrics.discrimination import discrimination_score


def test_held_context_changes_cannot_change_training_features():
    data={s:{'targets':['A','B'],'mean':np.array([[v,0],[0,v]],np.float32)} for s,v in [('train1',1),('train2',2),('held',100)]}
    kwargs=dict(source_contexts=['train1','train2'],forbidden_contexts=['held'])
    before=transfer_features(data,'train1',['A','B'],**kwargs)[0]
    data['held']['mean'][:]=-10000
    np.testing.assert_array_equal(before,transfer_features(data,'train1',['A','B'],**kwargs)[0])
    np.testing.assert_array_equal(before,[[2,0],[0,2]])
    with pytest.raises(ValueError,match='Held-out'):
        transfer_features(data,'train1',['A'],source_contexts=list(data),forbidden_contexts=['held'])


def test_local_suite_matches_official_panel_exclusion_and_zero_ties():
    rng=np.random.default_rng(4);genes=np.array(['A','B','C','D','G1','G2','G3']);targets=np.array(['A','B','C','D'])
    real=rng.normal(size=(4,7));pred=rng.normal(size=(4,7));pred[0]=0
    labels=np.concatenate([['non-targeting'],targets]);pb=(labels,np.vstack([np.zeros(7),pred]));rb=(labels,np.vstack([np.zeros(7),real]))
    result=discrimination_score(pred_bulk=pb,real_bulk=rb,genes=genes,control='non-targeting',distance='cosine',rank_denominator='n-1',tie_policy='midrank',exclusion_scope='panel',control_source='real')
    assert pds_raw(pred,real,exclude=np.isin(genes,targets))==pytest.approx(np.mean(list(result.values())),abs=1e-12)
    assert pds_raw(np.zeros_like(pred),real,exclude=np.isin(genes,targets))==pytest.approx(.5)
    before=suite(pred,real,real,genes=genes,targets=targets)[0]['pds']
    pred[:,:4]+=10000;real[:,:4]-=5000
    assert suite(pred,real,real,genes=genes,targets=targets)[0]['pds']==pytest.approx(before)
