import numpy as np
import polars as pl
import pytest
from vcc26 import hybrid


def predictor(monkeypatch, unique_scale=1):
    class Library:
        def __init__(self,*args,**kwargs):
            self.by_target={'T':pl.DataFrame({'gene':['A','B'],'lfc':[2.,1.]})}
    monkeypatch.setattr(hybrid,'TransferLibrary',Library)
    p=hybrid.HybridPredictor.__new__(hybrid.HybridPredictor)
    p.config={'mix':.25,'scale':1.,'unique_tcell_scale':unique_scale}
    p.held_out=None;p.genes=np.array(['A','B','C']);p.index={g:i for i,g in enumerate(p.genes)}
    p.references=[{'targets':np.array(['T']),'genes':np.array(['A','C']),
                   'lfc':np.array([[4.,-4.]]),'se':np.ones((1,2))}]
    return p


def test_new_source_weight_does_not_treat_missing_evidence_as_zero(monkeypatch):
    p=predictor(monkeypatch)
    np.testing.assert_allclose(p.predict(['T'],np.ones(3)/3),[[2.5,1.,-4.]])


def test_unique_source_prior_changes_only_unshared_effects(monkeypatch):
    p=predictor(monkeypatch,.25)
    np.testing.assert_allclose(p.predict(['T'],np.ones(3)/3),[[2.5,1.,-1.]])


def test_invalid_unique_source_prior_rejected(monkeypatch):
    with pytest.raises(ValueError,match='unique_tcell_scale'):
        predictor(monkeypatch,-1).predict(['T'],np.ones(3)/3)


def test_tcell_holdout_cannot_read_tcell_effects():
    with pytest.raises(ValueError,match='held-out T-cell'):
        hybrid.HybridPredictor({'mix':.25},held_out='tcell_rest')
