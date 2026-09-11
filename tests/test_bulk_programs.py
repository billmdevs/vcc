import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from vcc26.deep.bulk_programs import (
    BULK_DEPTH, BulkProgramLibrary, _screen_deltas, delta_to_proportions, fit, lfc_to_delta,
)
from vcc26.provenance import complete, file_identity


def test_full_background_normalization_and_inverse():
    p = np.array([0.1, 0.2, 0.7, 0.0])
    lfc = np.array([1.0, 0.0, 0.0, 0.0])
    expected = p * 2 ** lfc
    expected /= expected.sum()
    delta = lfc_to_delta(lfc, p)
    np.testing.assert_allclose(delta, np.log1p(BULK_DEPTH * expected) - np.log1p(BULK_DEPTH * p))
    assert delta[2] < 0  # The unmeasured majority contributes to the denominator.
    np.testing.assert_allclose(delta_to_proportions(delta, p), expected)


def test_source_cis_is_removed_before_normalization_and_missing_is_masked():
    genes = np.array(['T', 'G', 'background'])
    p = np.array([0.2, 0.3, 0.5])
    first = _screen_deltas(np.array([[3.0, 1.0], [1.0, np.nan]]), np.array(['T', 'other']),
                           genes[:2], genes, p, np.array([0, 1]))
    second = _screen_deltas(np.array([[-3.0, 1.0], [1.0, np.nan]]), np.array(['T', 'other']),
                            genes[:2], genes, p, np.array([0, 1]))
    np.testing.assert_allclose(first, second, equal_nan=True)
    assert np.isnan(first[0, 0]) and np.isnan(first[1, 1])
    np.testing.assert_allclose(first[0, 1], lfc_to_delta(np.array([0.0, 1.0, 0.0]), p)[1], rtol=1e-6)


def test_nonnegative_inverse_retains_technical_zeros():
    p = np.array([0.2, 0.8, 0.0])
    q = delta_to_proportions(np.array([-100.0, 0.0, 100.0]), p)
    np.testing.assert_array_equal(q, [0.0, 1.0, 0.0])
    with pytest.raises(ValueError, match='positive mass'):
        delta_to_proportions(np.full(3, -100.0), p)


def inputs(tmp_path, context='H1', perturbed=False):
    controls = tmp_path / 'visible.h5ad'
    obs = pd.DataFrame({'target_gene': ['T' if perturbed else 'non-targeting'] * 3,
                        'context': [context] * 3}, index=['c1', 'c2', 'c3'])
    a = ad.AnnData(sp.csr_matrix([[2, 6, 12, 0], [8, 8, 24, 0], [4, 9, 7, 0]]), obs=obs)
    a.var_names = ['T', 'G', 'background', 'zero']
    a.write_h5ad(controls)
    source = tmp_path / 'replogle_k562_gwps.de.parquet'
    source.write_bytes(b'synthetic source identity')
    root = tmp_path / 'matrices' / 'replogle_k562_gwps-synthetic'
    root.mkdir(parents=True)
    np.save(root / 'lfc.npy', np.array([[-2., 1.], [.2, .6], [-.8, -.3], [1., -.4]], dtype=np.float32))
    np.savez(root / 'axes.npz', genes=np.array(['T', 'G']), targets=np.array(['T', 'U', 'V', 'W']))
    complete(root / 'complete.json', {'source': file_identity(source), 'code': 'synthetic'},
             [root / 'lfc.npy', root / 'axes.npz'])
    return controls


class Base:
    def predict(self, *args, **kwargs):
        return np.array([-1.5, 0.7, 0.0, 0.0])


def test_tiny_fit_binding_identity_and_residual_identity(tmp_path):
    controls = inputs(tmp_path)
    root = fit(controls, ['replogle_k562_gwps'], tmp_path, rank=1, sig_dir=tmp_path, device='cpu')
    before = file_identity(root / 'model.npz')
    assert fit(controls, ['replogle_k562_gwps'], tmp_path, rank=1, sig_dir=tmp_path, device='cpu') == root
    assert file_identity(root / 'model.npz') == before
    model = BulkProgramLibrary(Base(), root, rank=1, residual=1.0)
    result = model.predict('T', model.genes, model.mean_cpm, shrink=1.0)
    expected = model.proportions * np.exp2(Base().predict())
    expected /= expected.sum()
    observed = model.proportions * np.exp2(result)
    observed /= observed.sum()
    np.testing.assert_allclose(observed, expected, atol=1e-12)
    assert result[-1] == 0
    meta = json.loads((root / 'metadata.json').read_text())
    assert meta['context'] == 'H1' and meta['corpus_contexts'] == {'replogle_k562_gwps': 'K562'}
    with pytest.raises(ValueError, match='gene axis'):
        model.predict('T', model.genes[::-1], model.mean_cpm, shrink=1.0)
    with pytest.raises(ValueError, match='Prediction controls'):
        model.predict('T', model.genes, model.mean_cpm * 1.1, shrink=1.0)
    changed = ad.read_h5ad(controls)
    changed.X[0, 0] += 1
    changed.write_h5ad(controls)
    with pytest.raises(ValueError, match='context binding'):
        BulkProgramLibrary(Base(), root, rank=1)


def test_fit_rejects_perturbed_controls_and_held_out_context(tmp_path):
    perturbed = tmp_path / 'perturbed'; perturbed.mkdir()
    controls = inputs(perturbed, perturbed=True)
    with pytest.raises(ValueError, match='non-targeting'):
        fit(controls, ['replogle_k562_gwps'], perturbed, rank=1, sig_dir=perturbed, device='cpu')
    leaked = tmp_path / 'leaked'; leaked.mkdir()
    controls = inputs(leaked, context='K562')
    with pytest.raises(ValueError, match='Held-out'):
        fit(controls, ['replogle_k562_gwps'], leaked, rank=1, sig_dir=leaked, device='cpu')
