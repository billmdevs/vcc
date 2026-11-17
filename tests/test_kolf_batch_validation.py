"""Prevent batch-only retrieval from qualifying as target discrimination."""
import importlib.util
from pathlib import Path
import numpy as np

spec = importlib.util.spec_from_file_location('kolf_full_denoise', Path(__file__).parents[1] / 'scripts/research/kolf_full_denoise.py')
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def test_batch_identity_cannot_pass_within_batch_retrieval():
    batches = np.repeat([0, 1], 20)
    prediction = np.zeros((40, 3))
    prediction[:, 0] = np.where(batches == 0, -10, 10)
    truth = prediction.copy()
    truth[:, 1] = np.tile(np.linspace(-1, 1, 20), 2)
    result = module.metrics(prediction, truth, np.array(['G1', 'G2', 'G3']), np.array([f'T{i}' for i in range(40)]), batches)
    assert result['pds'] > .7  # A pooled metric rewards library identity.
    np.testing.assert_allclose(result['within_batch_pds'], .5, atol=1e-12)
    for value in result['by_batch'].values():
        np.testing.assert_allclose(value['pds'], .5, atol=1e-12)
