"""VM1 (10-22): the entry model mixed into the per-cell head keeps row norms and leaves empty rows alone."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from cell_blend_effects import mix_model  # noqa: E402


def test_mix_keeps_norms_and_skips_empty_rows():
    rng = np.random.default_rng(0)
    cell = rng.normal(size=(4, 50))
    cell[2] = 0.0                                   # a silent head row
    pred = rng.normal(size=(4, 50))
    pred[3] = 0.0                                   # a target the model does not cover
    out, rows = mix_model(cell, pred, 0.3)
    assert list(rows) == [0, 1]
    assert np.allclose(np.linalg.norm(out[:2], axis=1), np.linalg.norm(cell[:2], axis=1))
    assert np.array_equal(out[2], cell[2]) and np.array_equal(out[3], cell[3])


def test_mix_direction():
    cell = np.array([[1.0, 0.0, 0.0]])
    pred = np.array([[0.0, 2.0, 0.0]])
    out, _ = mix_model(cell, pred, 0.3)
    expect = np.array([0.7, 0.3, 0.0]) / np.linalg.norm([0.7, 0.3, 0.0])
    assert np.allclose(out[0], expect)
    same, _ = mix_model(cell, pred, 0.0)
    assert np.allclose(same, cell)


def test_mask_support_keeps_the_head_support():
    rng = np.random.default_rng(1)
    cell = rng.normal(size=(3, 40))
    cell[:, 25:] = 0.0                              # genes outside the incumbent's support
    pred = rng.normal(size=(3, 40))                 # dense model prediction
    out, rows = mix_model(cell, pred, 0.3, mask_support=True)
    assert list(rows) == [0, 1, 2]
    assert np.array_equal(out != 0, cell != 0)
    assert np.allclose(np.linalg.norm(out, axis=1), np.linalg.norm(cell, axis=1))
    loose, _ = mix_model(cell, pred, 0.3)           # unmasked: the dense prediction adds support
    assert (loose[:, 25:] != 0).all()
