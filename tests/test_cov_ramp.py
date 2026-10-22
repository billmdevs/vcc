"""CX2 (10-22): the per-target coverage ramp for the pooled entry-model mixes."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from blend_bulk_abc import cov_ramp  # noqa: E402


def test_ramp_k3():
    assert np.allclose(cov_ramp([0, 1, 2, 3, 4, 7], 3), [0, 0, 1 / 3, 2 / 3, 1, 1])


def test_ramp_off():
    assert np.array_equal(cov_ramp([0, 1, 5], 0), np.ones(3))
