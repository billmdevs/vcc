"""10-24: tie-robust row-norm rank (default off) -- near-equal norms share an average rank; others are unchanged."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import w2_sign_confidence as w2  # noqa: E402


def test_default_is_production_rank():
    assert w2.TNORM_TIE_RTOL == 0.0


def test_distinct_values_match_argsort_rank():
    x = np.array([3.0, 1.0, 2.0, 5.0, 4.0])
    assert np.array_equal(w2.tie_robust_rank(x, 1e-9), np.argsort(np.argsort(x)).astype(float))


def test_near_ties_share_average_rank_and_resist_noise():
    base = np.array([10.0, 19.6542, 19.6542, 19.6542, 30.0, 5.0])
    a = base + np.array([0, 5e-8, -3e-8, 1e-8, 0, 0])
    b = base + np.array([0, -4e-8, 6e-8, -2e-8, 0, 0])
    ra, rb = w2.tie_robust_rank(a, 1e-6), w2.tie_robust_rank(b, 1e-6)
    assert np.array_equal(ra, rb)
    assert np.allclose(ra[[1, 2, 3]], 3.0)            # ranks 2, 3, 4 averaged
    assert not np.array_equal(np.argsort(np.argsort(a)), np.argsort(np.argsort(b)))   # production order flips
