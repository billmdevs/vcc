import numpy as np

from vcc26.atlas import profile, realize
from vcc26.bench import mse_ratio, optimal_scale, pds


def test_pds_reference_points():
    rng = np.random.default_rng(0)
    real = rng.normal(size=(20, 50))
    exclude = np.zeros(50, bool)
    exclude[:5] = True
    assert pds(real, real, exclude) == 1.0
    # Zero effects tie everywhere; one shared profile ranks as a permutation. Both are exactly 0.5.
    assert abs(pds(np.zeros_like(real), real, exclude) - 0.5) < 1e-12
    assert abs(pds(np.tile(real[0], (20, 1)), real, exclude) - 0.5) < 1e-12


def test_pds_ignores_excluded_genes():
    rng = np.random.default_rng(1)
    real = rng.normal(size=(10, 30))
    exclude = np.zeros(30, bool)
    exclude[:10] = True
    pred = np.zeros_like(real)
    pred[:, :10] = real[:, :10]  # signal only in excluded genes carries no information
    assert abs(pds(pred, real, exclude) - 0.5) < 1e-12


def test_mse_ratio_reference_points():
    rng = np.random.default_rng(2)
    truth = rng.normal(size=(30, 40))
    noisy = truth + rng.normal(scale=0.1, size=truth.shape)
    variance = np.full(truth.shape, 0.01)
    own = np.full(30, -1)
    assert abs(mse_ratio(np.zeros_like(truth), noisy, variance, own) - 1.0) < 1e-12
    assert mse_ratio(truth, noisy, variance, own) < 0.05
    alpha, error = optimal_scale(0.5 * truth, noisy, variance, own)
    assert abs(alpha - 2.0) < 0.1 and error < 0.05


def test_mse_ratio_excludes_own_gene():
    real = np.array([[5.0, 1.0], [1.0, 5.0]])
    pred = np.array([[0.0, 1.0], [1.0, 0.0]])
    own = np.array([0, 1])
    assert mse_ratio(pred, real, np.zeros_like(real), own) == 0.0


def test_profile_and_realize():
    p = np.array([0.5, 0.3, 0.2])
    assert np.allclose(realize(p, np.zeros((2, 3))), 0.0)
    counts = np.array([[10.0, 30.0, 60.0]])
    assert np.allclose(profile(counts), np.log1p(5e4 * np.array([[0.1, 0.3, 0.6]])))
