"""`fuse(expr_gamma=...)`: a source that does not express a gene stops diluting one that does; gamma 0 is unchanged."""
import numpy as np

from vcc26.pooled_fusion import Source, fuse


def _source(name, d, control):
    n, g = d.shape
    return Source(name, np.array([f'T{i}' for i in range(n)]), np.arange(n), d.astype(np.float32), d.astype(np.float32),
                  d.astype(np.float32), np.ones(g, bool), control, np.zeros(g))


def test_silent_source_does_not_dilute():
    g = 4
    seen = np.full(g, 1e-3)                       # 50 in TS units: slope ~0.98
    silent = np.array([1e-3, 1e-3, 1e-3, 1e-9])   # the last gene is silent in source b
    a = _source('a', np.array([[0.5, 0.5, 0.5, 0.5]]), seen)
    b = _source('b', np.array([[0.5, 0.5, 0.5, 0.0]]), silent)
    w = {'a': 1.0, 'b': 1.0}
    plain, _ = fuse([a, b], w, 1, g)
    expr, _ = fuse([a, b], w, 1, g, expr_gamma=1.0)
    assert np.isclose(plain[0, 3], 0.25)          # diluted by the silent source
    assert expr[0, 3] > 0.49                      # the silent source carries ~no weight there
    np.testing.assert_allclose(expr[0, :3], plain[0, :3], rtol=1e-6)


def test_gamma_zero_is_the_original_fusion():
    rng = np.random.default_rng(0)
    a = _source('a', rng.standard_normal((3, 5)), np.full(5, 2e-4))
    b = _source('b', rng.standard_normal((3, 5)), np.full(5, 5e-5))
    w = {'a': 2.0, 'b': 1.0}
    np.testing.assert_array_equal(fuse([a, b], w, 3, 5)[0], fuse([a, b], w, 3, 5, expr_gamma=0.0)[0])


def test_knockdown_weighting_downweights_a_failed_knockdown():
    g = 3
    ctrl = np.full(g, 1e-3)
    a = _source('a', np.array([[1.0, 1.0, 1.0], [1.0, 1.0, 1.0]]), ctrl)
    b = _source('b', np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]), ctrl)
    a.ontarget = np.array([-3.0, -3.0])              # strong knockdown on both targets
    b.ontarget = np.array([-0.2, -3.0])              # failed on target 0, strong on target 1
    w = {'a': 1.0, 'b': 1.0}
    plain, _ = fuse([a, b], w, 2, g)
    kd, _ = fuse([a, b], w, 2, g, kd_scale=1.5)
    np.testing.assert_allclose(plain, 0.5)
    assert kd[0, 0] > 0.9                            # target 0: b's failed knockdown barely counts
    np.testing.assert_allclose(kd[1], 0.5)           # target 1: both strong, unchanged
