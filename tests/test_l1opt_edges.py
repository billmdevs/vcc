"""percell_finish.l1opt's `edge_mask` (10-23): decile edges over a sub-population of the non-zero entries."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from percell_finish import l1opt  # noqa: E402


def _cal(nb=10):
    rng = np.random.default_rng(0)
    qtab = np.sort(rng.uniform(0.05, 1.5, size=(nb, 101)), axis=1)
    return {'acc': np.linspace(0.51, 0.70, nb), 'eedges': np.linspace(-1, 4, nb + 1), 'qtab': qtab, 'nbins': np.array(nb)}


def _head(rng, rows=40, genes=200, support=120):
    c = np.zeros((rows, genes))
    c[:, :support] = rng.normal(size=(rows, support))
    return c


def test_no_mask_and_full_mask_reproduce_default():
    rng = np.random.default_rng(1)
    c, cal = _head(rng), _cal()
    ex = rng.uniform(-1, 4, size=c.shape[1])
    tested = ex > 0.7
    base, s0 = l1opt(c, ex, cal, kappa=1.15, tested=tested)
    full, s1 = l1opt(c, ex, cal, kappa=1.15, tested=tested, edge_mask=np.ones(c.shape, bool))
    assert np.array_equal(base, full) and np.array_equal(s0, s1)


def test_dense_fill_restricted_to_support_reproduces_sparse_sizes():
    """A tiny fill on every zero entry lowers the edges; restricting them to the original support undoes it."""
    rng = np.random.default_rng(2)
    c, cal = _head(rng), _cal()
    ex = rng.uniform(-1, 4, size=c.shape[1])
    tested = np.ones(c.shape[1], bool)
    sparse, _ = l1opt(c, ex, cal, kappa=1.15, tested=tested)
    support = c != 0
    dense = np.where(support, c, 1e-3 * rng.normal(size=c.shape))
    shifted, _ = l1opt(dense, ex, cal, kappa=1.15, tested=tested)
    fixed, _ = l1opt(dense, ex, cal, kappa=1.15, tested=tested, edge_mask=support)
    assert np.abs(shifted[support]).mean() > np.abs(sparse[support]).mean()      # edges fell, sizes rose
    assert np.allclose(fixed[support], sparse[support])                         # restricted edges: as before
    assert (fixed[~support] != 0).all()                                         # fills still get a size
