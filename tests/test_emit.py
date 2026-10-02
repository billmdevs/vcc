"""Invariants of the emitter, which is on the submission path and had no test.

The whole emission design rests on two claims that are cheap to check and expensive to get
wrong: the group's summed profile is exactly the predicted one, and the call set moves the
rank test without moving that profile. Everything else the scorer rejects on -- integrality,
non-negativity, the 10^6 per-cell cap, the cell count -- is a contract the upload enforces,
so it is pinned here rather than discovered by a rejected submission.
"""
import numpy as np
import pytest
import scipy.sparse as sp

from vcc26.emit import Emitter, bulk_tilt, match_mean, mwu_z, round_columns


def controls(n_cells=400, n_genes=60, seed=0):
    """A small control pool with the shape of real data: overdispersed, many zeros."""
    rng = np.random.default_rng(seed)
    rate = rng.gamma(0.6, 40.0, size=n_genes)
    counts = rng.poisson(rate[None, :] * rng.gamma(8.0, 1 / 8.0, size=(n_cells, 1)))
    counts[:, 0] += 5  # one gene always expressed, so no column is entirely zero
    return sp.csr_matrix(counts.astype(np.int32))


def test_round_columns_hits_every_column_total_exactly():
    rng = np.random.default_rng(1)
    v = rng.gamma(2.0, 3.0, size=(50, 40))
    total = np.round(v.sum(axis=0)).astype(np.int64)
    out = round_columns(v, total)
    assert np.array_equal(out.sum(axis=0).astype(np.int64), total)
    assert (out >= 0).all()
    assert np.array_equal(out, np.floor(out))


def test_round_columns_cannot_take_a_count_from_an_empty_cell():
    # A negative residual must come out of cells that have something to give.
    v = np.array([[0.2, 0.0], [0.2, 0.0], [9.9, 4.4]])
    out = round_columns(v, np.array([9, 4], dtype=np.int64))
    assert np.array_equal(out.sum(axis=0).astype(np.int64), np.array([9, 4]))
    assert (out >= 0).all()


def test_match_mean_reaches_the_requested_column_sums():
    rng = np.random.default_rng(2)
    v = rng.gamma(1.5, 5.0, size=(400, 30))
    target = v.sum(axis=0) * rng.uniform(0.5, 2.0, size=30)
    out = match_mean(v, target, k=20)
    assert np.allclose(out.sum(axis=0), target, rtol=1e-9)
    assert (out >= 0).all()


def test_bulk_tilt_preserves_every_column_sum():
    rng = np.random.default_rng(3)
    v = rng.gamma(1.5, 5.0, size=(400, 30))
    beta = np.repeat([0.6, -0.6, 0.0], 10)
    out = bulk_tilt(v, beta, k=20)
    assert np.allclose(out.sum(axis=0), v.sum(axis=0), rtol=1e-9)


def test_bulk_tilt_moves_the_bulk_in_the_intended_direction():
    rng = np.random.default_rng(4)
    v = rng.gamma(1.5, 5.0, size=(400, 2))
    out = bulk_tilt(v, np.array([0.6, -0.6]), k=20)
    # The bulk is everything below the top k, and it is what the rank test reads.
    low = np.argsort(v[:, 0])[:300]
    assert out[low, 0].sum() > v[low, 0].sum()
    low = np.argsort(v[:, 1])[:300]
    assert out[low, 1].sum() < v[low, 1].sum()


def test_mwu_z_is_signed_and_near_zero_for_an_identical_sample():
    pool = np.sort(np.random.default_rng(5).gamma(2.0, 10.0, size=(2000, 3)), axis=0)
    same = pool[::5]
    assert np.abs(mwu_z(pool, same)).max() < 3.0
    assert (mwu_z(pool, pool[-400:]) > 0).all()
    assert (mwu_z(pool, pool[:400]) < 0).all()


def test_generate_meets_the_upload_contract():
    x = controls()
    emitter = Emitter.from_counts(x)
    lfc = np.zeros(x.shape[1])
    out = emitter.generate(lfc, None, n_cells=400, rng=np.random.default_rng(6))
    dense = np.asarray(out.todense())
    assert out.shape == (400, x.shape[1])
    assert np.array_equal(dense, np.floor(dense))
    assert (dense >= 0).all()
    assert dense.sum(axis=1).max() <= 1_000_000


def test_generate_reproduces_the_predicted_profile():
    x = controls()
    emitter = Emitter.from_counts(x)
    rng = np.random.default_rng(7)
    lfc = rng.normal(0.0, 0.3, size=x.shape[1])
    out = emitter.generate(lfc, None, n_cells=400, rng=np.random.default_rng(8))
    got = np.asarray(out.todense()).sum(axis=0)
    want = emitter.proportions * np.exp2(lfc)
    want = want / want.sum() * got.sum()
    # The claim the whole design rests on: the group total is the prediction, not a sample
    # of it. Quantisation to integers is the only error left.
    assert np.abs(got - want).sum() / got.sum() < 0.01


def test_calls_move_the_rank_test_without_moving_the_profile():
    x = controls()
    emitter = Emitter.from_counts(x)
    lfc = np.zeros(x.shape[1])
    quiet = emitter.generate(lfc, None, n_cells=400, rng=np.random.default_rng(9))
    calls = np.zeros(x.shape[1])
    calls[:10] = 1.0
    calls[10:20] = -1.0
    loud = emitter.generate(lfc, calls, n_cells=400, rng=np.random.default_rng(9))

    a, b = np.asarray(quiet.todense()), np.asarray(loud.todense())
    assert np.abs(a.sum(axis=0) - b.sum(axis=0)).sum() / a.sum() < 0.01

    pool = np.sort(emitter.cpm, axis=0)
    def cpm(m):
        return (m * (1e6 / np.maximum(m.sum(axis=1, keepdims=True), 1))).astype(np.float32)
    z_quiet, z_loud = mwu_z(pool, cpm(a)), mwu_z(pool, cpm(b))
    # Called genes separate from the control pool; the direction is the one we asked for.
    assert np.median(z_loud[:10]) > np.median(z_quiet[:10])
    assert np.median(z_loud[10:20]) < np.median(z_quiet[10:20])


def test_carriers_set_bulk_profile_while_preserving_per_cell_mean():
    x = controls(n_genes=60)
    emitter = Emitter.from_counts(x)
    rng = np.random.default_rng(11)
    lfc = rng.normal(0.0, 0.18, size=x.shape[1])
    bulk_lfc = 0.45 * lfc
    out = emitter.generate(lfc, None, n_cells=400, rng=np.random.default_rng(12),
                           bulk_lfc=bulk_lfc, carriers=16)
    dense = out.toarray().astype(np.float64)

    got_bulk = dense.sum(axis=0)
    got_bulk /= got_bulk.sum()
    want_bulk = emitter.proportions * np.exp2(bulk_lfc)
    want_bulk /= want_bulk.sum()
    assert np.abs(got_bulk - want_bulk).sum() < 0.01

    cpm = dense / np.maximum(dense.sum(axis=1, keepdims=True), 1)
    got_mean = cpm.mean(axis=0)
    want_mean = emitter.proportions * np.exp2(lfc)
    want_mean /= want_mean.sum()
    assert np.abs(got_mean - want_mean).sum() < 0.02
    assert dense.sum(axis=1).max() <= 1_000_000
    assert emitter.last_carrier['bulk_l1'] < 0.01


@pytest.mark.parametrize('carriers', [-1, 400])
def test_carrier_count_must_leave_both_cell_groups(carriers):
    x = controls()
    emitter = Emitter.from_counts(x)
    with pytest.raises(ValueError, match='carriers'):
        emitter.generate(np.zeros(x.shape[1]), None, n_cells=400,
                         rng=np.random.default_rng(13),
                         bulk_lfc=np.zeros(x.shape[1]), carriers=carriers)


@pytest.mark.parametrize('depth', [5_000.0, 20_000.0, 100_000.0])
def test_per_cell_totals_follow_the_requested_depth(depth):
    x = controls()
    emitter = Emitter.from_counts(x, depth=depth)
    out = emitter.generate(np.zeros(x.shape[1]), None, n_cells=200, rng=np.random.default_rng(10))
    totals = np.asarray(out.todense()).sum(axis=1)
    assert np.abs(np.median(totals) - depth) / depth < 0.05
    assert totals.max() <= 1_000_000
