"""10-31: the resampling-compliance check (Arc 10-26: no unmodified control cell may be submitted) must find exact and
CPM-level copies of control rows, and must not flag rows that differ."""
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import check_no_control_copies as cc  # noqa: E402


def _controls():
    rng = np.random.default_rng(0)
    return sp.csr_matrix(rng.poisson(0.5, size=(20, 50)).astype(np.float64))


def test_exact_copy_is_found_and_changed_rows_are_not():
    ctrl = _controls()
    exact = set(cc.row_keys(ctrl))
    pred = sp.vstack([ctrl[3], ctrl[7] * 1.0001, ctrl[11] + sp.csr_matrix(np.eye(1, 50, 4))]).tocsr()
    hits = [k in exact for k in cc.row_keys(pred)]
    assert hits == [True, False, False]


def test_rescaled_copy_is_found_at_cpm_level_only():
    ctrl = _controls()
    exact, near = set(cc.row_keys(ctrl)), set(cc.row_keys(ctrl, scale_cpm=True))
    pred = sp.csr_matrix(ctrl[5] * 2.0)
    assert cc.row_keys(pred)[0] not in exact
    assert cc.row_keys(pred, scale_cpm=True)[0] in near


def test_explicit_zeros_do_not_hide_a_copy():
    ctrl = _controls()
    row = ctrl[9].tocoo()
    data = np.append(row.data, 0.0)                     # same counts plus a stored zero
    cols = np.append(row.col, [c for c in range(50) if c not in set(row.col)][0])
    pred = sp.csr_matrix((data, (np.zeros(len(data), int), cols)), shape=(1, 50))
    assert cc.row_keys(pred)[0] in set(cc.row_keys(ctrl))
