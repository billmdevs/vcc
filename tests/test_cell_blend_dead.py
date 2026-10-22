"""DH1 (10-22): incumbent-silent targets get their fused direction instead of a zero per-cell head."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from cell_blend_effects import blend, fill_dead_rows  # noqa: E402


def test_dead_rows_get_masked_scaled_fused_and_live_rows_are_untouched():
    rng = np.random.default_rng(0)
    lfc = rng.normal(size=(5, 40))
    lfc[1] = 0.0                                   # incumbent silent on target 1
    lfc[3] = 0.0                                   # and on target 3, whose fused row is empty too
    fused = rng.normal(size=(5, 40))
    fused[3] = 0.0
    cpm = np.where(np.arange(40) % 4 == 0, 0.1, 10.0)   # every 4th gene below 0.5 CPM in the context
    cell = blend(lfc, fused, 0.75)
    assert np.all(cell[1] == 0) and np.all(cell[3] == 0)    # the shipped behaviour: zero heads
    out, filled = fill_dead_rows(cell, lfc, fused, cpm)
    assert list(filled) == [1]
    live = [0, 2, 4]
    assert np.array_equal(out[live], cell[live])
    assert np.all(out[3] == 0)
    assert np.all(out[1][cpm < 0.5] == 0)
    np.testing.assert_allclose(np.linalg.norm(out[1]), np.median(np.linalg.norm(cell[live], axis=1)))
    cos = out[1] @ np.where(cpm >= 0.5, fused[1], 0.0) / (np.linalg.norm(out[1]) * np.linalg.norm(np.where(cpm >= 0.5, fused[1], 0.0)))
    assert cos > 0.999
