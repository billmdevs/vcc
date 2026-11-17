"""Fixture harness source weights (10-24): base vs production-parity BREADTH, with each context's leak-free drop set."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import de_calibration_experiment as dc  # noqa: E402
from cell_blend_effects import WEIGHTS  # noqa: E402


def test_default_is_the_eight_base_sources():
    spec = dict(boosts={}, drop=set())
    assert dc.source_weights(spec) == dict(WEIGHTS)


def test_breadth_adds_f23a_extras_then_drops_holdouts():
    if not dc.F23A_PIPELINE.exists():
        return
    hepg2 = dc.CONTEXTS['HEPG2']
    w = dc.source_weights(hepg2, breadth=True)
    assert 'whitehead_h1' in w and w['vcc2025_h1_full'] == 2.0 and 'telohaec_schnitzler' in w
    assert 'nadig_hepg2' not in w and 'nadig_jurkat' not in w            # HepG2's leak-free holdout
    h1 = dc.CONTEXTS['H1']
    w1 = dc.source_weights(h1, breadth=True)
    assert 'vcc2025_h1_full' not in w1 and w1['whitehead_h1'] == 4.0     # dropped screen; the context boost wins
