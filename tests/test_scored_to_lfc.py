"""Invariants of the scored-space to multiplier conversion, the last untested shipped step.

Effects are estimated and combined in scored space, where the held-out benchmarks validated
them, and converted to a log2 multiplier only because that is how the emitter is
parameterised. Two guards ride on that conversion and both were chosen from measurement: a
gate at 1 CPM of the context's own controls, worth +0.013 cosine on the round trip because
99.9% of the converted magnitude otherwise lands on genes the context barely expresses, and
a clip that bounds the multiplier. A silent change to either would corrupt a submission
while every other check still passed.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))

from build_matched_effects import scored_to_lfc  # noqa: E402
from vcc26.atlas import TS, realize  # noqa: E402


def composition(n_genes=2000, seed=0):
    """A control composition with a realistic dynamic range, normalised to sum to one."""
    rng = np.random.default_rng(seed)
    p = rng.lognormal(mean=0.0, sigma=2.5, size=n_genes)
    return p / p.sum()


def test_round_trip_recovers_the_effect_up_to_a_renormalisation_offset():
    """The conversion is invertible up to the renormalisation, and NOT exactly so.

    `scored_to_lfc` renormalises the implied composition, which is an additive shift in
    log-proportion space; `log1p(TS*q)` is only locally linear there, so the shift lands in
    scored space as a per-row offset plus a small gene-dependent drift. Measured here: the
    offset is 0.005-0.021 and the drift is under 10% of it. Asserting exact recovery would
    be asserting something false -- the drift is real, it is inside the cosine the held-out
    round trip measured (0.2006 against 0.1909 pre-conversion), and the gate pays for it.
    """
    p = composition()
    rng = np.random.default_rng(1)
    delta = rng.normal(0.0, 0.05, size=(3, p.size))
    back = realize(p, scored_to_lfc(delta, p, floor_cpm=1.0, clip=8.0))
    expressed = p * 1e6 > 50.0
    assert expressed.sum() > 100
    residual = (back - delta)[:, expressed]
    offset = residual.mean(axis=1, keepdims=True)
    # Dominated by the offset: what is left after removing it is a small fraction of it.
    assert (residual.std(axis=1) / np.abs(offset).ravel()).max() < 0.25
    assert np.abs(residual - offset).max() < 0.01
    # And the offset itself is small, so the conversion does not rescale the effect.
    assert np.abs(offset).max() < 0.05


def test_gate_cuts_the_low_expression_blow_up():
    """What the gate is for, stated as the magnitude it removes.

    A negligible scored-space delta on a gene the context barely expresses becomes an
    enormous multiplier, because `log1p(TS*p)` is nearly flat there: measured, the median
    |lfc| on sub-1-CPM genes is 3.76 ungated against 0.45 gated. Well-expressed genes are
    untouched. A gated gene does NOT reach zero -- the renormalisation leaves a small
    constant on every gene -- so this asserts the reduction, not an absence.
    """
    p = composition()
    delta = np.full((2, p.size), 0.3)
    quiet, loud = p * 1e6 < 1.0, p * 1e6 > 100.0
    assert quiet.sum() > 50 and loud.sum() > 50
    ungated = scored_to_lfc(delta, p, floor_cpm=0.0, clip=8.0)
    gated = scored_to_lfc(delta, p, floor_cpm=1.0, clip=8.0)
    assert np.median(np.abs(ungated[:, quiet])) > 3.0
    assert np.median(np.abs(gated[:, quiet])) < 0.6
    assert abs(np.median(np.abs(gated[:, loud])) - np.median(np.abs(ungated[:, loud]))) < 0.005


def test_clip_bounds_the_multiplier():
    p = composition()
    delta = np.full((2, p.size), 40.0)
    for clip in (1.0, 3.0, 8.0):
        lfc = scored_to_lfc(delta, p, floor_cpm=0.0, clip=clip)
        assert np.abs(lfc).max() <= clip + 1e-9


def test_zero_effect_maps_to_no_change():
    p = composition()
    lfc = scored_to_lfc(np.zeros((2, p.size)), p, floor_cpm=1.0, clip=3.0)
    assert np.abs(lfc).max() < 1e-9


def test_output_is_finite_even_where_the_composition_is_zero():
    p = composition()
    p[:5] = 0.0
    p = p / p.sum()
    delta = np.full((2, p.size), 2.0)
    lfc = scored_to_lfc(delta, p, floor_cpm=1.0, clip=3.0)
    assert np.isfinite(lfc).all()


@pytest.mark.parametrize('floor', [1.0, 5.0])
def test_a_higher_gate_shrinks_the_multiplier_below_it(floor):
    """Monotone in MAGNITUDE, which is the gate's contract, not in gene count.

    Counting genes over a fixed |lfc| threshold is not monotone in the gate: zeroing a
    gene's delta changes the renormalisation constant, which nudges mid-expression genes
    across an arbitrary cut in both directions. Measured, raising the gate from 0 to 1 CPM
    moved that count 1398 -> 1406 while cutting the magnitude on gated genes 8.4-fold.
    """
    p = composition()
    delta = np.full((2, p.size), 0.3)
    below = p * 1e6 < floor
    assert below.sum() > 20
    gated = scored_to_lfc(delta, p, floor_cpm=floor, clip=8.0)
    ungated = scored_to_lfc(delta, p, floor_cpm=0.0, clip=8.0)
    assert np.median(np.abs(gated[:, below])) < np.median(np.abs(ungated[:, below]))
