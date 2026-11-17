"""Confidence-split transfer: top_k keeps magnitude, the tail is damped but retained."""
import numpy as np
import polars as pl
import pytest

from vcc26.backbone.library import TransferLibrary


class _Library(TransferLibrary):
    def __init__(self, frame):
        self.aggregate = frame
        self.by_target = {k[0]: f for k, f in frame.partition_by("target", as_dict=True).items()}


@pytest.fixture
def library():
    return _Library(pl.DataFrame({
        "target": ["T"] * 4,
        "gene": ["hi_agree", "hi_solo", "lo_agree", "lo_solo"],
        "lfc": [2.0, 2.0, 0.5, 0.5],
        "any_sig": [True, False, True, False],
        "n_refs": [2, 1, 2, 1],
        "sign_agreement": [1.0, 1.0, 1.0, 1.0],
        "best_p_adj": [1e-6, 0.5, 1e-6, 0.5],
    }))


def _predict(library, **kw):
    genes = np.array(["hi_agree", "hi_solo", "lo_agree", "lo_solo"])
    cpm = np.full(4, 100.0)
    lfc = library.predict("T", genes, cpm, shrink=1.0, require_significance=False, **kw)
    return dict(zip(genes, lfc))


def test_tail_is_damped_but_not_removed(library):
    out = _predict(library, top_k=2, tail_damp=0.25)
    assert out["hi_agree"] == pytest.approx(2.0)
    assert out["hi_solo"] == pytest.approx(2.0)
    # Retained, not zeroed: profile geometry still reaches the expression metrics.
    assert out["lo_agree"] == pytest.approx(0.5 * 0.25)
    assert out["lo_solo"] == pytest.approx(0.5 * 0.25)


def test_significance_breaks_ties_toward_replicated_effects(library):
    out = _predict(library, top_k=1, tail_damp=0.0)
    assert out["hi_agree"] == pytest.approx(2.0)
    assert out["hi_solo"] == 0.0


def test_top_k_disabled_matches_uniform_shrinkage(library):
    assert _predict(library, top_k=0) == _predict(library, top_k=0, tail_damp=0.1)


def test_evidence_weight_moderates_weakly_supported_effects():
    lib = _Library(pl.DataFrame({
        "target": ["T"] * 2,
        "gene": ["strong", "weak"],
        "lfc": [1.0, 1.0],
        "any_sig": [True, False],
        "n_refs": [1, 1],
        "sign_agreement": [1.0, 1.0],
        "best_p_adj": [1e-9, 0.9],
    }))
    genes = np.array(["strong", "weak"])
    cpm = np.full(2, 100.0)
    out = dict(zip(genes, lib.predict("T", genes, cpm, shrink=1.0,
                                      require_significance=False, evidence_weight=1.0)))
    assert out["strong"] == pytest.approx(1.0)          # -log10(1e-9)/3 = 3 -> clipped to 1
    assert out["weak"] < 0.05                            # near-zero support, near-zero effect
    assert out["weak"] > 0.0                             # retained, not dropped


def test_corpus_without_p_values_loads_and_refuses_evidence_weighting(tmp_path):
    """A curated corpus may lack p_adj; loading must work, weighting must fail loudly."""
    pl.DataFrame({"target": ["T"], "gene": ["g"], "log2_fold_change": [1.0],
                  "sig": [True]}).write_parquet(tmp_path/"replogle_rpe1.de.parquet")
    lib = TransferLibrary(["replogle_rpe1"], ["T"], tmp_path)
    genes, cpm = np.array(["g"]), np.full(1, 100.0)
    assert lib.predict("T", genes, cpm, shrink=1.0, require_significance=False)[0] == pytest.approx(1.0)
    with pytest.raises(ValueError, match="p_adj"):
        lib.predict("T", genes, cpm, require_significance=False, evidence_weight=1.0)


def test_corpus_weights_shift_the_combined_effect(tmp_path):
    """A down-weighted reference dilutes a stronger one less."""
    for name, lfc in [("replogle_k562_gwps", 2.0), ("xatlas_hek293t", 0.0)]:
        pl.DataFrame({"target": ["T"], "gene": ["g"], "log2_fold_change": [lfc],
                      "sig": [True], "p_adj": [1e-6]}).write_parquet(tmp_path/f"{name}.de.parquet")
    corpora = ["replogle_k562_gwps", "xatlas_hek293t"]
    genes, cpm = np.array(["g"]), np.full(1, 100.0)

    def effect(weights):
        lib = TransferLibrary(corpora, ["T"], tmp_path, corpus_weights=weights)
        return lib.predict("T", genes, cpm, shrink=1.0, require_significance=False)[0]

    assert effect(None) == pytest.approx(1.0)                              # equal average
    assert effect({"xatlas_hek293t": 0.25}) == pytest.approx(2.0 * 1 / 1.25)  # weaker diluted less
    assert effect({"xatlas_hek293t": 0.0}) == pytest.approx(2.0)           # excluded entirely


def test_degenerate_corpus_weights_are_rejected(tmp_path):
    pl.DataFrame({"target": ["T"], "gene": ["g"], "log2_fold_change": [1.0],
                  "sig": [True], "p_adj": [1e-6]}).write_parquet(tmp_path/"replogle_rpe1.de.parquet")
    with pytest.raises(ValueError, match="nonnegative"):
        TransferLibrary(["replogle_rpe1"], ["T"], tmp_path, corpus_weights={"replogle_rpe1": 0.0})


def _panel_library(tmp_path):
    """Three targets, identical transferred effects; only context expression will differ."""
    rows = [{"target": t, "gene": "g", "log2_fold_change": 1.0, "sig": True, "p_adj": 1e-6}
            for t in ("LOW", "MID", "HIGH")]
    pl.DataFrame(rows).write_parquet(tmp_path/"replogle_k562_gwps.de.parquet")
    return TransferLibrary(["replogle_k562_gwps"], ["LOW", "MID", "HIGH"], tmp_path)


def test_target_expression_scales_effect_and_leaves_median_untouched(tmp_path):
    lib = _panel_library(tmp_path)
    genes = np.array(["LOW", "MID", "HIGH", "g"])
    cpm = np.array([1.0, 50.0, 500.0, 100.0])          # median target = MID at 50
    def effect(t):
        return lib.predict(t, genes, cpm, shrink=1.0, require_significance=False,
                           target_half_sat=20.0)[3]
    assert effect("MID") == pytest.approx(1.0)          # median target keeps full magnitude
    assert effect("LOW") < 0.2                          # barely expressed -> little to remove
    assert effect("HIGH") > 1.2                         # strongly expressed -> larger response
    assert effect("LOW") < effect("MID") < effect("HIGH")


def test_target_scaling_off_by_default(tmp_path):
    lib = _panel_library(tmp_path)
    genes = np.array(["LOW", "MID", "HIGH", "g"])
    cpm = np.array([1.0, 50.0, 500.0, 100.0])
    for t in ("LOW", "HIGH"):
        assert lib.predict(t, genes, cpm, shrink=1.0, require_significance=False)[3] == pytest.approx(1.0)
