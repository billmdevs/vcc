import json

import numpy as np
import pytest


def test_export_effect_validation_follows_bundle_dimensions():
    from scripts.export_effects import validate_effects

    targets = ['p1', 'p2']
    genes = np.array(['g1', 'g2', 'g3'])
    effects = np.arange(6, dtype=np.float64).reshape(2, 3)
    before = effects.tobytes()
    validate_effects(effects, targets, genes)
    assert effects.tobytes() == before
    with pytest.raises(ValueError, match=r'finite \(2, 3\), got \(3, 2\)'):
        validate_effects(effects.T, targets, genes)
    bad = effects.copy()
    bad[0, 0] = np.nan
    with pytest.raises(ValueError, match=r'finite \(2, 3\)'):
        validate_effects(bad, targets, genes)


def test_export_validation_accepts_current_abc_shape_without_mutation():
    from scripts.export_effects import validate_effects

    effects = np.zeros((300, 18_533), dtype=np.float64)
    validate_effects(effects, list(range(300)), np.arange(18_533))
    assert effects.shape == (300, 18_533) and effects.sum() == 0


def test_builder_default_contexts_follow_active_bundle(monkeypatch):
    import scripts.build_from_effects as builder

    monkeypatch.setattr(builder.challenge, 'contexts', lambda: ('D', 'E', 'F'))
    assert builder.resolve_contexts() == ('D', 'E', 'F')
    assert builder.resolve_contexts(('A', 'C')) == ('A', 'C')


def test_builder_loads_dynamic_effect_shape_and_preserves_values(tmp_path):
    from scripts.build_from_effects import load_effects

    targets = ['p1', 'p2']
    genes = np.array(['g1', 'g2', 'g3'])
    effects = np.arange(6, dtype=np.float64).reshape(2, 3)
    path = tmp_path / 'D.npz'
    np.savez(path, targets=np.asarray(targets), genes=genes, lfc=effects)
    loaded = load_effects(path, targets, genes)
    assert loaded.tobytes() == effects.tobytes()
    with pytest.raises(ValueError, match='targets or genes differ'):
        load_effects(path, list(reversed(targets)), genes)


def test_manifest_contexts_are_ordered_and_validated(tmp_path, monkeypatch):
    import vcc26.challenge as challenge

    monkeypatch.setattr(challenge, 'CHALLENGE', tmp_path)
    (tmp_path / 'manifest.json').write_text(json.dumps({'contexts': ['D', 'E', 'F']}))
    assert challenge.contexts() == ('D', 'E', 'F')
    (tmp_path / 'manifest.json').write_text(json.dumps({'contexts': ['D', 'D']}))
    with pytest.raises(ValueError, match='unique strings'):
        challenge.contexts()
