import numpy as np

from vcc26.pooled_context_residual import capped_update, ensemble_snr, ood_weight


def test_capped_update_preserves_anchor_norm_and_bound():
    rng = np.random.default_rng(3)
    anchor = rng.normal(size=(8, 20)).astype(np.float32)
    residual = rng.normal(size=(8, 20)).astype(np.float32)
    candidate = capped_update(anchor, residual, 0.1, np.linspace(0, 1, 8))
    np.testing.assert_allclose(np.linalg.norm(candidate, axis=1), np.linalg.norm(anchor, axis=1), rtol=2e-6)
    # A zero gate is exact identity, and the angular displacement is bounded by the requested correction.
    np.testing.assert_allclose(candidate[0], anchor[0], rtol=2e-6, atol=2e-6)
    au = anchor / np.linalg.norm(anchor, axis=1, keepdims=True)
    cu = candidate / np.linalg.norm(candidate, axis=1, keepdims=True)
    assert np.all(np.linalg.norm(cu - au, axis=1) <= 0.101)


def test_ensemble_snr_rewards_agreement_and_ood_falls_back():
    base = np.ones((4, 6), np.float32)
    agreed = np.stack((base, base * 1.01, base * .99))
    noisy = agreed.copy()
    noisy[:, 0] = np.array([base[0], -base[0], np.zeros(6)])
    gate_agreed = ensemble_snr(agreed)
    gate_noisy = ensemble_snr(noisy)
    assert gate_agreed[1] > .99
    assert gate_noisy[0] < gate_noisy[1]
    train = np.array([[-1., 0.], [0., -1.], [0., 1.], [1., 0.]])
    assert ood_weight(np.array([0., 0.]), train) == 1.0
    assert ood_weight(np.array([100., 100.]), train) == 0.0
