"""`weak_pds_transform`: only the weakest rows change, their norms are kept, and they are sparsified."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import blend_bulk_abc as bb  # noqa: E402
from vcc26.pooled_fusion import Source  # noqa: E402


def _source(rows, d, name='fake'):
    n, g = d.shape
    return Source(name, np.array([f'T{r}' for r in rows]), np.asarray(rows), d.astype(np.float32),
                  (d + 0.01).astype(np.float32), (d - 0.01).astype(np.float32), np.ones(g, bool), np.full(g, 1.0 / g),
                  np.zeros(g))


def test_only_weak_rows_change_and_norms_are_kept(monkeypatch):
    rng = np.random.default_rng(0)
    n_t, n_g = 20, 600
    targets = np.array([f'T{i}' for i in range(n_t)])
    genes = np.array([f'G{j}' for j in range(n_g)])
    direction = rng.standard_normal((n_t, n_g)) * np.linspace(0.1, 2.0, n_t)[:, None]
    # z large and agreeing for the first 50 genes in two sources, so they carry consensus
    z = np.zeros((n_t, n_g))
    z[:, :50] = 5 * np.sign(direction[:, :50])
    monkeypatch.setattr(bb, 'source_z', lambda s: z[s.rows])
    srcs = [_source(np.arange(n_t), direction, 'a'), _source(np.arange(n_t), direction, 'b')]
    out, n_weak = bb.weak_pds_transform(direction, srcs, targets, genes, np.full(n_g, 1.0 / n_g),
                                        share_weak=0.5, cons_factor=0.5, topk=100, nbr_rel=0.0)
    norms = np.linalg.norm(direction, axis=1)
    weak = norms <= np.quantile(norms, 0.5)
    assert n_weak == int(weak.sum())
    np.testing.assert_array_equal(out[~weak], direction[~weak])
    np.testing.assert_allclose(np.linalg.norm(out[weak], axis=1), norms[weak], rtol=1e-9)
    assert ((np.abs(out[weak]) > 0).sum(axis=1) <= 100).all()
    # consensus genes are favoured: a larger share of the kept entries sits in the first 50 genes than by chance
    assert (np.abs(out[weak][:, :50]) > 0).mean() > (np.abs(out[weak][:, 50:]) > 0).mean()


@pytest.mark.skipif(not (bb.DATA / 'raw/annotation/ensembl110_genes.tsv').exists(), reason='annotation not present')
def test_neighbour_prior_is_negative_and_local():
    genes = np.array(['DDX11', 'DDX12P', 'WASH8P', 'ACTB', 'GAPDH'])
    share = np.full(len(genes), 1e-4)
    P = bb.neighbour_prior(np.array(['ACTB']), genes, share)
    assert P.shape == (1, len(genes))
    assert (P <= 0).all()
    assert P[0, 3] == 0.0  # the target itself is not its own neighbour


def test_weak_source_blend_moves_only_weak_covered_rows_and_keeps_norms():
    rng = np.random.default_rng(1)
    n_t, n_g = 20, 300
    targets = np.array([f'T{i}' for i in range(n_t)])
    genes = np.array([f'G{j}' for j in range(n_g)])
    direction = rng.standard_normal((n_t, n_g)) * np.linspace(0.1, 2.0, n_t)[:, None]
    covered = np.arange(0, n_t, 2)                      # the source covers every other target
    src = _source(covered, rng.standard_normal((len(covered), n_g)) * 0.1, 'gwps')
    base = np.full(n_g, 5.0)                            # far from the floor, so the source direction is not clipped
    out, n_used = bb.weak_source_blend(direction, src, base, targets, genes, weight=0.5, share=0.5)
    norms = np.linalg.norm(direction, axis=1)
    weak = norms <= np.quantile(norms, 0.5)
    moved = weak & np.isin(np.arange(n_t), covered)
    assert n_used == int(moved.sum())
    np.testing.assert_array_equal(out[~moved], direction[~moved])
    np.testing.assert_allclose(np.linalg.norm(out[moved], axis=1), norms[moved], rtol=1e-9)
    # the blended rows lean toward the source: cosine with it rises
    G = np.zeros_like(direction); G[covered] = src.d
    cos = lambda x, y: (x * y).sum(1) / (np.linalg.norm(x, axis=1) * np.linalg.norm(y, axis=1))
    assert (cos(out[moved], G[moved]) > cos(direction[moved], G[moved])).all()
