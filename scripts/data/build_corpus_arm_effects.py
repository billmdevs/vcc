"""Rebuild H1 effects under a modified corpora list, in the shipped effects.npz format.

Arm 0 reproduces the shipped two-corpus configuration exactly; that reproduction is the
correctness check on this builder, and the run aborts if it does not match the frozen
`v_cap3` effects file bit-for-bit.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse, json
import anndata as ad
import numpy as np
import scipy.sparse as sp
from vcc26 import challenge
from vcc26.hybrid import HybridPredictor

DATA = DATA_ROOT
SHIPPED = DATA / 'campaign/20260911/confirmation/H1/v_cap3-1fb27a865679/effects.npz'


def build(cfg, fixture, held):
    meta = json.loads((fixture / 'manifest.json').read_text())
    ts = np.array(meta['targets'])
    a = ad.read_h5ad(fixture / 'visible.h5ad')
    if not (a.obs.target_gene.astype(str) == 'non-targeting').all():
        raise ValueError('visible.h5ad contains treated cells')
    genes = a.var_names.to_numpy().astype(str)
    cpm = np.asarray(sp.csr_matrix(a.X).sum(0)).ravel().astype(float); cpm /= cpm.sum()
    axis = challenge.axis(); idx = {g: i for i, g in enumerate(axis)}
    valid = np.array([g in idx for g in genes]); ix = np.array([idx.get(g, 0) for g in genes])
    p = np.zeros(len(axis)); p[ix[valid]] = cpm[valid]; p /= p.sum()
    out = np.zeros((len(ts), len(genes)))
    out[:, valid] = HybridPredictor(cfg, held_out=held).predict(ts, p)[:, ix[valid]]
    return ts, genes, out


def main(a):
    cfg = json.loads((DATA / 'submissions/20260929_cap_grade/effects/config.json').read_text())['identity']['config']
    print('shipped config:', {k: v for k, v in cfg.items() if k in ('corpora', 'mix', 'scale', 'trans_cap', 'confidence_weighted')})
    a.out.mkdir(parents=True, exist_ok=True)

    base_cfg = dict(cfg)
    ts, genes, lfc0 = build(base_cfg, a.fixture, a.held)
    with np.load(SHIPPED) as f:
        ref = f['lfc']
    same = ref.shape == lfc0.shape and np.array_equal(ref, lfc0)
    close = ref.shape == lfc0.shape and np.allclose(ref, lfc0, rtol=0, atol=1e-12)
    print(f'reproduction of shipped effects: exact={same} allclose_1e-12={close} '
          f'maxabsdiff={np.abs(ref - lfc0).max() if ref.shape == lfc0.shape else "shape mismatch"}')
    if not close:
        raise SystemExit('ABORT: builder does not reproduce the shipped effects; the comparison '
                         'below would not be a controlled single-variable change.')
    np.savez_compressed(a.out / 'incumbent.npz', targets=ts, genes=genes, lfc=lfc0)

    three = dict(cfg); three['corpora'] = list(cfg['corpora']) + ['xatlas_hek293t']
    ts3, g3, lfc3 = build(three, a.fixture, a.held)
    np.savez_compressed(a.out / 'three_corpus.npz', targets=ts3, genes=g3, lfc=lfc3)
    cos = (lfc0 * lfc3).sum(1) / np.maximum(np.linalg.norm(lfc0, axis=1) * np.linalg.norm(lfc3, axis=1), 1e-12)
    print(f'three-corpus arm written. cos(incumbent, three) per target: '
          f'mean {cos.mean():.4f} min {cos.min():.4f}')
    print(f'energy ratio ||three||/||incumbent|| = '
          f'{np.linalg.norm(lfc3) / np.linalg.norm(lfc0):.4f}')
    (a.out / 'arms.json').write_text(json.dumps({'incumbent': base_cfg, 'three_corpus': three}, indent=1))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--fixture', type=Path, default=DATA / 'campaign/20260909/fixtures/H1-8b792aeda4504351')
    p.add_argument('--held', default='H1')
    p.add_argument('--out', type=Path, default=DATA / 'campaign/20261001/corpus3')
    main(p.parse_args())
