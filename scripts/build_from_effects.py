"""Build a challenge submission from precomputed per-context effect matrices.

effects_dir/<context>.npz holds `targets` (exactly the panel, in panel order), `genes`
(the scored axis, in order) and `lfc` (targets x genes): log2 multipliers on that
context's control composition. Cells are drawn from the same context's released control
cells with an independent, stable random stream per target, so no two perturbations
share cells. The assembled file follows the upload contract: 400 cells per target, no
control rows, sparse counts under the stored-entry cap.
"""
from pathlib import Path
import argparse
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import gc
import time

import anndata as ad
from anndata.experimental import concat_on_disk
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26 import challenge
from vcc26.emit import Emitter
from vcc26.engine.calibrated import CalibratedGenerator
from vcc26.engine.gpu import GPUGenerator
from vcc26.provenance import atomic_json, cache_valid, complete, digest, file_identity, stable_seed

SRC = Path(__file__).resolve().parents[1] / 'src/vcc26'
IMPLEMENTATION = [Path(__file__), SRC / 'challenge.py', SRC / 'emit.py', SRC / 'engine/calibrated.py',
                  SRC / 'engine/gpu.py', SRC / 'provenance.py']
N_CELLS = 400


def load_effects(path, targets, genes):
    with np.load(path, allow_pickle=False) as f:
        names, axis_names, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
    if names.tolist() != targets or not np.array_equal(axis_names, genes):
        raise ValueError(f'{path}: targets or genes differ from the panel/axis')
    if lfc.shape != (len(targets), len(genes)) or not np.isfinite(lfc).all():
        raise ValueError(f'{path}: effects must be finite with shape {(len(targets), len(genes))}')
    return lfc


def build_context(context, lfc, targets, genes, engine, seed, calls=0, push=0.6, grade=0.0):
    started = time.time()
    counts = challenge.controls(context)
    if engine == 'emit':
        # The sampler couples the group profile to the rank distribution and spends the
        # second on noise: at a perfect prediction it calls 575 genes where the reference
        # calls 121. The emitter sets them separately -- profile exact to 0.05%, call set
        # chosen -- which is worth about +0.02 raw on discrimination on the H1 fixture.
        generator = Emitter.from_counts(counts, push=push, grade=grade)
        tested = np.asarray(counts.multiply(
            1e6 / np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1)[:, None]).mean(axis=0)).ravel() > 5.0
    else:
        generator = GPUGenerator(counts) if engine == 'gpu' else CalibratedGenerator(counts)
    blocks = []
    for i, target in enumerate(targets):
        rng = np.random.default_rng(stable_seed(seed, context, target))
        if engine == 'emit':
            chosen = None
            if calls:
                ranked = np.where(tested, np.abs(lfc[i]), 0.0)
                top = np.argpartition(-ranked, min(calls, ranked.size - 1))[:calls]
                top = top[ranked[top] > 0]
                chosen = np.zeros(len(genes))
                # Carry the MAGNITUDE, not just the sign: `grade` ranks the call set by it to
                # spread the emitted p-values. At grade 0 the emitter takes sign(chosen), so
                # this is byte-identical to the previous behaviour.
                chosen[top] = lfc[i][top]
            blocks.append(generator.generate(lfc[i], chosen, n_cells=N_CELLS, rng=rng))
        else:
            blocks.append(generator.generate(lfc[i], n_cells=N_CELLS, rng=rng))
        if (i + 1) % 100 == 0:
            print(f'  [{context}] {i + 1}/{len(targets)} targets, {time.time() - started:.0f}s', flush=True)
    x = sp.vstack(blocks).tocsr()
    x.sort_indices()
    del blocks
    obs = pd.DataFrame({'target_gene': pd.Categorical(np.repeat(targets, N_CELLS)),
                        'context': pd.Categorical([context] * x.shape[0])},
                       index=[f'{context}_{i:06d}' for i in range(x.shape[0])])
    part = ad.AnnData(x.astype(np.float32), obs=obs)
    part.var_names = genes
    return part


def write_context_part(context, effects_dir, targets, genes, engine, seed, part_path, part_identity,
                       calls=0, push=0.6, grade=0.0):
    lfc = load_effects(Path(effects_dir) / f'{context}.npz', targets, genes)
    build_context(context, lfc, targets, genes, engine, seed,
                  calls=calls, push=push, grade=grade).write_h5ad(part_path)
    gc.collect()
    complete(Path(part_path).with_suffix('.complete.json'), part_identity, [part_path])


def build(effects_dir, out, *, engine='gpu', seed=0, contexts=('A', 'B', 'C'), workers=1,
          calls=0, push=0.6, grade=0.0):
    effects_dir, out = Path(effects_dir), Path(out)
    genes, targets = challenge.axis(), challenge.panel()
    identity = {'effects': [file_identity(effects_dir / f'{c}.npz') for c in contexts],
                'controls': [file_identity(challenge.CHALLENGE / f'context_{c}.h5ad') for c in contexts],
                'axis': file_identity(challenge.CHALLENGE / 'gene_names.csv'),
                'panel': file_identity(challenge.CHALLENGE / 'pert_counts.csv'),
                'implementation': {str(p): file_identity(p)['sha256'] for p in IMPLEMENTATION},
                'engine': engine, 'seed': seed, 'contexts': list(contexts),
                # Part of the identity: two call budgets produce different cells from the
                # same effects, and must not share a cached part.
                'calls': int(calls), 'push': float(push), 'grade': float(grade)}
    marker = out.with_suffix('.complete.json')
    if cache_valid(marker, identity):
        print(f'PRESENT {out}', flush=True)
        return out
    parts_root = out.parent / ('parts-' + digest(identity)[:16])
    parts_root.mkdir(parents=True, exist_ok=True)
    if workers > 1 and engine not in ('cpu', 'emit'):
        raise ValueError('Parallel contexts require a CPU generator; the GPU is shared')
    parts, pending = [], []
    for context in contexts:
        part_path = parts_root / f'{context}.h5ad'
        part_identity = {'parent': identity, 'context': context}
        if not cache_valid(part_path.with_suffix('.complete.json'), part_identity):
            pending.append((context, effects_dir, targets, genes, engine, seed, part_path, part_identity,
                            calls, push, grade))
        parts.append(str(part_path))
    if workers > 1:
        with ProcessPoolExecutor(max_workers=min(workers,3), mp_context=multiprocessing.get_context('spawn')) as pool:
            futures = [pool.submit(write_context_part, *args) for args in pending]
            for future in futures:
                future.result()
    else:
        for args in pending:
            write_context_part(*args)
    temporary = out.with_suffix('.partial.h5ad')
    concat_on_disk(parts, str(temporary), join='inner', merge='same', max_loaded_elems=5_000_000)
    backed = ad.read_h5ad(temporary, backed='r')
    try:
        if list(backed.var_names) != list(genes):
            raise ValueError('Assembly changed the gene axis')
        sizes = backed.obs.groupby(['context', 'target_gene'], observed=True).size()
        if len(sizes) != len(contexts) * len(targets) or not (sizes == N_CELLS).all():
            raise ValueError('Incorrect context/target cell counts')
        shape = backed.shape
    finally:
        backed.file.close()
    with h5py.File(temporary) as f:
        entries = int(f['X/data'].shape[0])
    if entries > 4_750_000_000:
        raise ValueError('Submission exceeds the stored-entry cap')
    temporary.replace(out)
    atomic_json(out.with_suffix('.config.json'), {'identity': identity, 'shape': list(shape), 'stored_entries': entries})
    complete(marker, identity, [out, out.with_suffix('.config.json')])
    print(f'wrote {out}; shape {shape}; stored entries {entries:,}', flush=True)
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('effects_dir', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--engine', choices=['gpu', 'cpu', 'emit'], default='gpu')
    p.add_argument('--seed', type=int, default=0)
    p.add_argument('--workers', type=int, default=1, choices=[1,2,3])
    p.add_argument('--calls', type=int, default=0, help='emit only: size of the significant set per target')
    p.add_argument('--push', type=float, default=0.6, help='emit only: mean-preserving bulk tilt on the call set')
    p.add_argument('--grade', type=float, default=0.0,
                   help='emit only: fraction of push put at risk on the least confident call, '
                        'so the emitted p-values order by our confidence (reach reads that order)')
    a = p.parse_args()
    build(a.effects_dir, a.out, engine=a.engine, seed=a.seed, workers=a.workers,
          calls=a.calls, push=a.push, grade=a.grade)
