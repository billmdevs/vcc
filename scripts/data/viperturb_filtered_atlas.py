"""Atlas build for the single-file, fingerprint-filtered VIPerturb release.

Separate from `viperturb_atlas.py` on purpose. That script builds the three-bin unfiltered
release and carries three validations that are specific to it -- the target census against the
authors' manifest, the expectation that every control barcode recurs in all three bins, and the
cross-bin gene-axis equality. Parameterising those away would silently weaken the checks on the
build we already rely on, so this keeps the ones that still apply (per-cell totals against
`nCount_RNA`, unique gene symbols, direct CPU verification of GPU aggregation) and states the
ones it drops.

`genome_wide_filtered.rds` is the authors' "subset of 6,724 perturbations with fingerprints
passing filtering" -- a guide-assignment quality filter, not a depth filter. Measured from the
metadata before building: 124 of the 300 challenge targets survive and 52 reach 50 cells,
against 300 and 109 in the unfiltered atlas, so this is NOT a better transfer source. It is built
to answer one question instead: does guide-assignment quality predict cross-study
reproducibility? If it does, the same filter could be applied to the other screens, and
reliability is the quantity that bounds our score.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse, json, sys, time

import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pseudobulk_atlas import Accumulator, compact, column_map   # noqa: E402
from vcc26.challenge import axis                                 # noqa: E402
from vcc26.provenance import complete, file_identity             # noqa: E402

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', type=Path,
                    default=DATA_ROOT / 'campaign/20260930/viperturb_import/filtered')
    ap.add_argument('--out', type=Path, default=DATA_ROOT / 'atlas/viperturb_k562_filtered')
    a = ap.parse_args()
    if not (a.root / 'complete.json').exists():
        raise SystemExit(f'import not complete: {a.root}')
    a.out.mkdir(parents=True, exist_ok=True)
    if (a.out / 'complete.json').exists():
        raise FileExistsError('atlas already complete')
    torch.set_num_threads(8)
    genes = axis()
    m = pd.read_parquet(a.root / 'root_meta_data.parquet')
    matrices = json.loads((a.root / 'matrices.json').read_text())
    spec = [s for s in matrices if s['path'] == 'root.assays/RNA.layers/counts']
    if len(spec) != 1:
        raise ValueError('Expected exactly one raw RNA counts matrix')
    spec = spec[0]
    ax = np.load(spec['axes']); cells = ax['cells']; source_genes = ax['genes']
    if not np.array_equal(m.index, cells):
        raise ValueError('Metadata does not align with RNA columns')
    if len(set(source_genes)) != len(source_genes):
        raise ValueError('Duplicated gene symbols require explicit aggregation')
    cmap = column_map(source_genes, genes)
    measured = np.isin(genes, source_genes)
    i, p, x = [np.load(spec['arrays'][k], mmap_mode='r') for k in ['i', 'p', 'x']]
    if len(p) != len(cells) + 1 or p[0] != 0 or p[-1] != len(x) or len(x) != len(i):
        raise ValueError('Invalid sparse pointers')
    labels = m.gene.astype(str).to_numpy()
    labels[labels == 'NO-TARGET'] = 'non-targeting'
    labelset = sorted(set(labels))
    expected = int((labels == 'non-targeting').sum())
    acc = Accumulator(len(genes), 'viperturb_k562_filtered', labelset, expected)
    direct = {}
    processed = 0
    started = time.time()
    for start in range(0, len(cells), 4000):
        stop = min(start + 4000, len(cells))
        p0, p1 = int(p[start]), int(p[stop])
        data = x[p0:p1]
        if not np.isfinite(data).all() or (data < 0).any() or (data != np.floor(data)).any():
            raise ValueError('Counts must be finite nonnegative integers')
        full = sp.csr_matrix((data, i[p0:p1], p[start:stop + 1] - p0),
                             shape=(stop - start, len(source_genes)))
        totals = np.asarray(full.sum(1)).ravel()
        if not np.array_equal(totals, m.nCount_RNA.iloc[start:stop].to_numpy()):
            raise ValueError('Raw counts disagree with nCount_RNA metadata')
        lab = labels[start:stop]
        ptr, idx, counts = compact(full.indptr, cmap[full.indices], full.data)
        aligned = sp.csr_matrix((counts, idx, ptr), shape=(len(lab), len(genes)))
        if not direct:
            direct = {t: np.zeros(len(genes), dtype=np.float64)
                      for t in sorted(set(lab) - {'non-targeting'})[:4]}
        for t in set(lab) & set(direct):
            direct[t] += np.asarray(aligned[lab == t].sum(0)).ravel()
        acc.add(ptr, idx, counts, lab)
        processed += len(lab)
        if start % 40000 == 0:
            print(f'{start} cells, {processed} accumulated, {time.time()-started:.0f}s', flush=True)
    for t, total in direct.items():
        got = acc.sums[:, acc.index[t]].sum(0).cpu().numpy()
        np.testing.assert_array_equal(got, total)
    table = pd.DataFrame(dict(target=acc.targets, cells_a=acc.cells[0], cells_b=acc.cells[1],
                              umi_a=acc.umis[0], umi_b=acc.umis[1]))
    np.save(a.out / 'sums.npy', acc.sums.float().cpu().numpy())
    np.save(a.out / 'measured.npy', measured)
    table.to_csv(a.out / 'targets.csv', index=False)
    sp.save_npz(a.out / 'controls.npz', acc.reservoir_matrix())
    identity = dict(imports=[file_identity(a.root / 'complete.json')], code=file_identity(__file__),
                    study='VIPerturb-seq genome_wide_filtered', context='K562',
                    half_split='random cells; not independent guides/studies',
                    dropped_checks=['author manifest census (describes the 3-bin split)',
                                    'cross-bin NTC duplication pattern',
                                    'cross-bin gene-axis equality'])
    report = dict(unique_cells=processed, control_cells=expected, targets=len(acc.targets) - 1,
                  measured_genes=int(measured.sum()), seconds=round(time.time() - started, 1),
                  checks=['all RNA cell totals vs nCount_RNA metadata', 'unique gene symbols',
                          'four direct CPU target sums vs GPU'])
    complete(a.out / 'complete.json', identity,
             [a.out / n for n in ['sums.npy', 'measured.npy', 'targets.csv', 'controls.npz']], **report)
    print('COMPLETE', json.dumps(report), flush=True)
