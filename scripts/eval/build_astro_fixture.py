"""Astrocyte Context-E fixture from GSE182308 vehicle wells, on the demuxEM singlet calls.

Pre-registered JOURNAL 2026-11-01 05:45, corrected 06:10 and 06:30. Same contract as
build_hff_fixture.py: writes <out>/fixture/{visible,evaluation}.h5ad on the 18,533-gene challenge
axis plus a manifest. Controls are the demuxEM NTC singlets split by crc32(cell id) parity into two
disjoint roles -- visible (the predictor's reference input) and the scorer's evaluation controls --
and the split is done WITHIN each well so well labels are preserved when pooling.

All 30 targets are written; the 26-non-panel / 4-overlap split is an analysis-time distinction, not a
fixture filter. Targets are never excluded on their response or on model performance.

    build_astro_fixture.py <w1|w2|both> <out_dir> [crc32|seed:<int>]

The optional third argument selects the control partition. `crc32` (default) is the original
crc32-parity split. `seed:<int>` draws an independent WELL-STRATIFIED partition that keeps each
well's visible/reference counts exactly equal to the crc32 split's, so partitions differ only in
which control cells play which role. Used for the pre-registered control-split sensitivity
(JOURNAL 2026-11-01 06:40): the predictor's visible controls change, so the prediction pipeline is
rerun for both arms on each partition, and predictor/scorer control separation is preserved because
visible and reference remain disjoint by construction.
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import json
import sys
import zlib
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

RAW = (DATA_ROOT / 'campaign/20261101/gse182308/raw')
WORK = (DATA_ROOT / 'campaign/20261101/gse182308')
AXIS_FILE = DATA_ROOT / 'challenge2026_final/gene_names.csv'
STEM = {'w1': 'GSM5526487_10xRNA_Veh_GEMwell1', 'w2': 'GSM5526488_10xRNA_Veh_GEMwell2'}
SHA = {'w1': '14367c96d3f9c7c5697a43da2986c4d52f9dfbf3f50f3bd684a4545e09e23d2b',
       'w2': 'e5b507544751d8ddb9e76d26d63b81ab4b0a741486d5384b860eb312a359c51b'}
MIN_GENES, MAX_MITO = 800, 0.20


def one_well(w, axis, apos):
    """Raw counts on the challenge axis for QC-passing demuxEM singlets of one well."""
    d = pd.read_csv(WORK / ('demuxem_%s.csv' % w), index_col=0)
    d.index = [str(i).split('-')[0] for i in d.index]
    f = h5py.File(RAW / ('%s_filtered_feature_bc_matrix.h5' % STEM[w]), 'r')
    m = f['matrix']
    bc = np.array([b.decode().split('-')[0] for b in m['barcodes'][:]])
    names = np.array([n.decode() for n in m['features']['name'][:]])
    n_cells = int(m['shape'][1])
    indptr = m['indptr'][:]
    amap = np.array([apos.get(s, -1) for s in names])
    mito = np.array([s.startswith('MT-') for s in names])

    dt = d['demux_type'].reindex(bc).fillna('missing').to_numpy()
    lab = d['assignment'].reindex(bc).fillna('').astype(str).to_numpy().astype('U32')
    sing = dt == 'singlet'

    ngene = np.zeros(n_cells)
    tot = np.zeros(n_cells)
    mt = np.zeros(n_cells)
    rows, cols, vals = [], [], []
    D, I = m['data'], m['indices']
    for s in range(0, n_cells, 2000):
        e = min(s + 2000, n_cells)
        a0, b0 = indptr[s], indptr[e]
        dd = D[a0:b0].astype(np.float32)
        ix = I[a0:b0]
        cc = np.repeat(np.arange(s, e), np.diff(indptr[s:e + 1]))
        np.add.at(ngene, cc, 1.0)
        np.add.at(tot, cc, dd)
        np.add.at(mt, cc[mito[ix]], dd[mito[ix]])
        k = (amap[ix] >= 0) & sing[cc]
        if k.any():
            rows.append(cc[k])
            cols.append(amap[ix[k]])
            vals.append(dd[k])
    qc = (ngene >= MIN_GENES) & (mt / np.maximum(tot, 1) <= MAX_MITO)
    use = sing & qc
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(n_cells, len(axis)), dtype=np.float32)
    A.sum_duplicates()
    A.sort_indices()
    ids = np.array(['%s_%s' % (w, b) for b in bc])
    stats = {'cells': int(n_cells), 'demuxem_singlets': int(sing.sum()), 'qc_pass': int(qc.sum()),
             'singlet_and_qc': int(use.sum()), 'qc_excluded_singlets': int((sing & ~qc).sum()),
             'excluded_few_genes': int((sing & (ngene < MIN_GENES)).sum()),
             'excluded_high_mito': int((sing & (mt / np.maximum(tot, 1) > MAX_MITO)).sum()),
             'median_umi': float(np.median(tot[use])), 'sgrna_sha256': SHA[w]}
    return A[np.flatnonzero(use)], lab[use], ids[use], np.array([w] * int(use.sum())), stats


def partition(ids, well, is_ntc, spec):
    """'visible'/'reference' for control cells, well-stratified, sizes fixed by the crc32 split."""
    par = np.array([zlib.crc32(i.encode()) % 2 for i in ids])
    role = np.where(par == 0, 'visible', 'reference')
    if spec in (None, 'crc32'):
        return role
    if not spec.startswith('seed:'):
        raise SystemExit('split must be crc32 or seed:<int>, got %r' % spec)
    rng = np.random.default_rng(int(spec.split(':', 1)[1]))
    out = np.array(['reference'] * len(ids), dtype='U9')
    for w in np.unique(well):
        idx = np.flatnonzero(is_ntc & (well == w))
        n_vis = int((role[idx] == 'visible').sum())        # same count as crc32 gives for this well
        pick = rng.choice(idx, size=n_vis, replace=False)
        out[pick] = 'visible'
    return out


def main(which, out, split='crc32'):
    out = Path(out)
    axis = pd.read_csv(AXIS_FILE)['gene_name'].astype(str).to_numpy()
    apos = {g: i for i, g in enumerate(axis)}
    wells = ['w1', 'w2'] if which == 'both' else [which]

    mats, labs, idss, wls, stats = [], [], [], [], {}
    for w in wells:
        A, lab, ids, wl, st = one_well(w, axis, apos)
        mats.append(A)
        labs.append(lab)
        idss.append(ids)
        wls.append(wl)
        stats[w] = st
        print('%s: %d cells kept (of %d singlets), median UMI %.0f'
              % (w, st['singlet_and_qc'], st['demuxem_singlets'], st['median_umi']), flush=True)
    A = sp.vstack(mats).tocsr() if len(mats) > 1 else mats[0]
    lab = np.concatenate(labs)
    ids = np.concatenate(idss)
    well = np.concatenate(wls)
    assert len(set(ids)) == len(ids), 'cell id collision after well prefixing'

    is_ntc = np.char.startswith(lab, 'NTC')
    # crc32 parity on the WELL-PREFIXED id -> independent per well and reproducible; a seeded split
    # keeps each well's counts identical and only moves which cells hold which role.
    ctrl_role = partition(ids, well, is_ntc, split)
    role = np.where(~is_ntc, 'perturbed', ctrl_role)
    tgt = np.where(is_ntc, 'non-targeting', lab)

    vis_sel = np.flatnonzero(role == 'visible')
    ev_sel = np.flatnonzero((role == 'perturbed') | (role == 'reference'))
    vis = ad.AnnData(A[vis_sel].copy(), obs=pd.DataFrame(
        {'target_gene': 'non-targeting', 'context': 'E', 'well': well[vis_sel]},
        index=ids[vis_sel]))
    ev = ad.AnnData(A[ev_sel].copy(), obs=pd.DataFrame(
        {'target_gene': tgt[ev_sel], 'context': 'E', 'well': well[ev_sel]}, index=ids[ev_sel]))
    for a in (vis, ev):
        a.var_names = axis
        for c in ('target_gene', 'context', 'well'):
            a.obs[c] = a.obs[c].astype('category')
    assert not (set(vis.obs_names) & set(ev.obs_names))

    fx = out / 'fixture'
    fx.mkdir(parents=True, exist_ok=True)
    vis.write_h5ad(fx / 'visible.h5ad')
    ev.write_h5ad(fx / 'evaluation.h5ad')
    per = ev.obs['target_gene'].value_counts()
    pt = per.drop('non-targeting')
    man = {
        'source': 'GSE182308 (Leng et al., iAstrocyte CROP-seq), vehicle GEM wells: %s' % ', '.join(wells),
        'calls': 'demuxEM 0.1.8 singlets (authors\' method); background from the full barcode set',
        'qc': {'min_genes': MIN_GENES, 'max_mito': MAX_MITO, 'per_well': stats},
        'visible_controls': int(vis.n_obs),
        'reference_controls': int((ev.obs['target_gene'] == 'non-targeting').sum()),
        'controls_by_well': {w: int((vis.obs['well'] == w).sum()) for w in wells},
        'control_split': split,
        'targets': int(len(pt)),
        'cells_per_target': {'median': float(pt.median()), 'min': int(pt.min()), 'max': int(pt.max())},
        'panel_overlap_targets': ['FOXK1', 'JUND', 'REL', 'RELB'],
        'per_target': {k: int(v) for k, v in per.items()},
    }
    (fx / 'manifest.json').write_text(json.dumps(man, indent=1))
    print(json.dumps({k: v for k, v in man.items() if k != 'per_target'}, indent=1), flush=True)


if __name__ == '__main__':
    main(*sys.argv[1:4])
