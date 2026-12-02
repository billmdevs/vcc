"""MOLM-13 Cas9-knockout screens as candidate sources (Bill's 10-31 item 6; pre-registered JOURNAL 10-31 17:14).

Builds, for one variant, (1) an atlas entry `data/atlas/<name>` in the standard format (sums.npy (2, targets, G)
on the challenge axis, halves by sha256(barcode) parity; targets.csv; measured.npy; controls.npz = NT cells) and (2) a
corpus OVERLAY `data/corpus_overlays/<name>/`: every production corpus file symlinked, plus this screen's halves
(the `build_xcontext_corpus.py` construction) and a corpus.json listing it (family MOLM13, lab = the study). The
production atlas screens and corpus are never written. Point a pipeline at the overlay with VCC_CORPUS_DIR.

Knockout trans responses are kept separate from CRISPRi own-gene predictions: the name carries the `ko_` prefix, so
`load_source` zeroes each row's own gene and every gene within 10 kb of the target's TSS, and the corpus halves written
here are zeroed the same way.

    python scripts/data/molm13_ko_sources.py --name ko_m13a_odd --study gse200201 --libs odd [--group 0|1]
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import hashlib
import json
import os
import zlib

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26 import challenge
from vcc26.atlas import ATLAS, Screen, profile
from vcc26.pooled_fusion import KO_CIS_WINDOW, KO_PREFIX, cis_window
from vcc26.provenance import complete, file_identity

DATA = DATA_ROOT
STUDY = {'gse200201': (DATA / 'campaign/20261031/molm13/gse200201_single_qc.h5ad', 'GSE200201'),
         'gse294098': (DATA / 'campaign/20261031/molm13/gse294098_single_qc.h5ad', 'GSE294098')}
CORPUS = DATA / 'corpus_xctx'
OVERLAYS = DATA / 'corpus_overlays'
MIN_CELLS = 40                                      # build_xcontext_corpus.py's --min-cells


def group_of(target):
    return zlib.crc32(target.encode()) % 2


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--name', required=True)
    p.add_argument('--study', choices=sorted(STUDY), required=True)
    p.add_argument('--libs', choices=['all', 'odd', 'even'], default='all')
    p.add_argument('--group', type=int, choices=[0, 1], default=None, help='keep only targets with crc32 % 2 == group')
    a = p.parse_args()
    if not a.name.startswith(KO_PREFIX):
        raise SystemExit(f'a knockout source must be named {KO_PREFIX}* (trans-only rule)')
    src, lab = STUDY[a.study]
    out = ATLAS / a.name
    if (out / 'complete.json').exists():
        raise SystemExit(f'{out} exists')
    out.mkdir(parents=True, exist_ok=True)
    adata = ad.read_h5ad(src)
    obs = adata.obs
    lib = obs['lib'].astype(int).to_numpy()
    ctrl = obs['control'].astype(bool).to_numpy()
    target = np.where(ctrl, 'non-targeting', obs['target'].astype(str).to_numpy())
    keep = np.ones(len(obs), bool)
    if a.libs != 'all':
        keep &= (lib % 2 == 1) if a.libs == 'odd' else (lib % 2 == 0)
    if a.group is not None:
        keep &= ctrl | np.array([group_of(t) == a.group for t in target])
    idx = np.flatnonzero(keep)
    barcodes = np.asarray(adata.obs_names.astype(str))[idx]
    target = target[idx]
    genes = challenge.axis()
    gi = {g: i for i, g in enumerate(genes)}
    symbols = np.asarray(adata.var_names.astype(str))
    col = np.array([gi.get(s, -1) for s in symbols])
    on = col >= 0
    G = sp.csr_matrix((np.ones(int(on.sum()), dtype=np.float32), (np.flatnonzero(on), col[on])),
                      shape=(len(symbols), len(genes)))
    X = sp.csr_matrix(sp.csr_matrix(adata.X[idx], dtype=np.float32) @ G)
    measured = np.zeros(len(genes), bool)
    measured[col[on]] = True
    half = np.array([int(hashlib.sha256(b.encode()).hexdigest()[:8], 16) % 2 for b in barcodes])
    names = np.array(sorted(set(target) - {'non-targeting'}) + ['non-targeting'])
    ti = {t: i for i, t in enumerate(names)}
    rows = np.array([ti[t] for t in target])
    sums = np.zeros((2, len(names), len(genes)), dtype=np.float32)
    umi = np.asarray(X.sum(axis=1)).ravel()
    for h in (0, 1):
        sel = np.flatnonzero(half == h)
        M = sp.csr_matrix((np.ones(len(sel), dtype=np.float32), (rows[sel], sel)), shape=(len(names), X.shape[0]))
        sums[h] = (M @ X).toarray()
    table = []
    for t, i in ti.items():
        ia, ib = (rows == i) & (half == 0), (rows == i) & (half == 1)
        table.append(dict(target=t, cells_a=int(ia.sum()), cells_b=int(ib.sum()),
                          umi_a=float(umi[ia].sum()), umi_b=float(umi[ib].sum())))
    np.save(out / 'sums.npy', sums)
    pd.DataFrame(table).to_csv(out / 'targets.csv', index=False)
    np.save(out / 'measured.npy', measured)
    c_idx = np.flatnonzero(target == 'non-targeting')
    rng = np.random.default_rng(20261031)
    c_idx = np.sort(rng.choice(c_idx, min(20000, len(c_idx)), replace=False))
    sp.save_npz(out / 'controls.npz', sp.csr_matrix(X[c_idx]))
    record = {'dataset': a.name, 'study': lab, 'source': file_identity(src), 'libraries': a.libs, 'group': a.group,
              'cells': int(X.shape[0]), 'targets': int(len(names) - 1), 'target_list': names[:-1].tolist(),
              'control_cells': int((target == 'non-targeting').sum()), 'measured_genes': int(measured.sum()),
              'halves': 'sha256(barcode) parity', 'modality': 'Cas9 knockout (trans-only: own gene + 10 kb cis zeroed)',
              'code': file_identity(Path(__file__).resolve())}
    (out / 'build.json').write_text(json.dumps(record, indent=1))
    complete(out / 'complete.json', record, [out / 'sums.npy', out / 'targets.csv', out / 'measured.npy',
                                             out / 'controls.npz'])
    # ---- corpus overlay: production's corpus symlinked + this screen (build_xcontext_corpus.py pass 2)
    ov = OVERLAYS / a.name
    ov.mkdir(parents=True, exist_ok=True)
    for f in CORPUS.iterdir():
        if f.name != 'corpus.json' and not (ov / f.name).exists():
            os.symlink(f, ov / f.name)
    meta = json.loads((CORPUS / 'corpus.json').read_text())
    index = {t: i for i, t in enumerate(meta['targets'])}
    s = Screen.load(a.name)
    tab = s.targets.set_index('target')
    cells = tab.cells_a + tab.cells_b
    mine = [t for t in s.targets.target if t != 'non-targeting' and cells.get(t, 0) >= MIN_CELLS and t in index]
    missing = [t for t in s.targets.target if t != 'non-targeting' and t not in index]
    gm = np.flatnonzero(s.measured)
    ctl = s.control_halves(gm)
    cprof = (profile(ctl[0]), profile(ctl[1]))
    raw = s.halves(mine, gm)
    cis = cis_window(np.array(mine), np.asarray(genes).astype(str), KO_CIS_WINDOW)
    for h in (0, 1):
        d = np.zeros((len(mine), len(genes)), dtype=np.float32)
        d[:, gm] = (profile(raw[h]) - cprof[h]).astype(np.float32)
        for r, t in enumerate(mine):
            if t in gi:
                d[r, gi[t]] = 0.0                    # own gene (as every source)
        d[cis] = 0.0                                 # knockout: trans only
        np.save(ov / f'{a.name}.h{h}.npy', d.astype(np.float16))
    np.save(ov / f'{a.name}.mask.npy', s.measured)
    pd.DataFrame({'target': mine, 'corpus_row': [index[t] for t in mine],
                  'cells': [int(cells[t]) for t in mine]}).to_csv(ov / f'{a.name}.targets.csv', index=False)
    np.save(ov / f'{a.name}.control.npy', ((cprof[0] + cprof[1]) / 2).astype(np.float32))
    meta['screens'][a.name] = {'family': 'MOLM13', 'lab': lab, 'n_targets': len(mine), 'n_genes': int(len(gm))}
    (ov / 'corpus.json').write_text(json.dumps(meta, indent=1))
    rep = {'atlas': str(out), 'overlay': str(ov), 'corpus_targets': len(mine), 'not_in_corpus_target_list': missing,
           'cells_per_target_median': float(np.median([cells[t] for t in mine])) if mine else 0,
           'cis_entries_zeroed_per_row_median': float(np.median(cis.sum(axis=1))) if len(mine) else 0}
    (out / 'overlay.json').write_text(json.dumps(rep, indent=1))
    print(json.dumps({**{k: v for k, v in record.items() if k != 'target_list'}, **rep}), flush=True)


if __name__ == '__main__':
    main()
