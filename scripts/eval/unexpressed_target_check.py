"""Is 'no response' the right prediction when the perturbed gene is not expressed? (10-21, before the final phase)

CRISPRi represses transcription at the target's promoter: if the cell line does not express the target, there is
nothing to knock down -- unless the guide also silences an expressed gene within ~10 kb (shared or bidirectional
promoters). For such a target the scorer's reference DE set (own gene excluded) should be EMPTY, and
`de_sig_jaccard` then scores a silent prediction 1.0 where our 4,000 calls score 0.

Measured on every screen with an official Wilcoxon DE table: per target, its control CPM in that screen's own
non-targeting cells, whether any gene within 10 kb is expressed, and whether its reference set is empty.

Repaired 10-21 (missing-gene error): the first version read a gene the screen never measured as CPM 0, i.e. as
"unexpressed", and an unmeasured or unannotated neighbour as "not expressed". The Replogle screens keep only ~8k
expressed genes, so their entire "CPM < 0.1" group was unmeasured targets. Now: a target whose own gene is unmeasured
is its own bin (expression unknown); a neighbour counts as "not expressed" only when it was measured; a target with an
unmeasured neighbour and no expressed measured one, or with no TSS annotation, is "neighbour unknown"; and the pooled
conclusion uses only screens that measure (nearly) the whole axis, like the D/E/F evaluation does.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import sys

import numpy as np
import polars as pl
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from cis_boost_effects import ANN, neighbours  # noqa: E402
import pandas as pd  # noqa: E402

SIG = DATA_ROOT / 'signatures'
TABLES = {'orion_hct116': 'xatlas_hct116', 'orion_hek293t': 'xatlas_hek293t', 'replogle_k562_gwps': 'replogle_k562_gwps',
          'replogle_k562_essential': 'replogle_k562_essential', 'replogle_rpe1': 'replogle_rpe1',
          'vcc2025_h1_full': 'vcc2025_h1'}


FULL_AXIS = 17_000      # a screen counts as whole-transcriptome when it measures at least this many axis genes


def main():
    axis = challenge.axis().astype(str)
    gidx = {g: i for i, g in enumerate(axis)}
    annotated = set(pd.read_csv(ANN, sep='\t')['gene_name'].astype(str))
    rows, per_screen = [], []
    for screen, tag in TABLES.items():
        measured = np.load(ATLAS / screen / 'measured.npy').astype(bool)
        z = np.load(ATLAS / screen / 'controls.npz')
        X = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
        lib = np.maximum(np.asarray(X.sum(axis=1)).ravel(), 1)
        cpm = np.asarray(X.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
        lf = pl.scan_parquet(SIG / f'{tag}.de.parquet')
        tested = lf.select('target').unique().collect()['target'].to_list()
        nsig = (lf.filter(pl.col('sig') & (pl.col('gene') != pl.col('target'))).group_by('target').len().collect())
        n = dict(zip(nsig['target'].to_list(), nsig['len'].to_list()))
        targets = [t for t in tested if t in gidx and t != 'non-targeting']
        ti = np.array([gidx[t] for t in targets])
        own = cpm[ti]
        own_measured = measured[ti]
        nb = neighbours(targets, axis, 10_000)
        nb_expr = (nb & measured[None, :] & (cpm[None, :] >= 1.0)).any(axis=1)
        nb_unmeasured = (nb & ~measured[None, :]).any(axis=1)
        has_ann = np.array([t in annotated for t in targets])
        nb_status = np.where(nb_expr, 'expressed neighbour',
                             np.where(has_ann & ~nb_unmeasured, 'no expressed neighbour', 'neighbour unknown'))
        empty = np.array([n.get(t, 0) == 0 for t in targets])
        full = int(measured.sum()) >= FULL_AXIS
        m = ~own_measured
        if m.any():
            rows.append({'screen': screen, 'full_axis': full, 'target_cpm': 'own gene unmeasured',
                         'neighbour': 'any', 'targets': int(m.sum()), 'empty_share': float(empty[m].mean())})
        for lo, hi, label in ((0, 0.1, 'CPM < 0.1'), (0.1, 1, 'CPM 0.1-1'), (1, 5, 'CPM 1-5'), (5, np.inf, 'CPM >= 5')):
            m = own_measured & (own >= lo) & (own < hi)
            for nbl in ('no expressed neighbour', 'neighbour unknown', 'expressed neighbour'):
                mm = m & (nb_status == nbl)
                if mm.sum():
                    rows.append({'screen': screen, 'full_axis': full, 'target_cpm': label, 'neighbour': nbl,
                                 'targets': int(mm.sum()), 'empty_share': float(empty[mm].mean())})
        cand = own_measured & (own < 1) & (nb_status == 'no expressed neighbour')
        expr = own_measured & (own >= 5)
        per_screen.append({'screen': screen, 'measured_genes': int(measured.sum()), 'full_axis': full,
                           'targets': len(targets), 'own_unmeasured': int((~own_measured).sum()),
                           'no_ann': int((~has_ann).sum()), 'empty_overall': float(empty.mean()),
                           'candidates': int(cand.sum()),
                           'candidate_empty': float(empty[cand].mean()) if cand.any() else float('nan'),
                           'expressed_empty': float(empty[expr].mean()) if expr.any() else float('nan')})
        print(per_screen[-1], flush=True)
    df = pl.DataFrame(rows)
    out = DATA_ROOT / 'campaign/20261021/unexpressed_target_check_repaired.csv'
    df.write_csv(out)
    print(pl.DataFrame(per_screen))
    full = df.filter(pl.col('full_axis'))
    print('whole-transcriptome screens only:')
    print(full.group_by(['target_cpm', 'neighbour']).agg(pl.col('targets').sum(),
          (pl.col('empty_share') * pl.col('targets')).sum().alias('w')).with_columns(
          (pl.col('w') / pl.col('targets')).alias('empty_share')).drop('w').sort(['target_cpm', 'neighbour']))
    print('wrote', out)


if __name__ == '__main__':
    main()
