"""Check independently streamed guide totals against the completed target atlas."""
from vcc26.paths import DATA_ROOT
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from vcc26.provenance import atomic_json, file_identity

root = DATA_ROOT
guides = root / 'corpora/kolf2026/guides'
atlas = root / 'atlas/kolf2026'
assert (guides / 'complete.json').exists()
assert (atlas / 'complete.json').exists()
gm = pd.read_csv(guides / 'guides.csv')
gm['target'] = gm.target.replace({'NTC': 'non-targeting'})
tm = pd.read_csv(atlas / 'targets.csv')
rows = {t: i for i, t in enumerate(tm.target)}
assert set(gm.target) == set(tm.target)
codes = np.array([rows[t] for t in gm.target])
agg = sparse.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(tm), len(gm)))
assert np.array_equal(agg @ gm.cells.to_numpy(), tm.cells_a + tm.cells_b)
g = np.load(guides / 'raw.npy', mmap_mode='r')
s = np.load(atlas / 'sums.npy', mmap_mode='r')
assert g.shape[1] == s.shape[2]
assert np.array_equal(np.load(guides / 'measured.npy'), np.load(atlas / 'measured.npy'))
for start in range(0, g.shape[1], 256):
    stop = min(start + 256, g.shape[1])
    observed = agg @ g[:, start:stop].astype('float64')
    expected = s[:, :, start:stop].sum(0)
    if not np.array_equal(observed, expected):
        raise ValueError(f'Guide/target raw-count mismatch in columns {start}:{stop}')
result = dict(status='passed', guides=len(gm), target_labels=len(tm), genes=g.shape[1], cells=int(gm.cells.sum()), all_raw_counts_identical=True, cell_counts_identical=True, source_manifests=[file_identity(guides / 'complete.json'), file_identity(atlas / 'complete.json')])
atomic_json(root / 'campaign/20261001/kolf_guide_conservation.json', result)
print(json.dumps(result), flush=True)
