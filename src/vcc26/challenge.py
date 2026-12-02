"""Challenge inputs: the scored gene axis, the panel, and released control cells."""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import json
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp

# The final phase ships a new bundle (contexts D/E/F); point VCC_CHALLENGE_DIR at it and every
# builder that goes through this module follows. Defaults to the validation bundle.
CHALLENGE = Path(os.environ.get('VCC_CHALLENGE_DIR', str(DATA_ROOT / 'challenge2026')))


def contexts():
    """Context letters of the bundle, from its manifest; the validation bundle's A/B/C otherwise."""
    manifest = CHALLENGE / 'manifest.json'
    if manifest.exists():
        values = json.loads(manifest.read_text()).get('contexts')
        if (not isinstance(values, list) or not values
                or any(not isinstance(value, str) or not value for value in values)
                or len(values) != len(set(values))):
            raise ValueError(f'{manifest}: contexts must be a nonempty list of unique strings')
        return tuple(values)
    return ('A', 'B', 'C')


def axis():
    return pd.read_csv(CHALLENGE / 'gene_names.csv').gene_name.astype(str).to_numpy()


def panel():
    return pd.read_csv(CHALLENGE / 'pert_counts.csv').target_gene.astype(str).tolist()


def controls(context):
    """Released control counts as int32 CSR with columns in gene_names.csv order."""
    with h5py.File(CHALLENGE / f'context_{context}.h5ad', 'r') as f:
        x = f['X']
        shape = tuple(int(s) for s in x.attrs['shape'])
        data = x['data'][:]
        if not np.all(data == np.floor(data)) or np.any(data < 0):
            raise ValueError('Released controls must be nonnegative integer counts')
        counts = sp.csr_matrix((data.astype(np.int32), x['indices'][:], x['indptr'][:]), shape=shape)
        index = f['var'][f['var'].attrs['_index']]
        names = index['values'].asstr()[:] if isinstance(index, h5py.Group) else index.asstr()[:]
    genes = axis()
    if len(names) != len(genes) or set(names) != set(genes):
        raise ValueError('Control genes differ from gene_names.csv')
    order = pd.Index(names).get_indexer(genes)
    return counts[:, order].tocsr()


def proportions(counts):
    total = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
    return total / total.sum()
