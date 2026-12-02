"""Fetch the Nadig 2025 HepG2 and Jurkat CRISPRi screens from GEO (GSE264667).

GEO publishes no checksums. Completeness is checked against the server's
Content-Length; each h5ad is then opened, checked for nonnegative integer counts,
and its per-target cell counts are compared with the design audit's remote obs
read. The SHA-256 is recorded in the completion marker for provenance.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import subprocess

import h5py
import numpy as np
import pandas as pd
import requests

from vcc26.provenance import cache_valid, complete, file_identity

GEO = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264667/suppl/'
FILES = {'hepg2': 'GSE264667_hepg2_raw_singlecell_01.h5ad', 'jurkat': 'GSE264667_jurkat_raw_singlecell_01.h5ad'}
ROOT = DATA_ROOT / 'raw/nadig'
AUDIT = DATA_ROOT / 'campaign/20260911/design_audit/nadig'


def validate(path, name):
    with h5py.File(path, 'r') as f:
        obs, x = f['obs'], f['X']
        genes = pd.Categorical.from_codes(obs['gene'][:], obs['__categories/gene'].asstr()[:]).astype(str)
        if isinstance(x, h5py.Dataset):
            shape, encoding, sample = tuple(x.shape), 'dense', x[:min(50, x.shape[0])]
        else:
            shape = tuple(int(s) for s in x.attrs.get('shape', x.attrs.get('h5sparse_shape')))
            encoding, sample = str(x.attrs.get('encoding-type', x.attrs.get('h5sparse_format', 'sparse'))), x['data'][:1_000_000]
        n_genes = len(f['var'][list(f['var'].keys())[0]])
    sample = np.asarray(sample)
    if shape[0] != len(genes):
        raise ValueError(f'{name}: X has {shape[0]} rows but obs has {len(genes)} cells')
    counts = pd.Series(genes).value_counts().sort_index()
    audited = pd.read_parquet(AUDIT / f'{name}_obs.parquet', columns=['gene']).gene.value_counts().sort_index()
    if not counts.equals(audited):
        raise ValueError(f'{name}: per-target cell counts differ from the audited remote obs')
    return {'x_shape': list(shape), 'x_encoding': encoding, 'var_length': int(n_genes),
            'integer_nonnegative_sample': bool(np.all(sample == np.floor(sample)) and np.all(sample >= 0)),
            'targets': int((counts.index != 'non-targeting').sum()), 'control_cells': int(counts.get('non-targeting', 0)),
            'matches_audit_obs': True}


def fetch(name):
    url = GEO + FILES[name]
    head = requests.head(url, allow_redirects=True, timeout=60)
    head.raise_for_status()
    size = int(head.headers['Content-Length'])
    identity = {'url': url, 'bytes': size, 'last_modified': head.headers.get('Last-Modified'),
                'code': file_identity(__file__)}
    dest = ROOT / FILES[name]
    marker = dest.with_suffix('.complete.json')
    if cache_valid(marker, identity):
        print(f'PRESENT {dest.name}', flush=True)
        return dest
    ROOT.mkdir(parents=True, exist_ok=True)
    if not dest.exists() or dest.stat().st_size < size:
        print(f'DOWNLOAD {dest.name} {size / 1e9:.2f} GB', flush=True)
        subprocess.run(['curl', '--fail', '--location', '--retry', '8', '--retry-delay', '15', '--continue-at', '-',
                        '--output', str(dest), url], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if dest.stat().st_size != size:
        raise ValueError(f'Wrong size for {dest}: {dest.stat().st_size} != {size}')
    checks = validate(dest, name)
    complete(marker, identity, [dest], validation=checks)
    print(f'VERIFIED {dest.name} {checks}', flush=True)
    return dest


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('names', nargs='*', choices=sorted(FILES), default=sorted(FILES))
    for name in p.parse_args().names:
        fetch(name)
