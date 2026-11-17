"""Install a key-subset of PIE's `ncbi_text` knowledge source (43 GB in full) into PIE_DATA_ROOT, fetched by HTTP range.

PIE reads `ncbi_text` only for the perturbations it is asked about; the source is token-layout (`offsets.npy` gives each key's
token rows in `embeddings.npy`, 2048 x float16 per token). This fetches only the requested keys' rows, writes a self-consistent
source dir (meta keys = the subset in source order, offsets recomputed, aliases kept) where `pie` resolves the pinned
reference, and records PIE's own completion manifest, so `pie infer` uses it without downloading the full file.

    PIE_DATA_ROOT=... python scripts/data/pie_reduce_ncbi.py <keys.txt> [--extra-keys ...]   (run with the PIE env's python)
Re-running with more keys rebuilds the subset as the union with the keys already installed.
"""
from pathlib import Path
import argparse
import json
import os
import urllib.error
import urllib.request

import numpy as np

REPO, REV = 'arcinstitute/pie_sources', 'cb1aaa4e7655605bdc70a9bd77bbd62016b8c7d7'
URL = f'https://huggingface.co/datasets/arcinstitute/PIE_sources/resolve/{REV}/ncbi_text'
HEADER = 128            # npy v1.0 header of the full embeddings.npy, shape (10542533, 2048) float16
ROW = 2048 * 2


def fetch(name):
    with urllib.request.urlopen(f'{URL}/{name}') as r:
        return r.read()


def fetch_range(start, stop):
    req = urllib.request.Request(f'{URL}/embeddings.npy', headers={'Range': f'bytes={start}-{stop - 1}'})
    with urllib.request.urlopen(req) as r:
        data = r.read()
    if len(data) != stop - start:
        raise IOError(f'range {start}-{stop}: got {len(data)} bytes')
    return data


def main():
    from pie.assets import parse_hf_reference, _key_digest
    from pie.sources.contract import read_source
    from pie.utils import sha256_bytes, write_json
    p = argparse.ArgumentParser()
    p.add_argument('keys', type=Path, help='one perturbation key (gene symbol) per line')
    a = p.parse_args()
    root = Path(os.environ['PIE_DATA_ROOT']).resolve() / 'hf'
    ref = parse_hf_reference(f'hf://datasets/{REPO}@{REV}/ncbi_text')
    repo_dir = root / 'datasets' / ref.repo_id / ref.revision
    out = repo_dir / ref.subdir
    meta = json.loads(fetch('meta.json'))
    offsets = np.load(__import__('io').BytesIO(fetch('offsets.npy')))
    try:
        aliases = fetch('aliases.yaml')        # absent at the pinned revision
    except urllib.error.HTTPError:
        aliases = b''
    want = {k.strip() for k in a.keys.read_text().split() if k.strip()}
    if (out / 'meta.json').exists():
        want |= set(json.loads((out / 'meta.json').read_text())['keys'])
    alias_map = {}
    for line in aliases.decode().splitlines():
        if ':' in line:
            k, v = (x.strip().strip("'\"") for x in line.split(':', 1))
            alias_map[k] = v
    want |= {alias_map[k] for k in list(want) if k in alias_map}
    pos = {k: i for i, k in enumerate(meta['keys'])}
    rows = sorted(pos[k] for k in want if k in pos)
    print(f'{len(want)} keys requested, {len(rows)} present in ncbi_text', flush=True)
    chunks, new_offsets = [], [0]
    for r in rows:
        start, stop = int(offsets[r]), int(offsets[r + 1])
        chunks.append(np.frombuffer(fetch_range(HEADER + start * ROW, HEADER + stop * ROW), dtype=np.float16)
                      .reshape(stop - start, 2048))
        new_offsets.append(new_offsets[-1] + (stop - start))
    emb = np.concatenate(chunks) if chunks else np.zeros((0, 2048), np.float16)
    sub = dict(meta)
    sub['keys'] = [meta['keys'][r] for r in rows]
    sub['provenance'] = dict(meta['provenance'], subset={'of': f'hf://datasets/{REPO}@{REV}/ncbi_text',
                                                        'n_keys': len(rows), 'tool': 'scripts/data/pie_reduce_ncbi.py'})
    out.mkdir(parents=True, exist_ok=True)
    np.save(out / 'embeddings.npy', emb, allow_pickle=False)
    np.save(out / 'offsets.npy', np.asarray(new_offsets, dtype=np.int64), allow_pickle=False)
    if aliases:
        (out / 'aliases.yaml').write_bytes(aliases)
    (out / 'meta.json').write_text(json.dumps(sub))
    read_source(out)                                                  # PIE's own format checks
    files = [out / 'meta.json', out / 'embeddings.npy', out / 'offsets.npy'] + ([out / 'aliases.yaml'] if aliases else [])
    manifest = repo_dir / '.pie-assets' / f"{sha256_bytes(f'{ref.uri}:source'.encode())}.json"
    manifest.parent.mkdir(parents=True, exist_ok=True)
    write_json(manifest, {'reference': ref.uri, 'kind': 'source', 'meta_sha256': _key_digest(out, 'source'),
                          'sizes': {f.name: f.stat().st_size for f in files}})
    print(f'installed {len(rows)} keys, {emb.shape[0]} token rows ({emb.nbytes / 1e9:.2f} GB) at {out}', flush=True)


if __name__ == '__main__':
    main()
