"""Read obs columns of a remote .h5ad through HTTP range requests, without downloading it.

h5py opens a seekable file object that fetches fixed-size blocks on demand, so only
the metadata and the requested obs arrays are transferred. Used to audit a source's
design before committing to a multi-gigabyte download.
"""
from pathlib import Path
import argparse
import io
import time

import h5py
import numpy as np
import pandas as pd
import requests

from vcc26.provenance import atomic_json

RESERVED = {'__categories', 'index', '_index'}


class RangeFile(io.RawIOBase):
    def __init__(self, url, block=4 << 20):
        self.url, self.block, self.pos, self.cache, self.fetched = url, block, 0, {}, 0
        self.session = requests.Session()
        # A presigned S3 URL is signed for GET, so HEAD comes back 403 and the signature expires
        # on a timer. Ask for one byte instead: Content-Range carries the total size, and every
        # later block re-requests the ORIGINAL url so each one picks up a fresh redirect.
        probe = self.session.get(url, headers={'Range': 'bytes=0-0'}, allow_redirects=True, timeout=60)
        probe.raise_for_status()
        if 'Content-Range' in probe.headers:
            self.size = int(probe.headers['Content-Range'].split('/')[-1])
        elif probe.status_code == 200:                      # server ignored Range
            raise IOError('server does not support range requests')
        else:
            self.size = int(probe.headers['Content-Length'])
        self.headers = {k: probe.headers.get(k) for k in ('Last-Modified', 'ETag', 'Content-Range')}

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        self.pos = {io.SEEK_SET: 0, io.SEEK_CUR: self.pos, io.SEEK_END: self.size}[whence] + offset
        return self.pos

    def _block(self, index):
        if index not in self.cache:
            start = index * self.block
            stop = min(start + self.block, self.size) - 1
            response = self.session.get(self.url, headers={'Range': f'bytes={start}-{stop}'},
                                        allow_redirects=True, timeout=300)
            if response.status_code != 206 or len(response.content) != stop - start + 1:
                raise IOError(f'Range request failed for bytes {start}-{stop}: HTTP {response.status_code}')
            self.cache[index] = response.content
            self.fetched += len(response.content)
        return self.cache[index]

    def readinto(self, buffer):
        wanted = min(len(buffer), max(self.size - self.pos, 0))
        done = 0
        while done < wanted:
            index, offset = divmod(self.pos, self.block)
            chunk = self._block(index)[offset:offset + wanted - done]
            buffer[done:done + len(chunk)] = chunk
            done += len(chunk)
            self.pos += len(chunk)
        return done


def column(group, name):
    v = group[name]
    if isinstance(v, h5py.Group):
        if 'categories' in v:
            return np.asarray(pd.Categorical.from_codes(v['codes'][:], v['categories'].asstr()[:]).astype(str))
        raise ValueError(f'Unsupported obs encoding for {name}: {dict(v.attrs)}')
    legacy = group.get('__categories')
    if legacy is not None and name in legacy:
        # anndata < 0.8 keeps integer codes in obs and category labels under __categories.
        return np.asarray(pd.Categorical.from_codes(v[:], legacy[name].asstr()[:]).astype(str))
    return v.asstr()[:] if v.dtype.kind in 'OS' else v[:]


def read_obs(url, out, columns=None):
    started = time.time()
    remote = RangeFile(url)
    with h5py.File(remote, 'r') as f:
        obs = f['obs']
        available = list(obs.keys())
        x = f['X']
        shape = x.shape if isinstance(x, h5py.Dataset) else x.attrs.get('shape', x.attrs.get('h5sparse_shape', []))
        index = obs.attrs.get('_index')
        chosen = [c for c in (columns or available) if c in available and c not in RESERVED and c != index]
        frame = pd.DataFrame({c: column(obs, c) for c in chosen})
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(out, index=False)
    atomic_json(out.with_suffix('.json'), {'url': url, 'remote_headers': remote.headers, 'available_obs': available,
                'x_shape': [int(s) for s in shape], 'columns': chosen, 'bytes_fetched': remote.fetched,
                'seconds': round(time.time() - started, 1)})
    print(f'[remote obs] {url.rsplit("/", 1)[-1]}: {frame.shape} from {remote.fetched / 1e6:.1f} MB '
          f'of {remote.size / 1e9:.2f} GB in {time.time() - started:.0f}s; obs={available}', flush=True)
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('url')
    p.add_argument('out', type=Path)
    p.add_argument('--columns', default=None, help='comma-separated obs columns; default all')
    a = p.parse_args()
    read_obs(a.url, a.out, a.columns.split(',') if a.columns else None)
