"""Extract per-cell metadata from the Jiang 2025 Seurat objects without R.

Each .rds is streamed with vcc26.signatures.rds, which reads past the count
matrices, and its meta.data is written as parquet with a completion marker.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import time

from vcc26.provenance import cache_valid, complete, file_identity
from vcc26.signatures.rds import as_frame, read_rds, strings

RAW = DATA_ROOT / 'raw/jiang2025'


def extract(rds, out_dir, max_elements=5_000_000):
    rds = Path(rds)
    out = Path(out_dir) / (rds.stem + '.meta.parquet')
    identity = {'source': file_identity(rds), 'code': file_identity(__file__),
                'reader': file_identity(Path(read_rds.__code__.co_filename)), 'max_elements': max_elements}
    marker = out.with_suffix('.complete.json')
    if cache_valid(marker, identity):
        return out
    started = time.time()
    obj = read_rds(rds, max_elements=max_elements)
    classes = strings(obj.attributes.get('class'))
    if 'Seurat' not in classes:
        raise ValueError(f'{rds.name} is not a Seurat object: {classes}')
    frame = as_frame(obj.attributes['meta.data'])
    if not frame.index.is_unique:
        raise ValueError(f'{rds.name} has duplicate cell identifiers')
    frame = frame.rename_axis('cell').reset_index()
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(out, index=False)
    complete(marker, identity, [out], n_cells=len(frame), columns=list(frame.columns),
             seconds=round(time.time() - started, 1))
    print(f'[jiang] {rds.name}: {frame.shape[0]} cells, {frame.shape[1]} columns in {time.time() - started:.0f}s', flush=True)
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('files', nargs='*', type=Path)
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20260911/design_audit/jiang')
    a = p.parse_args()
    for f in a.files or sorted(RAW.glob('Seurat_object_*_Perturb_seq.rds'), key=lambda f: f.stat().st_size):
        print(extract(f, a.out), flush=True)
