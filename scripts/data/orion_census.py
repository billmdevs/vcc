"""Orion cell census by targeted gene, guide and GEM batch.

Only metadata columns are read, so the list-encoded count columns are never decoded.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse

import polars as pl

from vcc26.provenance import cache_valid, complete, file_identity
from vcc26.signatures.extract_orion import ORION


def build(out, lines=('HCT116', 'HEK293T')):
    out = Path(out)
    files = sorted(f for line in lines for f in (ORION / 'data').glob(f'{line}_Batch*.parquet'))
    identity = {'sources': [file_identity(f) for f in files], 'code': file_identity(__file__), 'lines': list(lines)}
    marker = out.with_suffix('.complete.json')
    if cache_valid(marker, identity):
        return out
    frames = []
    for i, f in enumerate(files):
        frames.append(pl.scan_parquet(f)
                      .group_by('gene_target', 'guide_target', 'sample')
                      .agg(pl.len().alias('cells'), pl.col('pass_guide_filter').sum().alias('pass_guide_filter'),
                           pl.col('total_counts').sum().alias('total_counts'))
                      .with_columns(pl.lit(f.name.split('_Batch')[0]).alias('line'))
                      .collect())
        if (i + 1) % 50 == 0:
            print(f'[census] {i + 1}/{len(files)} batches', flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    pl.concat(frames).write_parquet(out)
    complete(marker, identity, [out])
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20260911/design_audit/orion_census.parquet')
    print(build(p.parse_args().out), flush=True)
