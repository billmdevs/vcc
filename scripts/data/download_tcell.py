"""Fetch the public genome-scale CD4+ T cell CRISPRi Perturb-seq (Zhu, Dann et al., Cell 2026).

10x Flex readout, the challenge's own chemistry. The public S3 bucket needs no
credentials. Default files: pseudobulk counts by guide/donor/condition, DE
statistics and the supplementary tables. Sizes are checked against the bucket
listing; multipart ETags are not MD5 digests, so the completion marker records a
SHA-256 instead.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import re
import subprocess

import requests

from vcc26.provenance import cache_valid, complete, file_identity

BUCKET = 'https://genome-scale-tcell-perturb-seq.s3.amazonaws.com/'
PREFIX = 'marson2025_data/'
ROOT = DATA_ROOT / 'raw/tcell_marson2025'
DEFAULT = ['data_sharing_readme.md', 'GWCD4i.pseudobulk_merged.h5ad', 'GWCD4i.DE_stats.h5ad',
           'suppl_tables/K562_comparison.suppl_table.csv', 'suppl_tables/guide_offtarget_analysis_results.csv',
           'suppl_tables/guide_kd_efficiency.suppl_table.csv', 'suppl_tables/sgrna_library_metadata.suppl_table.csv',
           'suppl_tables/sample_metadata.suppl_table.csv', 'suppl_tables/DE_stats.suppl_table.csv',
           'suppl_tables/QC_summaries_per_sample_lane.csv', 'suppl_tables/table_name_conversion.md']


def listing():
    response = requests.get(BUCKET, params={'list-type': 2, 'prefix': PREFIX}, timeout=60)
    response.raise_for_status()
    if re.search(r'<IsTruncated>true</IsTruncated>', response.text):
        raise RuntimeError('Bucket listing is truncated; add continuation handling')
    entries = re.findall(r'<Key>([^<]+)</Key>.*?<ETag>([^<]+)</ETag>.*?<Size>(\d+)</Size>', response.text)
    return {key[len(PREFIX):]: {'etag': etag.replace('&quot;', '').strip('"'), 'bytes': int(size)}
            for key, etag, size in entries}


def fetch(name, entry):
    url = BUCKET + PREFIX + name
    dest = ROOT / name
    marker = dest.with_name(dest.name + '.complete.json')
    identity = {'url': url, **entry, 'code': file_identity(__file__)}
    if cache_valid(marker, identity):
        print(f'PRESENT {name}', flush=True)
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists() or dest.stat().st_size < entry['bytes']:
        print(f'DOWNLOAD {name} {entry["bytes"] / 1e9:.2f} GB', flush=True)
        subprocess.run(['curl', '--fail', '--location', '--retry', '8', '--retry-delay', '15', '--continue-at', '-',
                        '--output', str(dest), url], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    if dest.stat().st_size != entry['bytes']:
        raise ValueError(f'Wrong size for {dest}: {dest.stat().st_size} != {entry["bytes"]}')
    complete(marker, identity, [dest])
    print(f'VERIFIED {name}', flush=True)
    return dest


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('names', nargs='*', default=DEFAULT)
    a = p.parse_args()
    available = listing()
    missing = [n for n in a.names if n not in available]
    if missing:
        raise KeyError(f'Not in bucket: {missing}')
    for name in sorted(a.names, key=lambda n: available[n]['bytes']):
        fetch(name, available[name])
