"""Download the authors' unfiltered VIPerturb-seq genome-wide release and verify MD5."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,time
import requests
from vcc26.provenance import atomic_json
ROOT=DATA_ROOT/'raw/viperturb2026'

def download(item):
    path=ROOT/item['key'];expected=item['checksum'].removeprefix('md5:')
    if path.exists():
        with path.open('rb') as f:actual=hashlib.file_digest(f,'md5').hexdigest()
        if path.stat().st_size==item['size'] and actual==expected:return str(path)
        raise ValueError('Existing file does not match published checksum: '+str(path))
    partial=path.with_suffix(path.suffix+'.partial');start=partial.stat().st_size if partial.exists() else 0
    with requests.get(item['links']['self'],headers={'Range':f'bytes={start}-'} if start else {},stream=True,timeout=(30,120)) as r:
        r.raise_for_status()
        if start and r.status_code!=206:start=0
        mode='ab' if start else 'wb';last=time.time();n=start
        with partial.open(mode) as f:
            for block in r.iter_content(8*1024*1024):
                f.write(block);n+=len(block)
                if time.time()-last>30:print(item['key'],round(n/1e9,2),'GB',flush=True);last=time.time()
    if partial.stat().st_size!=item['size']:raise ValueError('Download size mismatch')
    with partial.open('rb') as f:actual=hashlib.file_digest(f,'md5').hexdigest()
    if actual!=expected:raise ValueError('MD5 mismatch')
    partial.replace(path);atomic_json(path.with_suffix('.verified.json'),dict(source=item['links']['self'],bytes=item['size'],md5=actual,license='CC-BY-4.0',record='https://zenodo.org/records/18460279'))
    print('VERIFIED',path.name,actual,flush=True);return str(path)

DEFAULT=['genome_wide_binA.RDS','genome_wide_binB.RDS','genome_wide_binC.RDS','genome_wide_manifest.txt']

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--files',nargs='*',default=DEFAULT,
        help='keys from the Zenodo record; default is the unfiltered genome-wide release')
    a=ap.parse_args()
    ROOT.mkdir(parents=True,exist_ok=True)
    response=requests.get('https://zenodo.org/api/records/18460279',timeout=45);response.raise_for_status();record=response.json();atomic_json(ROOT/'record.json',record)
    available={x['key'] for x in record['files']}
    missing=set(a.files)-available
    if missing:raise SystemExit('Not in record: '+', '.join(sorted(missing))+'; available: '+', '.join(sorted(available)))
    items=[x for x in record['files'] if x['key'] in set(a.files)]
    with ThreadPoolExecutor(max_workers=3) as pool:paths=list(pool.map(download,items))
    atomic_json(ROOT/('downloads.complete.json' if set(a.files)==set(DEFAULT) else 'downloads.extra.json'),
                dict(files=paths,record='https://zenodo.org/records/18460279'));print('COMPLETE',flush=True)
