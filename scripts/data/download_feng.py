"""Fetch the published iPSC screen: non-fitness counts, effect summary and all cell metadata."""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import hashlib,json,subprocess,requests
root=DATA_ROOT/'raw/feng2026';root.mkdir(parents=True,exist_ok=True)
wanted={'GenomeWideScreen_LFC_byGene.tsv.gz','00_raw_data_id_mapping.csv','scripts.zip',
        'GenomeWideScreen_NonFitnessGenes_Cell-Metadata.tsv.gz','GenomeWideScreen_NonFitnessGenes_RNA-UMI-Counts.csv.gz',
        # Small per-cell metadata for the donor design audit of the other two screens.
        'GenomeWideScreen_FitnessGenes_Cell-Metadata.tsv.gz','TargetedScreen_Cell-Metadata.tsv.gz',
        # Targeted screen counts: 444 targets x 19 lines with donor clone pairs.
        'TargetedScreen_RNA-UMI-Counts.csv.gz'}
def md5(path):
 h=hashlib.md5()
 with path.open('rb') as stream:
  while chunk:=stream.read(8*1024*1024):h.update(chunk)
 return h.hexdigest()
for article in [26819743,27989294]:
 r=requests.get(f'https://api.figshare.com/v2/articles/{article}',timeout=30);r.raise_for_status();a=r.json()
 (root/f'article_{article}.json').write_text(json.dumps(a,indent=2))
 for f in a['files']:
  if f['name'] not in wanted:continue
  dest=root/f['name']
  if dest.exists() and dest.stat().st_size==f['size'] and md5(dest)==f['computed_md5']:
   print(f'PRESENT {dest.name}',flush=True);continue
  print(f'DOWNLOAD {dest.name} {f["size"]/1e9:.3f} GB',flush=True)
  subprocess.run(['curl','--fail','--location','--retry','5','--continue-at','-','--output',str(dest),f['download_url']],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  if dest.stat().st_size!=f['size']:raise ValueError(f'Wrong size: {dest}')
  if md5(dest)!=f['computed_md5']:raise ValueError(f'Checksum mismatch: {dest}')
  print(f'VERIFIED {dest.name}',flush=True)
