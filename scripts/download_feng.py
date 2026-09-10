"""Fetch the published non-fitness iPSC screen and genome-wide effect summary."""
from pathlib import Path
import hashlib,json,subprocess,requests
root=Path.home()/'vcc-data/raw/feng2026';root.mkdir(parents=True,exist_ok=True)
wanted={'GenomeWideScreen_LFC_byGene.tsv.gz','00_raw_data_id_mapping.csv','scripts.zip',
        'GenomeWideScreen_NonFitnessGenes_Cell-Metadata.tsv.gz','GenomeWideScreen_NonFitnessGenes_RNA-UMI-Counts.csv.gz'}
for article in [26819743,27989294]:
 r=requests.get(f'https://api.figshare.com/v2/articles/{article}',timeout=30);r.raise_for_status();a=r.json()
 (root/f'article_{article}.json').write_text(json.dumps(a,indent=2))
 for f in a['files']:
  if f['name'] not in wanted:continue
  dest=root/f['name'];print(f'DOWNLOAD {dest.name} {f["size"]/1e9:.3f} GB',flush=True)
  subprocess.run(['curl','--fail','--location','--retry','5','--continue-at','-','--output',str(dest),f['download_url']],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
  if dest.stat().st_size!=f['size']:raise ValueError(f'Wrong size: {dest}')
  h=hashlib.md5()
  with dest.open('rb') as stream:
   while chunk:=stream.read(8*1024*1024):h.update(chunk)
  if h.hexdigest()!=f['computed_md5']:raise ValueError(f'Checksum mismatch: {dest}')
  print(f'VERIFIED {dest.name}',flush=True)
