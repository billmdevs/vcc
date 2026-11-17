"""Submit one explicitly selected artifact, then durably record its official result."""
import argparse,json,subprocess
from pathlib import Path
from datetime import datetime,timezone
from vcc26.provenance import atomic_json,file_identity

def run(root,model,description):
    root=Path(root);artifact=root/'prediction.vcc';prep=json.loads((root/'prep.json').read_text());decision=json.loads((root/'decision.json').read_text())
    if (root/'delivery.json').exists() or (root/'entry.json').exists():
        raise FileExistsError('A delivery attempt already exists; inspect its receipt instead of resubmitting')
    if not decision.get('user_authorized'):raise ValueError('No recorded user authorization')
    if prep.get('dry_run') or not prep.get('verified_targets') or prep.get('n_cells')!=360000 or prep.get('n_genes')!=18533:raise ValueError('Invalid prep receipt')
    atomic_json(root/'delivery.json',dict(started_utc=datetime.now(timezone.utc).isoformat(),artifact=file_identity(artifact),model=model,description=description))
    with (root/'submission.json').open('w') as out,(root/'submit.log').open('w') as log:
        p=subprocess.run(['vcc','submit',str(artifact),'-m',model,'-d',description,'--json'],stdout=out,stderr=log)
    if p.returncode:
        atomic_json(root/'delivery_failure.json',dict(stage='submit',returncode=p.returncode));raise SystemExit(p.returncode)
    receipt=json.loads((root/'submission.json').read_text());entry=receipt['entry_id']
    print('UPLOADED',entry,'checksum_verified',receipt.get('md5_verified'),flush=True)
    atomic_json(root/'entry.json',dict(entry_id=entry,uploaded_utc=datetime.now(timezone.utc).isoformat()))
    with (root/'official_result.json').open('w') as out,(root/'status_wait.log').open('w') as log:
        p=subprocess.run(['vcc','status',entry,'--wait','--wait-timeout','3600','--poll-interval','15','--json'],stdout=out,stderr=log)
    if p.returncode:
        atomic_json(root/'delivery_failure.json',dict(stage='status',entry_id=entry,returncode=p.returncode));raise SystemExit(p.returncode)
    result=json.loads((root/'official_result.json').read_text());print('OFFICIAL_RESULT',json.dumps(result),flush=True)
    atomic_json(root/'result_recorded.json',dict(entry_id=entry,recorded_utc=datetime.now(timezone.utc).isoformat(),official_result=result))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',required=True);p.add_argument('--model',required=True);p.add_argument('--description',required=True);a=p.parse_args();run(a.root,a.model,a.description)
