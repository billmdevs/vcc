"""Deliver one frozen, already-authorized entry after the official quota opens.

This is a finite local job, not an optimizer. It never changes the candidate, retries
an upload, or bypasses a limit. A newer team entry, changed artifact/helper, missing
authorization, cancellation file, or expired window stops it without submission.
"""
from pathlib import Path
from datetime import datetime,timezone
import argparse,csv,fcntl,json,shutil,subprocess,sys,time
import requests
from vcc26.provenance import atomic_json,file_identity

REPO=Path(__file__).resolve().parents[1]

def now():return datetime.now(timezone.utc)
def parse_time(s):return datetime.fromisoformat(s.replace('Z','+00:00'))

def verify_policy(policy,decision):
    if not decision.get('user_authorized') or decision.get('sequence_position')!=2:
        raise ValueError('Second submission is not authorized')
    if policy['expected_previous_entry']!=decision['first_entry_id']:
        raise ValueError('Previous entry does not match the reviewed decision')
    if parse_time(policy['expires_at'])<=parse_time(policy['not_before']):
        raise ValueError('Invalid delivery window')

def verify_file(expected):
    actual=file_identity(expected['path'])
    if actual['sha256']!=expected['sha256'] or actual['bytes']!=expected['bytes']:
        raise ValueError('Frozen file changed: '+str(expected['path']))

def verify_board(rows,team_id,expected_entry):
    own=[r for r in rows if r.get('team_id')==team_id]
    if len(own)!=1 or own[0].get('id')!=expected_entry:
        raise ValueError('Team leaderboard entry changed or cannot be verified')
    if own[0].get('status')!='published' or own[0].get('score_avg') is None:
        raise ValueError('Previous score is not published')
    scored=[r['score_avg'] for r in rows if r.get('score_avg') is not None]
    return float(own[0]['score_avg']),float(max(scored))

def limits():
    executable=Path(shutil.which('vcc')).resolve()
    interpreter=executable.read_text().splitlines()[0].removeprefix('#!')
    if not Path(interpreter).is_file():raise ValueError('Cannot resolve native VCC Python')
    code='from vcc import api,auth,config; import json; print(json.dumps(api.get_limits(config.resolve_endpoint(),auth.resolve_token(config.resolve_profile()).token)))'
    result=subprocess.run([interpreter,'-c',code],capture_output=True,text=True,timeout=60)
    if result.returncode:raise RuntimeError('Native VCC quota check failed')
    response=json.loads(result.stdout)
    if type(response.get('limit_reached')) is not bool:raise ValueError('Unrecognized quota response')
    return response['limit_reached']

def record_result(root):
    result=json.loads((root/'official_result.json').read_text())
    if result['status']!='published':return
    journal=REPO/'experiments/JOURNAL.md';table=REPO/'experiments/log.csv'
    with (root/'bookkeeping.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        rows=list(csv.DictReader(table.open()))
        if result['entry_id'] not in {r['entry_id'] for r in rows}:
            row={k:'' for k in rows[0]};row.update(date_utc=now().date().isoformat(),entry_id=result['entry_id'],lane='candidate',config_hash='deseq-confident-cpu-s09',model_desc=result['model_name'],local_tierA=.10092639297211731,board_overall=result['score_avg'],notes='Second explicitly authorized entry; frozen before waiting for official daily allowance. Local Tier-A is mean of three CPU seeds; previous board 0.1396112391.')
            for metric in ['pds','mse','jac','nmae','fid','reach']:row[metric]=result['score_'+metric]
            with table.open('a',newline='') as f:csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n').writerow(row)
        text=journal.read_text()
        marker='Queued second entry published: `'+result['entry_id']+'`'
        if marker not in text:
            with journal.open('a') as f:
                f.write('\n\n## '+now().date().isoformat()+' — second authorized entry result\n\n'+marker+'; overall **'+str(result['score_avg'])+'**, rank '+str(result['rank'])+'. Previous official overall 0.13961123914626497. Full six-metric receipt: `'+str(root/'official_result.json')+'`.\n')

def run(root):
    root=Path(root).resolve();policy=json.loads((root/'queue.json').read_text())
    decision=json.loads((root/'decision.json').read_text());verify_policy(policy,decision)
    with (root/'queue.lock').open('w') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        for key in ['artifact','helper']:verify_file(policy[key])
        if (root/'delivery.json').exists():raise ValueError('Delivery has already been attempted')
        def state(status,**extra):atomic_json(root/'queue_state.json',dict(status=status,updated_utc=now().isoformat(),**extra))
        state('waiting',not_before=policy['not_before'],expires_at=policy['expires_at'])
        next_check=parse_time(policy['not_before'])
        while now()<parse_time(policy['expires_at']):
            if (root/'CANCEL').exists():state('cancelled');return
            if now()<next_check:time.sleep(min(60,max(1,(next_check-now()).total_seconds())));continue
            try:reached=limits()
            except (RuntimeError,requests.RequestException,subprocess.TimeoutExpired):
                state('waiting',reason='Quota check unavailable');time.sleep(60);continue
            if reached:
                state('waiting',reason='Official daily limit reached');time.sleep(60);continue
            response=requests.get('https://virtualcellchallenge.org/api/leaderboard',params={'limit':1000,'get_final':'false','is_generalist':'false'},timeout=45)
            response.raise_for_status()
            own,leader=verify_board(response.json()['entries'],policy['team_id'],policy['expected_previous_entry'])
            if own>=leader:state('not_needed',reason='Previous entry now leads the published board');return
            for key in ['artifact','helper']:verify_file(policy[key])
            state('submitting',previous_overall=own,leader_overall=leader)
            with (root/'delivery.log').open('w') as log:
                result=subprocess.run([sys.executable,policy['helper']['path'],'--root',str(root),'--model',policy['model'],'--description',policy['description']],cwd=REPO,stdout=log,stderr=subprocess.STDOUT)
            if result.returncode:
                state('needs_attention',reason='Delivery/status helper stopped; no automatic upload retry',returncode=result.returncode);return
            record_result(root)
            official=json.loads((root/'official_result.json').read_text());state('completed' if official['status']=='published' else 'needs_attention',entry_id=official['entry_id'],official_status=official['status'],overall=official.get('score_avg'));return
        state('expired',reason='No submission made within the reviewed delivery window')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('root');args=parser.parse_args()
    try:run(args.root)
    except Exception as exc:
        atomic_json(Path(args.root)/'queue_state.json',dict(status='needs_attention',updated_utc=now().isoformat(),reason=type(exc).__name__+': '+str(exc)))
        raise
