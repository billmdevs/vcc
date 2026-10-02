"""Deliver an already-authorized sequence of frozen entries once the daily quota opens.

Finite and conservative: it never edits a candidate, never retries an upload, and never
bypasses a limit. Before EACH upload it re-checks that the artifact's sha256 is unchanged, that
the official quota is open, and that the team's displayed board entry is still the one this
sequence expects (so a submission made meanwhile by another session stops it rather than being
doubled). A CANCEL file in the queue directory, an expired window, or any unexpected state stops
it without submitting. Receipts go to <queue>/receipts.json.

queue.json:
  {"not_before": "2026-10-03T00:00:30Z", "expires_at": "2026-10-03T22:00:00Z",
   "team_id": "...", "expected_entry": "<entry id displayed before the first upload>",
   "entries": [{"path": ".../submission.vcc", "sha256": "...", "model_name": "...", "description": "..."}]}
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import json
import shutil
import subprocess
import time

NATIVE_LIMITS = ('from vcc import api,auth,config; import json; '
                 'print(json.dumps(api.get_limits(config.resolve_endpoint(),'
                 'auth.resolve_token(config.resolve_profile()).token)))')
NATIVE_BOARD = ('import json, urllib.request, urllib.parse\n'
                'from vcc import auth, config\n'
                'token = auth.resolve_token(config.resolve_profile()).token\n'
                "q = urllib.parse.urlencode({'limit': 2000, 'get_final': 'false', 'is_generalist': 'false'})\n"
                "req = urllib.request.Request('https://virtualcellchallenge.org/api/leaderboard?' + q,"
                " headers={'Authorization': 'Bearer ' + token})\n"
                'print(urllib.request.urlopen(req, timeout=60).read().decode())\n')


def now():
    return datetime.now(timezone.utc)


def parse(t):
    return datetime.fromisoformat(t.replace('Z', '+00:00'))


def native(code, timeout=120):
    exe = Path(shutil.which('vcc')).resolve()
    interp = exe.read_text().splitlines()[0].removeprefix('#!')
    out = subprocess.run([interp, '-c', code], capture_output=True, text=True, timeout=timeout)
    if out.returncode:
        raise RuntimeError(out.stderr[-1500:])
    return json.loads(out.stdout)


def team_entry(team_id):
    payload = native(NATIVE_BOARD)
    rows = payload if isinstance(payload, list) else next(v for v in payload.values() if isinstance(v, list))
    own = [r for r in rows if r.get('team_id') == team_id]
    return own[0] if len(own) == 1 else None


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 24), b''):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('queue_dir', type=Path)
    a = p.parse_args()
    root = a.queue_dir.resolve()
    q = json.loads((root / 'queue.json').read_text())
    receipts_path = root / 'receipts.json'
    receipts = json.loads(receipts_path.read_text()) if receipts_path.exists() else []

    def log(event, **kw):
        receipts.append({'utc': now().isoformat(), 'event': event, **kw})
        receipts_path.write_text(json.dumps(receipts, indent=1))
        print(json.dumps(receipts[-1]), flush=True)

    if any(r['event'] == 'submitted' for r in receipts):
        log('refused', reason='this queue already submitted; a queue is single-use')
        return
    while now() < parse(q['not_before']):
        if (root / 'CANCEL').exists():
            log('cancelled')
            return
        time.sleep(min(60, max(1, (parse(q['not_before']) - now()).total_seconds())))
    expected = q['expected_entry']
    for i, e in enumerate(q['entries']):
        if (root / 'CANCEL').exists():
            log('cancelled', before=i)
            return
        if now() >= parse(q['expires_at']):
            log('expired', before=i)
            return
        if sha256(e['path']) != e['sha256']:
            log('stopped', reason='artifact changed', path=e['path'])
            return
        entry = team_entry(q['team_id'])
        if entry is None or entry.get('id') != expected or entry.get('status') != 'published':
            log('stopped', reason='team board entry is not the expected one',
                expected=expected, found=None if entry is None else entry.get('id'),
                status=None if entry is None else entry.get('status'))
            return
        waited = 0
        while native(NATIVE_LIMITS).get('limit_reached') is not False:
            if now() >= parse(q['expires_at']) or (root / 'CANCEL').exists():
                log('stopped', reason='quota closed until expiry or cancelled', before=i)
                return
            time.sleep(120)
            waited += 120
        log('submitting', index=i, path=e['path'], model_name=e['model_name'], quota_wait_s=waited)
        cmd = ['vcc', '--json', 'submit', e['path'], '-m', e['model_name'], '--wait', '--poll-interval', '15']
        if e.get('description'):
            cmd += ['-d', e['description']]
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=4 * 3600)
        log('submitted', index=i, returncode=out.returncode, stdout=out.stdout[-4000:], stderr=out.stderr[-2000:])
        if out.returncode:
            log('stopped', reason='submit returned non-zero; not continuing the sequence')
            return
        # Wait for the board to show the new entry as published, and require it to be NEW.
        new = None
        for _ in range(60):
            new = team_entry(q['team_id'])
            if new is not None and new.get('id') != expected and new.get('status') == 'published':
                break
            time.sleep(30)
        if new is None or new.get('id') == expected:
            log('stopped', reason='new entry not visible as published on the board', index=i)
            return
        log('published', index=i, entry_id=new['id'], score_avg=new.get('score_avg'),
            **{k: new.get(k) for k in ('score_pds', 'score_mse', 'score_nmae', 'score_fid', 'score_reach', 'score_jac',
                                       'pds_cosine', 'expr_mse_unbiased_capped_norm', 'de_wilcoxon_lfc_nmae',
                                       'de_wilcoxon_direction_fidelity_yield_raw', 'de_wilcoxon_direction_reach_raw',
                                       'de_wilcoxon_sig_jaccard')})
        expected = new['id']
    log('done')


if __name__ == '__main__':
    main()
