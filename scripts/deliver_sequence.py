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
   "max_uploads": 2, "protect_score_at_least": 0.2,
   "expected_anchor_version": "vcc2026-valA-r4+vcc2026-valB-r4+vcc2026-valC-r4",
   "entries": [{"path": ".../submission.vcc", "sha256": "...", "model_name": "...", "description": "...",
                "only_if_previous_at_least": 0.2, "only_if_previous_below": 0.2,
                "known_score": 0.2, "known_anchor_version": "..."}]}

The two optional conditions compare against the score of the entry published most recently by this run
(the starting displayed entry's score before the first upload). The hard upload cap is at most two.
When ``protect_score_at_least`` is set, the final available slot is restricted to an artifact carrying
a deterministic ``known_score`` at least as high as both that floor and the current displayed score.
The rollback-safe pattern is therefore [one candidate, {known-best restore if candidate below best}].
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


def final_slot_is_safe(entry, last_score, protected_score, expected_anchor_version=None):
    """Only a deterministically scored artifact may consume the protected final slot."""
    if protected_score is None:
        return True
    if last_score is None:
        return False
    if (not expected_anchor_version
            or entry.get('known_anchor_version') != expected_anchor_version):
        return False
    known = entry.get('known_score')
    required = max(float(protected_score), float(last_score))
    return known is not None and float(known) >= required


def queue_policy_error(q):
    """Return a fail-closed policy error before any upload can begin."""
    max_uploads = int(q.get('max_uploads', 2))
    protected_score = q.get('protect_score_at_least')
    expected_anchor = q.get('expected_anchor_version')
    entries = q.get('entries', [])
    if max_uploads < 1 or max_uploads > 2:
        return f'invalid max_uploads={max_uploads}; production limit is 2'
    if len(entries) > max_uploads and protected_score is None:
        return 'conditional/fallback queues longer than the upload cap require protect_score_at_least'
    if protected_score is not None:
        if not expected_anchor:
            return 'protected queues require expected_anchor_version'
        floor = float(protected_score)
        restores = [e for e in entries
                    if e.get('known_score') is not None and float(e['known_score']) >= floor
                    and e.get('known_anchor_version') == expected_anchor]
        if not restores:
            return f'protected score floor {floor} has no deterministic restore artifact'
    return None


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
    start = team_entry(q['team_id'])
    last_score = None if start is None else start.get('score_avg')
    max_uploads = int(q.get('max_uploads', 2))
    protected_score = q.get('protect_score_at_least')
    expected_anchor = q.get('expected_anchor_version')
    policy_error = queue_policy_error(q)
    if policy_error:
        log('refused', reason=policy_error)
        return
    uploads = 0
    for i, e in enumerate(q['entries']):
        lo, hi = e.get('only_if_previous_at_least'), e.get('only_if_previous_below')
        if (lo is not None or hi is not None) and last_score is None:
            log('stopped', reason='conditional entry but no previous score is known', index=i)
            return
        if lo is not None and not last_score >= lo:
            log('skipped', index=i, reason=f'previous score {last_score} below {lo}')
            continue
        if hi is not None and not last_score < hi:
            log('skipped', index=i, reason=f'previous score {last_score} not below {hi}')
            continue
        if uploads >= max_uploads:
            log('stopped', reason=f'hard upload cap {max_uploads} reached', before=i)
            return
        if uploads == max_uploads - 1 and not final_slot_is_safe(
                e, last_score, protected_score, expected_anchor):
            log('skipped', index=i, reason='unsafe final slot: artifact has no sufficient known_score')
            continue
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
        if (entry is None or entry.get('id') != expected or entry.get('status') != 'published'
                or (expected_anchor and entry.get('anchor_version') != expected_anchor)):
            log('stopped', reason='team board entry is not the expected one',
                expected=expected, found=None if entry is None else entry.get('id'),
                status=None if entry is None else entry.get('status'),
                expected_anchor=expected_anchor,
                found_anchor=None if entry is None else entry.get('anchor_version'))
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
        # Scoring can queue for hours on the server (10-06: >4 h), so the client may wait until the
        # queue expires. A client-side timeout does not cancel the submission: it keeps scoring, and
        # the board poll below still picks it up.
        budget = max(600.0, (parse(q['expires_at']) - now()).total_seconds())
        try:
            out = subprocess.run(cmd, capture_output=True, text=True, timeout=budget)
        except subprocess.TimeoutExpired as exc:
            log('submit_wait_timeout', index=i, waited_s=round(budget),
                stdout=(exc.stdout or b'')[-2000:].decode('utf-8', 'replace') if isinstance(exc.stdout, bytes) else (exc.stdout or '')[-2000:])
            out = None
        if out is not None:
            log('submitted', index=i, returncode=out.returncode, stdout=out.stdout[-4000:], stderr=out.stderr[-2000:])
            if out.returncode:
                log('stopped', reason='submit returned non-zero; not continuing the sequence')
                return
        uploads += 1
        # Wait for the board to show the new entry as published, and require it to be NEW. Polls until
        # the queue expires rather than a fixed half hour, for the same reason as above.
        new = None
        while True:
            try:
                new = team_entry(q['team_id'])
            except Exception as exc:  # transient API failure: keep polling
                log('poll_error', error=str(exc)[:300])
                new = None
            if new is not None and new.get('id') != expected and new.get('status') == 'published':
                break
            if now() >= parse(q['expires_at']):
                break
            time.sleep(60)
        if new is None or new.get('id') == expected:
            log('stopped', reason='new entry not visible as published on the board before the queue expired', index=i)
            return
        if expected_anchor and new.get('anchor_version') != expected_anchor:
            log('stopped', reason='new entry used an unexpected scoring anchor', index=i,
                expected_anchor=expected_anchor, found_anchor=new.get('anchor_version'))
            return
        log('published', index=i, entry_id=new['id'], score_avg=new.get('score_avg'),
            **{k: new.get(k) for k in ('score_pds', 'score_mse', 'score_nmae', 'score_fid', 'score_reach', 'score_jac',
                                       'pds_cosine', 'expr_mse_unbiased_capped_norm', 'de_wilcoxon_lfc_nmae',
                                       'de_wilcoxon_direction_fidelity_yield_raw', 'de_wilcoxon_direction_reach_raw',
                                       'de_wilcoxon_sig_jaccard')})
        expected = new['id']
        last_score = new.get('score_avg')
    if protected_score is not None and (last_score is None or last_score < float(protected_score)):
        log('stopped', reason=f'protected score floor {protected_score} was not restored',
            last_score=last_score, uploads=uploads)
        return
    log('done')


if __name__ == '__main__':
    main()
