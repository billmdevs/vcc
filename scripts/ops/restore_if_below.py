"""Watch for a pending board entry to publish, and restore the known-best artifact only if it scores below a floor.

For a delivery whose `deliver_sequence.py` run ended before its candidate was scored (e.g. the 4-hour submit wait ran out):
the candidate keeps scoring server-side, but the run's conditional restore never executes. This waits until the team's
displayed entry changes away from `--current`, records the new entry, and -- only if its score is below `--floor` --
writes a one-entry protected queue for the restore artifact and runs `deliver_sequence.py` on it (same sha256, quota,
board-identity and anchor checks). If nothing is in flight and the board has not changed, the candidate did not publish
and nothing is done. Finite: gives up at `--until`.
"""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import json
import subprocess
import sys
import time

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import deliver_sequence as d

ANCHOR = 'vcc2026-valA-r4+vcc2026-valB-r4+vcc2026-valC-r4'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--team', default='2mQW33v9MRErnlHcEuiF')
    p.add_argument('--current', required=True, help='entry id displayed while the candidate is pending')
    p.add_argument('--floor', type=float, required=True)
    p.add_argument('--restore', type=Path, required=True)
    p.add_argument('--restore-sha256', required=True)
    p.add_argument('--restore-name', required=True)
    p.add_argument('--restore-description', required=True)
    p.add_argument('--queue-dir', type=Path, required=True)
    p.add_argument('--until', required=True, help='UTC ISO time to give up')
    p.add_argument('--not-before', default=None, help='UTC ISO time to start watching (wait for an upload that starts then)')
    p.add_argument('--when', choices=['below', 'at_least'], default='below',
                   help="'below' (default): upload --restore if the new entry scores below --floor (protected restore). "
                        "'at_least': upload --restore (then a candidate) only if the new entry scores at least --floor, "
                        "unprotected, using the day's remaining slot")
    a = p.parse_args()
    a.queue_dir.mkdir(parents=True, exist_ok=True)
    log_path = a.queue_dir / 'watch.json'
    events = []

    def log(event, **kw):
        events.append({'utc': d.now().isoformat(), 'event': event, **kw})
        log_path.write_text(json.dumps(events, indent=1))
        print(json.dumps(events[-1]), flush=True)

    if d.sha256(a.restore) != a.restore_sha256:
        log('refused', reason='restore artifact sha256 mismatch')
        return
    if a.not_before:
        log('waiting', until=a.not_before)
        while d.now() < d.parse(a.not_before):
            time.sleep(min(60, max(1, (d.parse(a.not_before) - d.now()).total_seconds())))
    log('watching', current=a.current, floor=a.floor, when=a.when)
    idle = 0
    while d.now() < d.parse(a.until):
        try:
            entry = d.team_entry(a.team)
            limits = d.native(d.NATIVE_LIMITS)
        except Exception as exc:  # transient API failure: keep watching
            log('poll_error', error=str(exc)[:300])
            time.sleep(120)
            continue
        if entry is not None and entry.get('id') != a.current and entry.get('status') == 'published':
            score = entry.get('score_avg')
            log('published', entry_id=entry['id'], score_avg=score, model_name=entry.get('model_name'),
                anchor_version=entry.get('anchor_version'),
                **{k: entry.get(k) for k in ('score_pds', 'score_mse', 'score_nmae', 'score_fid', 'score_reach', 'score_jac',
                                             'pds_cosine', 'expr_mse_unbiased_capped_norm', 'de_wilcoxon_lfc_nmae',
                                             'de_wilcoxon_direction_fidelity_yield_raw', 'de_wilcoxon_direction_reach_raw',
                                             'de_wilcoxon_sig_jaccard')})
            if a.when == 'below' and (score is None or score >= a.floor):
                log('kept', reason=f'score {score} is not below the floor {a.floor}')
                return
            if a.when == 'at_least' and 'restored' in str(entry.get('model_name') or ''):
                log('skipped', reason='the new entry is a restore (the previous candidate regressed); candidate not sent')
                return
            if a.when == 'at_least' and (score is None or score < a.floor):
                log('skipped', reason=f'score {score} is below {a.floor}; candidate not sent')
                return
            if a.when == 'at_least':
                queue = {'not_before': d.now().isoformat(), 'expires_at': a.until, 'team_id': a.team,
                         'expected_entry': entry['id'], 'authorized_by': a.restore_name, 'max_uploads': 1,
                         'expected_anchor_version': ANCHOR,
                         'entries': [{'path': str(a.restore), 'sha256': a.restore_sha256, 'model_name': a.restore_name,
                                      'description': a.restore_description}]}
                err = d.queue_policy_error(queue)
                if err:
                    log('refused', reason=err)
                    return
                (a.queue_dir / 'queue.json').write_text(json.dumps(queue, indent=1))
                log('submitting_candidate', after=entry['id'], previous_score=score)
                out = subprocess.run([sys.executable, '-u', str(Path(__file__).resolve().parents[1] / 'ops' / 'deliver_sequence.py'),
                                      str(a.queue_dir)], capture_output=True, text=True)
                log('candidate_run_finished', returncode=out.returncode, stdout=out.stdout[-3000:], stderr=out.stderr[-1500:])
                return
            queue = {'not_before': d.now().isoformat(), 'expires_at': a.until, 'team_id': a.team,
                     'expected_entry': entry['id'], 'authorized_by': "Bill, 'yes please re-upload E yourself if S2 scores below 0.20358'",
                     'max_uploads': 1, 'protect_score_at_least': a.floor, 'expected_anchor_version': ANCHOR,
                     'entries': [{'path': str(a.restore), 'sha256': a.restore_sha256, 'model_name': a.restore_name,
                                  'description': a.restore_description, 'only_if_previous_below': a.floor,
                                  'known_score': a.floor, 'known_anchor_version': ANCHOR}]}
            err = d.queue_policy_error(queue)
            if err:
                log('refused', reason=err)
                return
            (a.queue_dir / 'queue.json').write_text(json.dumps(queue, indent=1))
            log('restoring', below=score)
            out = subprocess.run([sys.executable, '-u', str(Path(__file__).resolve().parents[1] / 'ops' / 'deliver_sequence.py'),
                                  str(a.queue_dir)], capture_output=True, text=True)
            log('restore_run_finished', returncode=out.returncode, stdout=out.stdout[-3000:], stderr=out.stderr[-1500:])
            return
        if limits.get('in_flight') == 0:
            idle += 1
            if idle >= 3:
                log('nothing_published', reason='no submission in flight and the board entry is unchanged',
                    board=None if entry is None else entry.get('id'))
                return
        else:
            idle = 0
        time.sleep(60)
    log('gave_up', reason='until reached')


if __name__ == '__main__':
    main()
