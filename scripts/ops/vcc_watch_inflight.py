"""Bounded, read-only watcher for an in-flight VCC submission whose entry id was lost.

Why this exists: f23cf was submitted with `vcc submit --json --wait`, which prints only on a terminal
state. The client was killed before it printed, so the entry id never reached disk, and the CLI has no
list endpoint -- `vcc status` needs an ENTRY_ID. The only read-only server fact still reachable is
GET /api/cli/submissions/limits (spent / in_flight / limit_reached). This watches that.

What a limits change does and does not mean. It is an ALERT THAT REQUIRES ENTRY-LEVEL INVESTIGATION,
never proof of publication and never a resolution: `in_flight` falling to 0 is equally consistent with a
published entry, a failed entry, a cancelled entry and a server-side reclaim, and `spent` rising only
says the allowance was charged. Nothing observable here settles what happened to the entry -- only the
entry itself can, via its id. The watcher keeps running after a transition so later movement is seen too.

Logged events, one line each, append-only, flushed immediately so a killed process loses nothing:
  START / BASELINE            what is being watched and until when
  still                       no change (heartbeat, every Nth poll)
  ALERT TRANSITION            spent or in_flight moved -> investigate the entry; not a conclusion
  ERROR                       a request failed (type + message); the watcher keeps going
  ERROR-STREAK                consecutive failures, so a dead endpoint cannot look like silence
  EXPIRY-WARNING              60 / 30 / 10 minutes before the bound
  EXPIRED                     the bound was reached; says what is and is not known

The state JSON is rewritten after every poll and is the machine-readable record a later session reads:
transitions are detected BEFORE the previous reading is replaced, the last real transition is retained
with its timestamp (it does not get overwritten by subsequent unchanged polls), and request errors are
tracked separately from limits readings so neither masks the other. `alert` is the single field a waiter
can poll.

    vcc_watch_inflight.py <log> <state.json> [interval_s] [duration_s] [heartbeat_every_n]
"""
import datetime as dt
import json
import os
import sys
import time

sys.path.insert(0, '/home/billmdevs/.local/share/uv/tools/vcc-cli/lib/python3.14/site-packages')
from vcc import api, auth, config  # noqa: E402

INVESTIGATE = ('INVESTIGATE THE ENTRY: this is not proof of publication and not a resolution. '
               'in_flight 1->0 is equally consistent with published, failed, cancelled or reclaimed; '
               'spent 0->1 only means the allowance was charged. Get the entry id, run '
               '`vcc status <id>`, and check the leaderboard "Latest Submission" model name.')


def now():
    return dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def main():
    log_path, state_path = sys.argv[1], sys.argv[2]
    interval = float(sys.argv[3]) if len(sys.argv) > 3 else 300.0
    duration = float(sys.argv[4]) if len(sys.argv) > 4 else 36 * 3600.0
    hb = int(sys.argv[5]) if len(sys.argv) > 5 else 6

    log = open(log_path, 'a', buffering=1)

    def say(kind, msg):
        log.write('%s %s %s\n' % (now(), kind, msg))

    t0 = dt.datetime.now(dt.timezone.utc)
    end = t0 + dt.timedelta(seconds=duration)
    bound = end.strftime('%Y-%m-%dT%H:%M:%SZ')
    say('START', 'pid=%d interval=%.0fs bound=%s heartbeat_every=%d polls'
        % (os.getpid(), interval, bound, hb))

    profile = 'default'
    endpoint = config.resolve_endpoint(None, auth.read_profile_state(profile).get('endpoint'))
    token = auth.resolve_token(profile).token

    # --- persisted state, kept across polls -------------------------------------------------
    prev = None                 # last SUCCESSFUL limits reading
    prev_at = None
    last_transition = None      # {'at', 'from', 'to'} -- retained, never overwritten by a quiet poll
    transitions = 0
    last_error = None           # request failures, tracked separately from limits readings
    last_error_at = None
    errs = 0                    # consecutive
    errors_total = 0
    warned, i = set(), 0

    def write_state():
        try:
            with open(state_path, 'w') as f:
                json.dump({
                    'updated': now(), 'pid': os.getpid(), 'log': log_path,
                    'watcher_bound': bound, 'interval_s': interval, 'poll': i,
                    'last_limits': prev, 'last_limits_at': prev_at,
                    'last_transition': last_transition, 'transitions_total': transitions,
                    'last_error': last_error, 'last_error_at': last_error_at,
                    'consecutive_errors': errs, 'errors_total': errors_total,
                    'alert': bool(last_transition is not None or errs >= 3),
                    'note': 'alert=true means a limits transition or an error streak was seen. A '
                            'transition requires ENTRY-LEVEL investigation; it never establishes that '
                            'the submission was published, failed, or counted.',
                }, f, indent=1)
        except Exception as exc:
            say('ERROR', 'could not write state file: %r' % (exc,))

    while dt.datetime.now(dt.timezone.utc) < end:
        left = (end - dt.datetime.now(dt.timezone.utc)).total_seconds() / 60.0
        for mins in (60, 30, 10):
            if left <= mins and mins not in warned:
                warned.add(mins)
                say('EXPIRY-WARNING', 'this watcher stops in ~%d min (at %s); restart it or hand the '
                                      'watch over before then' % (mins, bound))
        try:
            d = api.get_limits(endpoint, token)
            cur = {'spent': d.get('spent'), 'limit': d.get('limit'),
                   'in_flight': d.get('in_flight'),
                   'limit_reached': d.get('limit_reached'),
                   'accepting_submissions': d.get('accepting_submissions')}
            errs = 0
            # detect the change BEFORE prev is replaced
            if prev is None:
                say('BASELINE', json.dumps(cur))
            elif cur != prev:
                transitions += 1
                last_transition = {'at': now(), 'from': prev, 'to': cur}
                say('ALERT TRANSITION', '%s -> %s | %s' % (json.dumps(prev), json.dumps(cur), INVESTIGATE))
            elif i % hb == 0:
                say('still', json.dumps(cur))
            prev, prev_at = cur, now()
        except Exception as exc:                      # keep watching through any failure
            errs += 1
            errors_total += 1
            last_error = '%s: %s' % (type(exc).__name__, str(exc)[:200])
            last_error_at = now()
            say('ERROR', '%s (consecutive=%d, total=%d)' % (last_error, errs, errors_total))
            if errs in (3, 10, 30):
                say('ERROR-STREAK', '%d consecutive failures -- the endpoint or the token may be the '
                                    'problem, not the submission' % errs)

        write_state()
        i += 1
        slept = 0.0
        while slept < interval and dt.datetime.now(dt.timezone.utc) < end:
            time.sleep(min(5.0, interval - slept))
            slept += 5.0

    say('EXPIRED', 'bound %s reached after %d polls, %d transition(s), %d error(s). The submission '
                   'state is UNRESOLVED either way: a transition would still require entry-level '
                   'investigation, and no transition means only that the allowance counters did not '
                   'move. Next: restart this watcher, and chase the entry id from the organizers -- '
                   'it cannot be recovered locally.' % (bound, i, transitions, errors_total))
    write_state()


if __name__ == '__main__':
    main()
