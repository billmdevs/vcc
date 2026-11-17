"""Account for EVERY astrocyte view x arm x seed run. "ALL VIEWS COMPLETE" is not evidence.

For each of the 18 initial runs (3 views x 2 arms x 3 seeds), and any sensitivity runs given, report:
  * build present and CONVERGED (build_streaming.py refuses to write outside tolerance, so a
    tolerance failure is a missing/failed run, not a quiet one)
  * score present and parseable
  * FRESHNESS: score.json newer than its own build log, and newer than the arm's post-generic inputs
  * which metrics are actually scorable (raw members present) and whether the official composite was
    refused for that fixture

Valid paired results, failures and unscorable metrics are reported SEPARATELY; nothing is inferred
from a run's absence.
    astro_account.py <root> [view ...]
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import json
import sys
from pathlib import Path

MEMBERS = ['pds', 'mse', 'nmae', 'fid', 'reach', 'jac']


def mtime(p):
    p = Path(p)
    return p.stat().st_mtime if p.exists() else None


def run_state(view_dir, arm, seed):
    fx = Path(view_dir)
    blog = fx / 'logs' / ('build_%s_s%d.log' % (arm, seed))
    slog = fx / 'logs' / ('score_%s_s%d.log' % (arm, seed))
    sj = fx / 'runs' / ('%s_s%d.score.json' % (arm, seed))
    st = {'arm': arm, 'seed': seed, 'build_log': blog.exists(), 'score_json': sj.exists()}

    if blog.exists():
        txt = blog.read_text(errors='replace')
        st['tolerance_failure'] = ('is outside' in txt and 'nothing more is written' in txt)
        st['build_traceback'] = 'Traceback (most recent call last)' in txt
    else:
        st['tolerance_failure'] = st['build_traceback'] = None

    if sj.exists():
        try:
            d = json.loads(sj.read_text())
            raw = d.get('raw', {})
            st['raw'] = {k: raw.get(k) for k in MEMBERS}
            st['members_present'] = [k for k in MEMBERS if raw.get(k) is not None]
            st['members_missing'] = [k for k in MEMBERS if raw.get(k) is None]
            st['raw_only'] = d.get('raw_only')
            st['composite_refused'] = bool(d.get('bundle_refused'))
            st['refused_reason'] = (d.get('bundle_refused') or [None])[0]
            st['parse_error'] = None
        except Exception as exc:
            st['parse_error'] = repr(exc)
    else:
        st['parse_error'] = 'score.json absent'

    ms, mb = mtime(sj), mtime(blog)
    st['score_newer_than_build'] = (ms > mb) if (ms and mb) else None
    inputs = [fx / 'runs' / arm / 'dc2' / 'cell', fx / 'runs' / arm / 'call_priority']
    im = [mtime(p) for p in inputs if mtime(p)]
    st['score_newer_than_inputs'] = (ms > max(im)) if (ms and im) else None
    st['score_log'] = slog.exists()

    ok = (st['score_json'] and not st['parse_error'] and not st['tolerance_failure']
          and not st['build_traceback'] and st['score_newer_than_build'] is not False
          and st['score_newer_than_inputs'] is not False and st['members_present'])
    st['valid'] = bool(ok)
    return st


def main(root, views):
    root = Path(root)
    report, valid, failed = {}, 0, []
    for v in views:
        vd = root / v / 'pp'
        report[v] = {'exists': vd.is_dir(), 'runs': []}
        if not vd.is_dir():
            failed.append('%s: view directory missing (%s)' % (v, vd))
            continue
        gate = vd / 'logs' / 'gate.json'
        report[v]['gate'] = json.loads(gate.read_text()) if gate.exists() else None
        if report[v]['gate'] is None:
            failed.append('%s: contrast gate has not been run' % v)
        elif not report[v]['gate'].get('passed'):
            failed.append('%s: contrast GATE FAILED -- results not interpretable' % v)
        for arm in ('A0', 'A1'):
            for seed in (0, 1, 2):
                st = run_state(vd, arm, seed)
                report[v]['runs'].append(st)
                if st['valid']:
                    valid += 1
                else:
                    why = ('no score.json' if not st['score_json'] else
                           'tolerance failure' if st['tolerance_failure'] else
                           'build traceback' if st['build_traceback'] else
                           'stale score' if st['score_newer_than_build'] is False
                           or st['score_newer_than_inputs'] is False else
                           st['parse_error'] or 'no members')
                    failed.append('%s %s s%d: %s' % (v, arm, seed, why))

    print('%-6s %-4s %-4s %-7s %-9s %-7s %-6s %s'
          % ('view', 'arm', 'seed', 'scored', 'converged', 'fresh', 'valid', 'members'))
    for v, d in report.items():
        for st in d['runs']:
            print('%-6s %-4s %-4d %-7s %-9s %-7s %-6s %s'
                  % (v, st['arm'], st['seed'],
                     'yes' if st['score_json'] else 'NO',
                     'NO' if st['tolerance_failure'] else ('yes' if st['build_log'] else '-'),
                     '-' if st['score_newer_than_build'] is None
                     else ('yes' if st['score_newer_than_build'] else 'STALE'),
                     'YES' if st['valid'] else 'no',
                     ','.join(st.get('members_present', [])) or '-'))
    n_expected = 6 * len(views)
    print('\nvalid paired runs: %d of %d expected' % (valid, n_expected))
    ref = [(v, st['arm'], st['seed'], st.get('refused_reason'))
           for v, d in report.items() for st in d['runs'] if st.get('composite_refused')]
    print('official composite refused (scored on raw members only): %d run(s)' % len(ref))
    if ref:
        print('  reason (first): %s' % str(ref[0][3])[:220])
    miss = {m for v, d in report.items() for st in d['runs'] for m in st.get('members_missing', [])}
    print('unscorable members anywhere: %s' % (', '.join(sorted(miss)) or 'none'))
    print('\nfailures / gaps (%d):' % len(failed))
    for f in failed:
        print('  ! %s' % f)
    out = root / 'accounting.json'
    out.write_text(json.dumps({'views': report, 'valid': valid, 'expected': n_expected,
                               'failures': failed}, indent=1, default=str))
    print('\nwrote %s' % out)
    return 0 if valid == n_expected and not failed else 1


if __name__ == '__main__':
    r = sys.argv[1]
    vs = sys.argv[2:] or ['both', 'w1', 'w2']
    sys.exit(main(r, vs))
