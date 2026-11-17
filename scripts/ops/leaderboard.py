"""Fetch and analyse the official leaderboard.

The web board is a JS SPA, so it cannot be scraped; `GET /api/leaderboard` returns
every scored entry with full per-member breakdowns. The token is resolved inside the
native VCC interpreter and never crosses into this process's output.
"""
from pathlib import Path
import argparse, json, shutil, subprocess, statistics, sys

MEMBERS = ['pds', 'mse', 'nmae', 'fid', 'reach', 'jac']

FETCH = '''
import json, urllib.request, urllib.parse
from vcc import auth, config
token = auth.resolve_token(config.resolve_profile()).token
q = urllib.parse.urlencode({'limit': 2000, 'get_final': %s, 'is_generalist': 'false'})
req = urllib.request.Request('https://virtualcellchallenge.org/api/leaderboard?' + q,
                             headers={'Authorization': 'Bearer ' + token})
with urllib.request.urlopen(req, timeout=60) as fh:
    print(fh.read().decode())
'''


def fetch(final=False):
    executable = Path(shutil.which('vcc')).resolve()
    interpreter = executable.read_text().splitlines()[0].removeprefix('#!')
    if not Path(interpreter).is_file():
        raise SystemExit('Cannot resolve native VCC Python')
    code = FETCH % ("'true'" if final else "'false'")
    out = subprocess.run([interpreter, '-c', code], capture_output=True, text=True, timeout=120)
    if out.returncode:
        raise SystemExit('Leaderboard fetch failed: ' + out.stderr[-2000:])
    return json.loads(out.stdout)


def rows_of(payload):
    if isinstance(payload, dict):
        for key in ('entries', 'leaderboard', 'data', 'results', 'items'):
            if isinstance(payload.get(key), list):
                return payload[key]
        raise SystemExit('Unrecognised payload keys: ' + ','.join(payload)[:300])
    return payload


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--final', action='store_true')
    p.add_argument('--top', type=int, default=15)
    p.add_argument('--save', default='')
    p.add_argument('--team', default='')
    a = p.parse_args()
    rows = rows_of(fetch(a.final))
    scored = [r for r in rows if r.get('score_avg') is not None]
    scored.sort(key=lambda r: -float(r['score_avg']))
    if a.save:
        Path(a.save).write_text(json.dumps(scored, indent=1))
    print(f'{len(rows)} entries, {len(scored)} scored')
    head = f'{"#":>3s} {"overall":>8s} ' + ' '.join(f'{m:>8s}' for m in MEMBERS) + '  team'
    print(head)
    for i, r in enumerate(scored[:a.top], 1):
        cells = ' '.join(f'{float(r.get("score_" + m) or 0):+8.4f}' for m in MEMBERS)
        print(f'{i:3d} {float(r["score_avg"]):+8.4f} {cells}  {str(r.get("team_name"))[:34]}')
    for i, r in enumerate(scored, 1):
        name = str(r.get('team_name', ''))
        if a.team and a.team.lower() in name.lower():
            cells = ' '.join(f'{float(r.get("score_" + m) or 0):+8.4f}' for m in MEMBERS)
            print(f'\nOURS rank {i}/{len(scored)}  {float(r["score_avg"]):+8.4f} {cells}  {name}')
            print('raw   ' + json.dumps({k: v for k, v in r.items() if 'raw' in k or k.startswith('metric')}))
    print('\nper-member stats over all scored entries')
    for m in MEMBERS:
        vals = [float(r.get('score_' + m) or 0) for r in scored]
        top10 = [float(r.get('score_' + m) or 0) for r in scored[:10]]
        nz = sum(1 for v in vals if abs(v) > 1e-9)
        print(f'  {m:6s} max {max(vals):+7.4f}  top10-median {statistics.median(top10):+7.4f}  '
              f'field-median {statistics.median(vals):+7.4f}  nonzero {nz}/{len(vals)}')
