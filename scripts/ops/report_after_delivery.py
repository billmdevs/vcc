"""Wait for a delivery queue to finish, then print the board result against named baselines.

`deliver_sequence.py` already writes every scored member, scaled AND raw, into each `published`
receipt, so this never has to poll the scoring API for our own entries -- it watches the receipts
file and only queries the leaderboard once, for the field standings.

Waiting is on the receipts CONTENT, never on `pgrep -f <name>`: a watcher's own command line is
matched by `pgrep -f` and the loop then never exits (two such loops ran 7h26m and 6h42m on
2026-10-11 without firing, and the second silently never launched the stage behind it).

    python scripts/ops/report_after_delivery.py <queue_dir> --expect 2 --until 2026-10-12T22:30:00Z
"""
from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path
import argparse
import json
import sys
import time

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from leaderboard import fetch, rows_of                                  # noqa: E402

MEMBERS = ['pds', 'mse', 'nmae', 'fid', 'reach', 'jac']
RAW_KEY = {'pds': 'pds_cosine', 'mse': 'expr_mse_unbiased_capped_norm', 'nmae': 'de_wilcoxon_lfc_nmae',
           'fid': 'de_wilcoxon_direction_fidelity_yield_raw', 'reach': 'de_wilcoxon_direction_reach_raw',
           'jac': 'de_wilcoxon_sig_jaccard'}
# every board entry this campaign has made that a new one is read against
BASELINE = {
    'E1': {'id': 'rvIVbb8z7JfEB2sFWJye', 'overall': 0.24213, 'pds': 0.69559, 'mse': 0.33563,
           'nmae': 0.18588, 'fid': 0.00696, 'reach': 0.22605, 'jac': 0.00264},
    'E2': {'id': 'pkOKvckbs0X6xe1495Xt', 'overall': 0.24232, 'pds': 0.68165, 'mse': 0.33246,
           'nmae': 0.18815, 'fid': 0.02061, 'reach': 0.23663, 'jac': -0.0056},
    'E3': {'id': 'H4fs2YgUubzcHnlW9b9n', 'overall': 0.20839, 'pds': 0.64139, 'mse': 0.18806,
           'nmae': 0.18544, 'fid': 0.00656, 'reach': 0.22669, 'jac': 0.0022},
    'BREADTH': {'id': 'up3x6qSAnkK7LayH4c9N', 'overall': 0.25952, 'pds': 0.71280, 'mse': 0.38357,
                'nmae': 0.19957, 'fid': 0.02573, 'reach': 0.23928, 'jac': -0.00381},
    'BRLV3SHR': {'id': 'i9UowyKGAQHLF33pXT8i', 'overall': 0.27039, 'pds': 0.74101, 'mse': 0.40337,
                 'nmae': 0.20161, 'fid': 0.04735, 'reach': 0.23135, 'jac': -0.00238},
    'r20b': {'id': 'uNJootZs71wha9OxWBHs', 'overall': 0.28340, 'pds': 0.77337, 'mse': 0.43186,
             'nmae': 0.21170, 'fid': 0.04899, 'reach': 0.22942, 'jac': 0.00506},
    'r21a': {'id': 'VWVoqpgHNmNahBDMWVbb', 'overall': 0.28406, 'pds': 0.76731, 'mse': 0.44154,
             'nmae': 0.21168, 'fid': 0.04901, 'reach': 0.22975, 'jac': 0.00506},
}
TERMINAL = ('done', 'stopped', 'expired', 'cancelled', 'refused')


def now():
    return datetime.now(timezone.utc)


def receipts(path):
    if not path.exists():
        return []
    try:
        return json.loads(path.read_text())
    except (ValueError, OSError):
        return []


def main():
    p = argparse.ArgumentParser()
    p.add_argument('queue_dir', type=Path)
    p.add_argument('--expect', type=int, default=2, help='published entries to wait for')
    p.add_argument('--until', default='2026-10-12T22:30:00Z')
    p.add_argument('--against', default='E1', help='baseline each entry is read against')
    p.add_argument('--poll', type=int, default=120)
    a = p.parse_args()
    deadline = datetime.fromisoformat(a.until.replace('Z', '+00:00'))
    rpath = a.queue_dir / 'receipts.json'

    while True:
        ev = receipts(rpath)
        pub = [e for e in ev if e.get('event') == 'published']
        if len(pub) >= a.expect or any(e.get('event') in TERMINAL for e in ev):
            break
        if now() >= deadline:
            print(f'DEADLINE {a.until} reached with {len(pub)} of {a.expect} published', flush=True)
            break
        time.sleep(a.poll)

    ev = receipts(rpath)
    pub = [e for e in ev if e.get('event') == 'published']
    other = [e for e in ev if e.get('event') in TERMINAL or e.get('event') == 'stopped']
    print(f'=== {a.queue_dir.name}: {len(pub)} published ===', flush=True)
    for e in other:
        print(f'  terminal event: {e.get("event")} {e.get("reason", "")}'.rstrip(), flush=True)

    base = BASELINE.get(a.against)
    for e in pub:
        name = e.get('model_name') or f'index {e.get("index")}'
        print(f'\n--- {name}  id {e.get("entry_id")}  overall {e.get("score_avg")}')
        if base:
            d = (e.get('score_avg') or 0) - base['overall']
            print(f'    vs {a.against} ({base["overall"]}): {d:+.5f}')
        print(f'    {"member":>6s} {"scaled":>9s} {"raw":>10s} ' +
              (f'{"d_scaled":>9s}' if base else ''))
        for m in MEMBERS:
            s = e.get(f'score_{m}')
            r = e.get(RAW_KEY[m])
            ds = f'{s - base[m]:+9.5f}' if (base and s is not None) else ''
            print(f'    {m:>6s} {s if s is None else f"{s:9.5f}"} {r if r is None else f"{r:10.5f}"} {ds}')

    # one leaderboard query, for the field only
    try:
        scored = [r for r in rows_of(fetch(False)) if r.get('score_avg') is not None]
        scored.sort(key=lambda r: -float(r['score_avg']))
        mine = [(i, r) for i, r in enumerate(scored, 1) if r.get('team_id') == '2mQW33v9MRErnlHcEuiF']
        print(f'\n=== board: {len(scored)} scored teams ===', flush=True)
        if mine:
            i, r = mine[0]
            print(f'  us: rank {i}/{len(scored)}  {r.get("score_avg"):.5f}  (displayed entry {r.get("id")})')
        print(f'  {"#":>3s} {"overall":>8s} ' + ' '.join(f'{m:>8s}' for m in MEMBERS) + '  team')
        for i, r in enumerate(scored[:10], 1):
            print(f'  {i:3d} {float(r["score_avg"]):8.4f} ' +
                  ' '.join(f'{float(r.get(f"score_{m}") or 0):8.4f}' for m in MEMBERS) +
                  f'  {r.get("team_name") or r.get("team") or ""}')
    except Exception as exc:
        print(f'\nleaderboard fetch failed: {str(exc)[:300]}', flush=True)

    out = a.queue_dir / 'report.json'
    out.write_text(json.dumps({'published': pub, 'generated': now().isoformat()}, indent=1))
    print(f'\nwrote {out}', flush=True)


if __name__ == '__main__':
    main()
