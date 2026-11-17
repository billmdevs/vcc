"""Re-score every probe arm already on disk against the board's anchors.

No arm is re-run: each one's `score/agg_results.csv` already holds the raw members, and only
the scaling changes. That makes every experiment the campaign has run re-readable on the scale
that actually pays.
"""
from pathlib import Path
import argparse, json

from vcc26.evalx.board import read_raw, scale


def collect(root):
    for arm in sorted(Path(root).rglob('score/agg_results.csv')):
        d = arm.parent.parent
        tag = d.name
        result = d / 'result.json'
        spec = {}
        if result.exists():
            try:
                spec = json.loads(result.read_text()).get('arm', {})
            except Exception:
                spec = {}
        try:
            raw = read_raw(arm)
        except Exception as e:
            print(f'  skip {tag}: {e}')
            continue
        yield tag, spec, raw, scale(raw)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('roots', nargs='+')
    p.add_argument('--sort', default='overall')
    a = p.parse_args()
    rows = []
    for root in a.roots:
        rows.extend(collect(root))
    rows.sort(key=lambda t: -t[3][a.sort])
    print(f'{"arm":30s} {"BOARD":>8s} {"pds":>7s} {"mse":>7s} {"nmae":>7s} {"fid":>7s} {"reach":>7s} {"jac":>7s}   {"raw mse":>8s} {"raw pds":>7s}')
    for tag, spec, raw, s in rows:
        print(f'{tag[:30]:30s} {s["overall"]:+8.4f} {s["pds"]:+7.4f} {s["mse"]:+7.4f} {s["nmae"]:+7.4f} '
              f'{s["fid"]:+7.4f} {s["reach"]:+7.4f} {s["jac"]:+7.4f}   {raw["mse"]:8.4f} {raw["pds"]:7.4f}')
