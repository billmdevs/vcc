"""The v7 case in one table: every screen destination, v7 arms vs r20b (v5 end 0.3), and the pre-registered C bar.

    python scripts/eval/v7_case_table.py <select.json> <confirm.json>
"""
from __future__ import annotations

import json
import sys

import numpy as np

SP, SM = 0.95062 - 0.50161, 0.98807 - 0.03729
REF = 'r20b (v5 end 0.3)'
ARMS = ['v7 end 0.3', 'v7 end 0.4', 'v7 + v5 end 0.3']


def rows(path, label_fn):
    out = []
    for r in json.loads(open(path).read()):
        b = r['arms'][REF]
        d = {arm: {k: r['arms'][arm][k] - b[k] for k in ('pds', 'mse_off', 'mse_own')} for arm in ARMS if arm in r['arms']}
        out.append((label_fn(r), r['n_targets'], d))
    return out


def summarise(name, rs, arm):
    dp = np.array([x[2][arm]['pds'] for x in rs])
    do = np.array([x[2][arm]['mse_off'] for x in rs])
    dw = np.array([x[2][arm]['mse_own'] for x in rs])
    sc = dp.mean() / SP - do.mean() / SM
    return (f'  {name:22s} {arm:16s} pds up {int((dp > 0).sum())}/{len(rs)} {dp.mean():+.4f} | mse_off ok '
            f'{int((do <= 0).sum())}/{len(rs)} {do.mean():+.5f} | mse_own ok {int((dw <= 0).sum())}/{len(rs)} '
            f'{dw.mean():+.5f} | scaled {sc:+.4f}'), dp, do, dw, sc


def main():
    sel = rows(sys.argv[1], lambda r: r['dest'] + (' [leaky]' if r.get('leaky') else ''))
    con = rows(sys.argv[2], lambda r: r['dest'] + (' [resp300]' if r.get('kind') == 'resp' else ' [panel]'))
    print(f"{'destination':36s} {'n':>4s} | " + ' | '.join(f'{a:^34s}' for a in ARMS))
    print(f"{'':36s} {'':>4s} | " + ' | '.join(f"{'pds':>9s} {'mse_off':>11s} {'mse_own':>11s}" for _ in ARMS))
    for block, rs in (('SELECTION (S = clean; leaky reported)', sel), ('CONFIRMATION (C)', con)):
        print(f'-- {block}')
        for name, n, d in rs:
            print(f'{name:36s} {n:4d} | ' + ' | '.join(
                f"{d[a]['pds']:+9.4f} {d[a]['mse_off']:+11.5f} {d[a]['mse_own']:+11.5f}" if a in d else ' ' * 33
                for a in ARMS))
    print('\nSummaries vs r20b:')
    clean = [x for x in sel if '[leaky]' not in x[0]]
    for arm in ARMS:
        for name, rs in (('S (4 clean)', clean), ('all 7 selection', sel), ('C (6)', con), ('all 13', sel + con)):
            if all(arm in x[2] for x in rs):
                print(summarise(name, rs, arm)[0])
    _, dp, do, dw, sc = summarise('C', con, 'v7 end 0.3')
    ok = (dp > 0).sum() >= 4 and (do <= 0).sum() >= 5 and (dw <= 0).sum() >= 5 and sc > 0.003
    print(f"\nPre-registered C bar for v7 end 0.3 (pds up >= 4/6, mse_off ok >= 5/6, mse_own ok >= 5/6, scaled > +0.003): "
          f"pds {(dp > 0).sum()}/6, mse_off {(do <= 0).sum()}/6, mse_own {(dw <= 0).sum()}/6, scaled {sc:+.4f} -> "
          f"{'PASS' if ok else 'FAIL'}")


if __name__ == '__main__':
    main()
