"""Summaries of a pooled-channel screen over view subsets (Bill's 10-31 item 5; pre-registered JOURNAL 10-31 17:04).

Reads the per-target components a screen saves (`panel_screen_codep.py --save-components`, `panel_screen_v8.py`):
per view the reference's den_t and s_off, and per arm the pds rows and the own / cross mse terms. Rebuilds every view's
scaled difference (dpds / SP - dmse / SM, mse at the reference's fitted scale) and the screen's own bootstrap draws
(numpy default_rng(1031), `boot` resamples of the targets per view, views in the saved order), then summarises:
  * all views (must reproduce the screen's own summary when --json is given: a check that can fail);
  * the non-leaky views (the orion_hct116 / orion_hek293t / replogle_k562_gwps PANEL select views out);
  * panel vs responder-selected views (non-leaky);
  * biological contexts (non-leaky; views of one context averaged first, then contexts averaged), with the number of
    contexts above 0 and below -0.002 -- repeated contexts (two KOLF, two TeloHAEC, two H1, two K562 views) no longer
    count twice.
    python scripts/eval/pooled_view_summary.py <components.npz> [--json <screen json>] [--out <json>]
"""
from __future__ import annotations

import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import numpy as np

SP, SM = 0.95062 - 0.50161, 0.98807 - 0.03729          # board anchor spans (pds, mse), as the screens
LEAKY_SELECT = {'orion_hct116', 'orion_hek293t', 'replogle_k562_gwps'}
CONTEXT = {'kolf2026': 'KOLF', 'telohaec_schnitzler': 'TELOHAEC', 'whitehead_h1': 'H1', 'vcc2025_h1_full': 'H1',
           'viperturb_k562_filtered': 'K562', 'replogle_k562_gwps': 'K562', 'orion_hct116': 'HCT116',
           'orion_hek293t': 'HEK293T'}


def load(path):
    z = np.load(path, allow_pickle=False)
    meta = json.loads(str(z['meta']))
    boot = int(z['boot'][0])
    views = []
    for vi, m in enumerate(meta):
        arms = sorted({k.split('__')[1] for k in z.files if k.startswith(f'{vi}__') and k.count('__') == 2})
        v = dict(m, den=z[f'{vi}__den_t'], s_off=float(z[f'{vi}__s_off'][0]),
                 arms={a: (z[f'{vi}__{a}__pr'], z[f'{vi}__{a}__own'], z[f'{vi}__{a}__cross']) for a in arms})
        v['leaky'] = m['regime'] == 'select' and m['dest'] in LEAKY_SELECT
        v['context'] = CONTEXT[m['dest']]
        views.append(v)
    return views, boot


def diff(v, name, ii):
    pr1, o1, c1 = (x[ii] for x in v['arms'][name])
    pr0, o0, c0 = (x[ii] for x in v['arms']['ref'])
    dt, s = v['den'][ii].sum(), v['s_off']
    m1 = (o1.sum() * s ** 2 - 2 * s * c1.sum() + dt) / dt
    m0 = (o0.sum() * s ** 2 - 2 * s * c0.sum() + dt) / dt
    return (pr1.mean() - pr0.mean()) / SP - (m1 - m0) / SM, pr1.mean() - pr0.mean()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('components', type=Path)
    p.add_argument('--json', type=Path, default=None, help="the screen's own output: its numbers must reproduce")
    p.add_argument('--out', type=Path, default=None)
    a = p.parse_args()
    views, boot = load(a.components)
    rng = np.random.default_rng(1031)
    idx = [[rng.integers(0, v['den'].size, v['den'].size) for _ in range(boot)] for v in views]
    arms = [x for x in views[0]['arms'] if x != 'ref']
    full, draws = {}, {}
    for name in arms:
        full[name] = np.array([diff(v, name, np.arange(v['den'].size)) for v in views])        # (views, 2)
        draws[name] = np.array([[diff(v, name, ii)[0] for ii in idx[k]] for k, v in enumerate(views)])  # (views, boot)
    if a.json is not None:
        ref = json.loads(a.json.read_text())
        for k, (v, r) in enumerate(zip(views, ref['views'])):
            for name in arms:
                if not np.isclose(full[name][k, 0], r['arms'][name]['scaled'], rtol=1e-9, atol=1e-12):
                    raise SystemExit(f"{v['view']} {name}: scaled {full[name][k, 0]} != screen {r['arms'][name]['scaled']}")
        for name in arms:
            s = ref['summary'][name]
            ci = [float(np.quantile(draws[name].mean(axis=0), q)) for q in (0.025, 0.975)]
            if not (np.isclose(full[name][:, 0].mean(), s['mean_scaled']) and np.allclose(ci, s['ci'])):
                raise SystemExit(f'{name}: 13-view summary does not reproduce ({full[name][:, 0].mean()}, {ci} vs {s})')
        print('check: per-view values and the screen summary reproduce exactly', flush=True)

    def summarise(sel, by_context=False):
        out = {}
        for name in arms:
            if by_context:
                ctxs = sorted({views[k]['context'] for k in sel})
                groups = [[k for k in sel if views[k]['context'] == c] for c in ctxs]
                per = np.array([full[name][g, 0].mean() for g in groups])
                dp = np.array([full[name][g, 1].mean() for g in groups])
                dr = np.mean([draws[name][g].mean(axis=0) for g in groups], axis=0)
                labels = ctxs
            else:
                per, dp, dr = full[name][sel, 0], full[name][sel, 1], draws[name][sel].mean(axis=0)
                labels = [views[k]['view'] for k in sel]
            out[name] = {'mean_scaled': round(float(per.mean()), 6),
                         'ci': [round(float(np.quantile(dr, q)), 6) for q in (0.025, 0.975)],
                         'units': len(per), 'gt0': int((per > 0).sum()), 'lt_m0002': int((per < -0.002).sum()),
                         'mean_dpds': round(float(dp.mean()), 6),
                         'per_unit': {l: round(float(x), 5) for l, x in zip(labels, per)}}
        return out

    allv = list(range(len(views)))
    clean = [k for k in allv if not views[k]['leaky']]
    res = {'views': [{'view': v['view'], 'leaky': v['leaky'], 'context': v['context'], 'kind': v['kind'],
                      'n_targets': int(v['den'].size),
                      'arms': {n: {'scaled': round(float(full[n][k, 0]), 6), 'dpds': round(float(full[n][k, 1]), 6),
                                   'ci': [round(float(np.quantile(draws[n][k], q)), 6) for q in (0.025, 0.975)]}
                               for n in arms}} for k, v in enumerate(views)],
           'all_views': summarise(allv),
           'non_leaky_views': summarise(clean),
           'non_leaky_panel_views': summarise([k for k in clean if views[k]['kind'] == 'panel']),
           'non_leaky_responder_views': summarise([k for k in clean if views[k]['kind'] != 'panel']),
           'non_leaky_contexts': summarise(clean, by_context=True)}
    bar = {}
    for name in arms:
        cx = res['non_leaky_contexts'][name]
        bar[name] = {'context_mean_gt0_ci_excludes0': cx['mean_scaled'] > 0 and cx['ci'][0] > 0,
                     'contexts_below_m0002_le1': cx['lt_m0002'] <= 1, 'mean_dpds_not_negative': cx['mean_dpds'] >= 0}
        bar[name]['passes'] = all(bar[name].values())
    res['bar_10_31_17_04'] = bar
    if a.out is not None:
        a.out.write_text(json.dumps(res, indent=1))
    for block in ('all_views', 'non_leaky_views', 'non_leaky_panel_views', 'non_leaky_responder_views',
                  'non_leaky_contexts'):
        print(f'\n== {block}')
        for name, s in res[block].items():
            print(f"  {name:10s} mean {s['mean_scaled']:+.5f} CI [{s['ci'][0]:+.5f}, {s['ci'][1]:+.5f}]  "
                  f">0 {s['gt0']}/{s['units']}  <-0.002 {s['lt_m0002']}  dpds {s['mean_dpds']:+.5f}")
    print('\nbar (pre-registered 10-31 17:04):', json.dumps(bar))


if __name__ == '__main__':
    main()
