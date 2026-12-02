"""Astrocyte Context-E comparison: A1 (E:none:0) minus A0 (E:epithelial:0.4).

A positive board~ difference means REMOVING the epithelial generic helps on this fixture.

Pooled ("both") is the primary comparison; w1 and w2 are TECHNICAL consistency checks and are not
required to reach significance, nor counted as independent studies (the same 30 targets recur in every
view). The 26 non-panel targets are the primary panel; FOXK1/JUND/REL/RELB are reported separately.
No target is dropped for failing the reproducibility check.

Reuses prodpath/analyze.py for the scorer's own aggregation and board~ scaling (raw-only, mse clamped),
and the pre-registered paired bootstrap over targets (4,000 draws, seed 1031).

    astro_analyze.py [--out analysis_astro.json] [--boot 4000]
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import argparse
import json
import sys
from pathlib import Path

import numpy as np

B = DATA_ROOT / 'campaign/20261101/prodpath_astro'
sys.path.insert(0, str(DATA_ROOT / 'campaign/20261031/prodpath'))
import analyze as an  # noqa: E402

ORDER = an.ORDER
KEYS = list(an.MEAN) + ['expr_mse_unbiased_capped', 'expr_distance_unbiased']
OVERLAP = ['FOXK1', 'JUND', 'REL', 'RELB']
VIEWS = {'both': (0, 1, 2), 'w1': (0, 1, 2), 'w2': (0, 1, 2),
         'both_s1': (0,), 'both_s2': (0,)}
ARMS = ('A0', 'A1')


def score_dir(view, arm, seed):
    return B / view / 'pp' / 'runs' / ('%s_s%d' % (arm, seed)) / 'scorework' / 'score'


def load(view, arm, seed):
    t, M = an.per_target(score_dir(view, arm, seed))
    return t, {k: M[k] for k in KEYS}


def seed_avg(view, arm, seeds):
    got = [load(view, arm, s) for s in seeds if (score_dir(view, arm, s) / 'results.csv').exists()]
    if not got:
        return None, None, []
    ts, Ms = zip(*got)
    assert all(list(t) == list(ts[0]) for t in ts), 'target order differs between seeds'
    out = {}
    for k in KEYS:
        A = np.array([M[k] for M in Ms])
        with np.errstate(invalid='ignore'):
            out[k] = np.where(np.isfinite(A).any(axis=0), np.nanmean(A, axis=0), np.nan)
    used = [s for s in seeds if (score_dir(view, arm, s) / 'results.csv').exists()]
    return list(ts[0]), out, used


def board(M, idx, members=tuple(ORDER)):
    s = an.board_scale(an.agg(M, idx))
    return float(np.mean([s[m] for m in members]))


def members(M, idx):
    """board~ member values (raw-only, mse clamped) so each member's contribution is visible."""
    sc = an.board_scale(an.agg(M, idx))
    return {m: float(sc[m]) for m in ORDER}


def coverage(M, idx):
    """How many targets in idx actually have a finite value for each member."""
    out = {}
    for k, m in list(an.MEAN.items()) + [('expr_mse_unbiased_capped', 'mse')]:
        out[m] = int(np.isfinite(np.asarray(M[k], float)[idx]).sum())
    return out


def panel_scorable(Ms, idx):
    """A member with no finite target in idx makes the panel composite undefined, not zero."""
    bad = set()
    for arm in ARMS:
        for m, n in coverage(Ms[arm], idx).items():
            if n == 0:
                bad.add(m)
    return sorted(bad)


def contrast(Ms, idx):
    """Measured: per member, how many comparable targets actually move between the arms."""
    out = {}
    for k, m in list(an.MEAN.items()) + [('expr_mse_unbiased_capped', 'mse')]:
        a = np.asarray(Ms['A0'][k], float)[idx]
        b = np.asarray(Ms['A1'][k], float)[idx]
        ok = np.isfinite(a) & np.isfinite(b)
        out[m] = {'comparable': int(ok.sum()),
                  'changed': int((np.abs(a[ok] - b[ok]) > 0).sum()),
                  'max_abs_diff': (round(float(np.max(np.abs(a[ok] - b[ok]))), 7) if ok.any() else None)}
    return out


def ci(v):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return None
    return [round(float(np.quantile(v, .025)), 5), round(float(np.quantile(v, .975)), 5)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', type=Path, default=B / 'analysis_astro.json')
    ap.add_argument('--boot', type=int, default=4000)
    a = ap.parse_args()
    res = {'views': {}, 'missing': []}

    for view, seeds in VIEWS.items():
        Ms, used = {}, {}
        T = None
        for arm in ARMS:
            t, M, u = seed_avg(view, arm, seeds)
            if M is None:
                res['missing'].append('%s %s: no scored seed' % (view, arm))
                continue
            T = t if T is None else T
            if list(t) != list(T):
                res['missing'].append('%s %s: target order mismatch' % (view, arm))
                continue
            Ms[arm], used[arm] = M, u
        gate = B / view / 'pp' / 'logs' / 'gate.json'
        gate_passed = json.loads(gate.read_text()).get('passed') if gate.exists() else None
        if len(Ms) != 2:
            res['views'][view] = {'status': 'incomplete', 'arms_present': sorted(Ms),
                                  'gate_passed': gate_passed}
            continue

        n = len(T)
        prim = np.array([i for i, g in enumerate(T) if g not in OVERLAP])
        over = np.array([i for i, g in enumerate(T) if g in OVERLAP])
        rng = np.random.default_rng(1031)
        entry = {'status': 'ok', 'gate_passed': gate_passed, 'targets': n,
                 'seeds_used': used, 'n_primary': int(len(prim)), 'n_overlap': int(len(over))}

        # valid-target counts per member: what is actually scorable here
        entry['valid_targets'] = {
            arm: {an.MEAN[k]: int(np.isfinite(Ms[arm][k]).sum()) for k in an.MEAN} for arm in ARMS}
        entry['unscorable_members'] = sorted({an.MEAN[k] for arm in ARMS for k in an.MEAN
                                              if np.isfinite(Ms[arm][k]).sum() == 0})

        for name, idx in (('primary26', prim), ('overlap4', over), ('all30', np.arange(n))):
            if not len(idx):
                continue
            unsup = panel_scorable(Ms, idx)
            if unsup:
                entry[name] = {
                    'status': 'unscorable_as_panel', 'n_targets': int(len(idx)),
                    'members_with_no_finite_target': unsup,
                    'coverage_A0': coverage(Ms['A0'], idx), 'coverage_A1': coverage(Ms['A1'], idx),
                    'per_target': {T[i]: {m: ([round(float(np.asarray(Ms[arm][k], float)[i]), 6)
                                               if np.isfinite(np.asarray(Ms[arm][k], float)[i]) else None
                                               for arm in ARMS])
                                          for k, m in list(an.MEAN.items())
                                          + [('expr_mse_unbiased_capped', 'mse')]} for i in idx},
                    'note': 'no board~ composite is reported for this panel: a member has no finite '
                            'target here, so the mean over six members is undefined, not zero. '
                            'Per-target values are [A0, A1].'}
                continue
            full = board(Ms['A1'], idx) - board(Ms['A0'], idx)
            boots = [rng.integers(0, len(idx), len(idx)) for _ in range(a.boot)]
            draws = [board(Ms['A1'], idx[b]) - board(Ms['A0'], idx[b]) for b in boots]
            rawd = {m: float(an.agg(Ms['A1'], idx)[m] - an.agg(Ms['A0'], idx)[m]) for m in ORDER}
            sub = {'board_diff': round(full, 5), 'board_ci': ci(draws),
                   'p_le_0': round(float(np.mean(np.asarray(draws) <= 0)), 4),
                   'raw_A0': {m: round(float(an.agg(Ms['A0'], idx)[m]), 6) for m in ORDER},
                   'raw_A1': {m: round(float(an.agg(Ms['A1'], idx)[m]), 6) for m in ORDER},
                   'raw_diff': {m: round(v, 6) for m, v in rawd.items()},
                   'board_A0': round(board(Ms['A0'], idx), 5),
                   'board_A1': round(board(Ms['A1'], idx), 5),
                   'member_board_A0': {m: round(v, 6) for m, v in members(Ms['A0'], idx).items()},
                   'member_board_A1': {m: round(v, 6) for m, v in members(Ms['A1'], idx).items()},
                   'member_board_diff': {m: round(members(Ms['A1'], idx)[m]
                                                  - members(Ms['A0'], idx)[m], 6) for m in ORDER},
                   'coverage_A0': coverage(Ms['A0'], idx), 'coverage_A1': coverage(Ms['A1'], idx),
                   'contrast': contrast(Ms, idx)}
            if len(used.get('A0', [])) > 1:
                sub['per_seed'] = {}
                for s in used['A0']:
                    if s in used.get('A1', []):
                        _, M0, _ = seed_avg(view, 'A0', (s,))
                        _, M1, _ = seed_avg(view, 'A1', (s,))
                        sub['per_seed']['s%d' % s] = round(board(M1, idx) - board(M0, idx), 5)
            entry[name] = sub

        # per-target leave-one-out influence on the primary panel, every target reported
        if entry.get('primary26', {}).get('status') == 'unscorable_as_panel':
            res['views'][view] = entry
            continue
        full_p = board(Ms['A1'], prim) - board(Ms['A0'], prim)
        infl = {}
        for j, i in enumerate(prim):
            keep = np.delete(prim, j)
            infl[T[i]] = round(full_p - (board(Ms['A1'], keep) - board(Ms['A0'], keep)), 5)
        entry['per_target_influence_primary'] = dict(sorted(infl.items(), key=lambda kv: -kv[1]))
        entry['loo_min_max_primary'] = [
            round(min(full_p - v for v in infl.values()), 5),
            round(max(full_p - v for v in infl.values()), 5)]
        res['views'][view] = entry

    # ---- control-split sensitivity: same arms, same seeds, DIFFERENT control partitions ----
    def has_primary(v):
        e = res['views'].get(v, {})
        return e.get('status') == 'ok' and 'board_diff' in e.get('primary26', {})

    splits = [v for v in ('both', 'both_s1', 'both_s2') if has_primary(v)]
    if len(splits) > 1:
        vals = {v: res['views'][v]['primary26']['board_diff'] for v in splits}
        res['control_split_sensitivity'] = {
            'per_partition': vals, 'n_partitions': len(splits),
            'min': min(vals.values()), 'max': max(vals.values()),
            'spread': round(max(vals.values()) - min(vals.values()), 5),
            'all_same_sign': len({np.sign(v) for v in vals.values()}) == 1,
            'note': 'partitions differ only in which control cells are visible vs reference; '
                    'sizes identical per well. This is the control-split uncertainty that the '
                    'paired-target bootstrap holds fixed.'}
    else:
        res['control_split_sensitivity'] = {'status': 'unavailable', 'have': splits}

    # ---- does pooling conceal a reversal between wells? ----
    if all(has_primary(v) for v in ('both', 'w1', 'w2')):
        w1 = res['views']['w1']['primary26']
        w2 = res['views']['w2']['primary26']
        bo = res['views']['both']['primary26']
        disjoint = (w1['board_ci'] and w2['board_ci']
                    and (w1['board_ci'][1] < w2['board_ci'][0] or w2['board_ci'][1] < w1['board_ci'][0]))
        res['pooling_check'] = {
            'w1': w1['board_diff'], 'w2': w2['board_diff'], 'pooled': bo['board_diff'],
            'w1_ci': w1['board_ci'], 'w2_ci': w2['board_ci'], 'pooled_ci': bo['board_ci'],
            'signs_agree': bool(np.sign(w1['board_diff']) == np.sign(w2['board_diff'])),
            'cis_disjoint': bool(disjoint),
            'material_reversal': bool(disjoint and np.sign(w1['board_diff']) != np.sign(w2['board_diff'])),
            'pooled_within_well_range': bool(min(w1['board_diff'], w2['board_diff']) - 1e-9
                                             <= bo['board_diff']
                                             <= max(w1['board_diff'], w2['board_diff']) + 1e-9),
            'note': 'wells are technical replication; neither is required to resolve on its own.'}

    a.out.write_text(json.dumps(res, indent=1, default=str))
    print('=== A1 (E:none:0) minus A0 (E:epithelial:0.4); positive = removing the generic helps ===')
    for v, e in res['views'].items():
        if e.get('status') != 'ok':
            print('%-9s %s (arms present: %s)' % (v, e.get('status'), e.get('arms_present')))
            continue
        p = e['primary26']
        o = e.get('overlap4')
        print('%-9s gate=%s seeds=%s' % (v, e['gate_passed'], e['seeds_used'].get('A0')))
        if 'board_diff' not in p:
            print('    primary26 UNSCORABLE AS A PANEL: no finite target for %s'
                  % ', '.join(p['members_with_no_finite_target']))
        else:
            print('    primary26 board~ %+.5f %s  p(<=0)=%.3f   per-seed %s'
                  % (p['board_diff'], p['board_ci'], p['p_le_0'], p.get('per_seed', '-')))
            print('    member board~ diffs %s'
                  % {m: round(p['member_board_diff'][m], 5) for m in ORDER})
            print('    coverage/26 %s' % p['coverage_A0'])
            print('    moved between arms %s'
                  % {m: '%d/%d' % (p['contrast'][m]['changed'], p['contrast'][m]['comparable'])
                     for m in ORDER})
        if o and 'board_diff' in o:
            print('    overlap4  board~ %+.5f %s  (reported separately, not pooled in)'
                  % (o['board_diff'], o['board_ci']))
        elif o:
            print('    overlap4  NO COMPOSITE: %s has no finite target among the 4'
                  % ', '.join(o['members_with_no_finite_target']))
        if e['unscorable_members']:
            print('    UNSCORABLE members here: %s' % ', '.join(e['unscorable_members']))
    print('\ncontrol-split sensitivity: %s' % json.dumps(res['control_split_sensitivity'])[:400])
    if 'pooling_check' in res:
        print('pooling check: %s' % json.dumps(res['pooling_check'])[:400])
    if res['missing']:
        print('\nmissing/incomplete: %s' % '; '.join(res['missing']))
    print('\nwrote %s' % a.out)


if __name__ == '__main__':
    main()
