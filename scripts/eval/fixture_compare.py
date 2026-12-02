"""Paired fixture comparisons for the 10-22 experiments (DH1 / LG1 / DM4), as reported in the JOURNAL.

scaled = the harness's board-unit values (scale_scores), raw = scorer values; target-weighted means over fixtures.

    python scripts/eval/fixture_compare.py dh1 | lg1 | dm4
"""
import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
import csv
import json
import sys
from pathlib import Path

import numpy as np

OUT = DATA_ROOT / 'campaign/20261021/de_cal'
M = ('overall', 'pds', 'mse', 'nmae', 'fid', 'reach', 'jac')
RAW = ('pds', 'mse', 'nmae', 'fid', 'reach', 'jac')
N = {'H1': 97, 'HEPG2': 42, 'JURKAT': 20, 'JURKAT32': 32, 'RPE1': 128, 'HEK293T': 87, 'K562': 128}
PER_TARGET = {'pds_cosine': 'pds', 'expr_mse_unbiased_capped_norm': 'mse', 'de_wilcoxon_lfc_nmae': 'nmae',
              'de_wilcoxon_direction_fidelity_yield_raw': 'fid', 'de_wilcoxon_direction_reach_raw': 'reach',
              'de_wilcoxon_sig_jaccard': 'jac'}


def res(tag):
    p = OUT / f'results_{tag}.json'
    return json.loads(p.read_text()) if p.exists() else {}


def sfx(seed):
    return '' if seed == 0 else f'@s{seed}'


def show(title, pairs, groups):
    """pairs: {ctx: [(cand_result, base_result) per seed]}; groups: {name: [ctx...]} for target-weighted means."""
    print(f'\n### {title}')
    means = {}
    for ctx, rows in pairs.items():
        ok = [(c, b) for c, b in rows if c and b]
        if not ok:
            print(f'{ctx:9s} (missing)')
            continue
        for i, (c, b) in enumerate(ok):
            print(f'{ctx:9s} s{i} ' + ' '.join(f'{m} {c[m] - b[m]:+.5f}' for m in M)
                  + ' | raw ' + ' '.join(f'{m} {c["raw"][m] - b["raw"][m]:+.5f}' for m in RAW)
                  + f' | calls {c.get("calls")}')
        d = {m: float(np.mean([c[m] - b[m] for c, b in ok])) for m in M}
        means[ctx] = (d, len(ok))
        print(f'{ctx:9s} mean({len(ok)} seeds) ' + ' '.join(f'{m} {d[m]:+.5f}' for m in M))
    for name, ctxs in groups.items():
        have = [x for x in ctxs if x in means]
        if not have:
            continue
        w = np.array([N[x] for x in have], dtype=float)
        tw = {m: float(np.dot(w, [means[x][0][m] for x in have]) / w.sum()) for m in M}
        print(f'  target-weighted {name} over {have}: ' + ' '.join(f'{m} {tw[m]:+.5f}' for m in M))
    return means


def per_target(ctx, cand_dir, base_dir):
    def read(d):
        out = {}
        with open(OUT / ctx / d / 'score' / 'results.csv') as f:
            for r in csv.DictReader(f):
                if r['metric'] in PER_TARGET:
                    out.setdefault(r['perturbation'], {})[PER_TARGET[r['metric']]] = float(r['value'])
        return out
    return read(cand_dir), read(base_dir)


def dh1():
    r = res('dh')
    pairs = {ctx: [(r.get(f'{ctx}_dh1/cand2_nblib{sfx(s)}'), r.get(f'{ctx}_dh0/cand2_nblib{sfx(s)}')) for s in (0, 1)]
             for ctx in ('H1', 'HEPG2', 'JURKAT')}
    show('DH1: dead-head fallback (dh1) vs silent incumbent rows (dh0); 20% of targets simulated dead', pairs,
         {'H1+HepG2 (bar)': ['H1', 'HEPG2'], 'all three': ['H1', 'HEPG2', 'JURKAT']})
    print('\nper-target raw deltas, dead subset vs the rest (mean over seeds):')
    for ctx in ('H1', 'HEPG2', 'JURKAT'):
        meta = json.loads((OUT / ctx / 'heads_dh1.json').read_text())
        dead = set(meta['dead_targets'])
        acc = {'dead': {m: [] for m in RAW}, 'rest': {m: [] for m in RAW}}
        for s in (0, 1):
            tail = '' if s == 0 else f'_s{s}'
            try:
                c, b = per_target(ctx, f'cand2_nblib_dh1{tail}', f'cand2_nblib_dh0{tail}')
            except FileNotFoundError:
                continue
            for t in c:
                if t not in b:
                    continue
                g = 'dead' if t in dead else 'rest'
                for m in RAW:
                    if m in c[t] and m in b[t]:
                        acc[g][m].append(c[t][m] - b[t][m])
        for g in ('dead', 'rest'):
            n = len(acc[g]['pds']) // 2 if acc[g]['pds'] else 0
            print(f'  {ctx:7s} {g:4s} n~{n:3d} ' + ' '.join(
                f'{m} {np.mean(acc[g][m]):+.5f}' if acc[g][m] else f'{m} n/a' for m in RAW))


def lg1():
    base = res('combo')
    r = res('lg')
    pairs = {
        'HEPG2': [(r.get(f'HEPG2_lga/cand2_nblib{sfx(s)}'), base.get(f'HEPG2/cand2_nblib{sfx(s)}')) for s in (0, 1)],
        'RPE1': [(r.get(f'RPE1_lga/base_nblib{sfx(s)}'), r.get(f'RPE1/base_nblib{sfx(s)}')) for s in (0, 1)],
        'HEK293T': [(r.get(f'HEK293T_lga/base_nblib{sfx(s)}'), r.get(f'HEK293T/base_nblib{sfx(s)}')) for s in (0, 1)],
    }
    show('LG1 E/F rule: adherent generic (own family excluded) @ 0.4 vs none', pairs,
         {'E/F bar (HepG2+RPE1+HEK293T)': ['HEPG2', 'RPE1', 'HEK293T']})
    pairs = {
        'JURKAT': [(r.get(f'JURKAT_lgb/cand2_nblib{sfx(s)}'), base.get(f'JURKAT/cand2_nblib{sfx(s)}')) for s in (0, 1)],
        'JURKAT32': [(r.get(f'JURKAT32_lgb/cand2_nblib{sfx(s)}'), r.get(f'JURKAT32/cand2_nblib{sfx(s)}')) for s in (0, 1)],
    }
    show('LG1 D rule: blood generic (K562 + TCELL; Jurkat excluded) @ 0.4 vs none', pairs,
         {'D bar (Jurkat20+Jurkat32)': ['JURKAT', 'JURKAT32']})
    pairs = {'K562': [(r.get(f'K562_lgb/base_nblib{sfx(s)}'), r.get(f'K562/base_nblib{sfx(s)}')) for s in (0, 1)]}
    show('LG1 D safety check: blood generic (TCELL + JURKAT; K562 excluded) @ 0.4 vs none on K562 (must be >= -0.003)',
         pairs, {})


def dm4():
    base = res('combo')
    r = res('dm4')
    for arm in ('dm4g_nblib', 'dm4o_nblib'):
        pairs = {ctx: [(r.get(f'{ctx}/{arm}{sfx(s)}'), base.get(f'{ctx}/cand2_nblib{sfx(s)}')) for s in (0, 1)]
                 for ctx in ('H1', 'HEPG2', 'JURKAT')}
        show(f'DM4 {arm} vs cand2_nblib (final default)', pairs,
             {'H1+HepG2 (bar)': ['H1', 'HEPG2'], 'all three': ['H1', 'HEPG2', 'JURKAT']})


def dm4lg():
    lg = res('lg')
    r = res('dm4lg')
    pairs = {ctx: [(r.get(f'{ctx}{sx}/dm4o_nblib{sfx(s)}'), lg.get(f'{ctx}{sx}/cand2_nblib{sfx(s)}')) for s in (0, 1)]
             for ctx, sx in (('HEPG2', '_lga'), ('JURKAT', '_lgb'), ('JURKAT32', '_lgb'))}
    show('DM4o on the LG1 heads vs LG1 alone', pairs, {'bar (HepG2+Jurkat20+Jurkat32)': ['HEPG2', 'JURKAT', 'JURKAT32']})


def vs_default(tag, suffix, title):
    base = res('combo')
    r = res(tag)
    pairs = {ctx: [(r.get(f'{ctx}{suffix}/cand2_nblib{sfx(s)}'), base.get(f'{ctx}/cand2_nblib{sfx(s)}')) for s in (0, 1)]
             for ctx in ('H1', 'HEPG2', 'JURKAT')}
    show(title, pairs, {'H1+HepG2 (bar)': ['H1', 'HEPG2'], 'all three': ['H1', 'HEPG2', 'JURKAT']})


def og1():
    vs_default('og', '_og', 'OG1: incumbent own gene zeroed (cell blend + pooled stand-in) vs the final default')


def vm1():
    vs_default('vm1', '_vm1', 'VM1: v7 mixed into the DE head at 0.3 vs the final default')


def vmlg():
    lg = res('lg')
    r = res('vmlg')
    pairs = {'HEPG2': [(r.get(f'HEPG2_lgavm/cand2_nblib{sfx(s)}'), lg.get(f'HEPG2_lga/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'JURKAT': [(r.get(f'JURKAT_lgbvm/cand2_nblib{sfx(s)}'), lg.get(f'JURKAT_lgb/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'JURKAT32': [(r.get(f'JURKAT32_lgbvm/cand2_nblib{sfx(s)}'), lg.get(f'JURKAT32_lgb/cand2_nblib{sfx(s)}'))
                          for s in (0, 1)]}
    show('VMLG: v7 in the DE head on top of LG1 vs LG1 alone (DC2 views = the bar)', pairs,
         {'bar (HepG2+Jurkat20+Jurkat32)': ['HEPG2', 'JURKAT', 'JURKAT32']})
    pairs = {'RPE1': [(r.get(f'RPE1_lgavm/base_nblib{sfx(s)}'), lg.get(f'RPE1_lga/base_nblib{sfx(s)}')) for s in (0, 1)],
             'K562': [(r.get(f'K562_lgbvm/base_nblib{sfx(s)}'), lg.get(f'K562_lgb/base_nblib{sfx(s)}')) for s in (0, 1)]}
    show('VMLG additional evidence (production l1opt sizes)', pairs, {'RPE1+K562': ['RPE1', 'K562']})


def vm1m():
    vs_default('vm1m', '_vm1m', 'VM1m: v7 masked to the head support, mixed at 0.3, vs the final default')


def vmlgm():
    lg = res('lg')
    r = res('vmlgm')
    pairs = {'HEPG2': [(r.get(f'HEPG2_lgavmm/cand2_nblib{sfx(s)}'), lg.get(f'HEPG2_lga/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'JURKAT': [(r.get(f'JURKAT_lgbvmm/cand2_nblib{sfx(s)}'), lg.get(f'JURKAT_lgb/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'JURKAT32': [(r.get(f'JURKAT32_lgbvmm/cand2_nblib{sfx(s)}'), lg.get(f'JURKAT32_lgb/cand2_nblib{sfx(s)}'))
                          for s in (0, 1)]}
    show('VMLGm: masked v7 on top of LG1 vs LG1 alone (DC2 views = the bar)', pairs,
         {'bar (HepG2+Jurkat20+Jurkat32)': ['HEPG2', 'JURKAT', 'JURKAT32']})
    pairs = {'RPE1': [(r.get(f'RPE1_lgavmm/base_nblib{sfx(s)}'), lg.get(f'RPE1_lga/base_nblib{sfx(s)}')) for s in (0, 1)],
             'K562': [(r.get(f'K562_lgbvmm/base_nblib{sfx(s)}'), lg.get(f'K562_lgb/base_nblib{sfx(s)}')) for s in (0, 1)]}
    show('VMLGm additional evidence (production l1opt sizes)', pairs, {'RPE1+K562': ['RPE1', 'K562']})


def mask():
    a, b = res('vm1m'), res('vm1')
    pairs = {ctx: [(a.get(f'{ctx}_vm1m/cand2_nblib{sfx(s)}'), b.get(f'{ctx}_vm1/cand2_nblib{sfx(s)}')) for s in (0, 1)]
             for ctx in ('H1', 'HEPG2', 'JURKAT')}
    show('MASKED minus UNMASKED, VM1 setting', pairs, {'H1 (rule a)': ['H1']})
    a, b = res('vmlgm'), res('vmlg')
    pairs = {'HEPG2': [(a.get(f'HEPG2_lgavmm/cand2_nblib{sfx(s)}'), b.get(f'HEPG2_lgavm/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'JURKAT': [(a.get(f'JURKAT_lgbvmm/cand2_nblib{sfx(s)}'), b.get(f'JURKAT_lgbvm/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'JURKAT32': [(a.get(f'JURKAT32_lgbvmm/cand2_nblib{sfx(s)}'), b.get(f'JURKAT32_lgbvm/cand2_nblib{sfx(s)}'))
                          for s in (0, 1)],
             'RPE1': [(a.get(f'RPE1_lgavmm/base_nblib{sfx(s)}'), b.get(f'RPE1_lgavm/base_nblib{sfx(s)}')) for s in (0, 1)],
             'K562': [(a.get(f'K562_lgbvmm/base_nblib{sfx(s)}'), b.get(f'K562_lgbvm/base_nblib{sfx(s)}')) for s in (0, 1)]}
    show('MASKED minus UNMASKED, VMLG setting', pairs, {'VMLG bar views (rule a)': ['HEPG2', 'JURKAT', 'JURKAT32'],
                                                        'extra views': ['RPE1', 'K562']})


def vs_vmlgm(tag, tail, title):
    '''An arm on the LG1 + masked-v7 heads (suffix + tail) vs VMLGm; H1 vs VM1m.'''
    a, b, h = res(tag), res('vmlgm'), res('vm1m')
    pairs = {'HEPG2': [(a.get(f'HEPG2_lgavmm{tail}/cand2_nblib{sfx(s)}'), b.get(f'HEPG2_lgavmm/cand2_nblib{sfx(s)}'))
                       for s in (0, 1)],
             'JURKAT': [(a.get(f'JURKAT_lgbvmm{tail}/cand2_nblib{sfx(s)}'), b.get(f'JURKAT_lgbvmm/cand2_nblib{sfx(s)}'))
                        for s in (0, 1)],
             'JURKAT32': [(a.get(f'JURKAT32_lgbvmm{tail}/cand2_nblib{sfx(s)}'),
                           b.get(f'JURKAT32_lgbvmm/cand2_nblib{sfx(s)}')) for s in (0, 1)]}
    show(title + ' -- primary (DC2 views) vs VMLGm', pairs, {'primary (HepG2+Jurkat20+Jurkat32)': ['HEPG2', 'JURKAT', 'JURKAT32']})
    pairs = {'RPE1': [(a.get(f'RPE1_lgavmm{tail}/base_nblib{sfx(s)}'), b.get(f'RPE1_lgavmm/base_nblib{sfx(s)}'))
                      for s in (0, 1)],
             'K562': [(a.get(f'K562_lgbvmm{tail}/base_nblib{sfx(s)}'), b.get(f'K562_lgbvmm/base_nblib{sfx(s)}'))
                      for s in (0, 1)],
             'H1': [(a.get(f'H1_vm1m{tail}/cand2_nblib{sfx(s)}'), h.get(f'H1_vm1m/cand2_nblib{sfx(s)}')) for s in (0, 1)]}
    show(title + ' -- guards (RPE1 / K562 vs VMLGm, H1 vs VM1m)', pairs, {})


def vm2():
    for tail, title in (('P', 'VM2 after control-PCA, w 0.3'), ('2', 'VM2 before, w 0.2'), ('4', 'VM2 before, w 0.4')):
        vs_vmlgm('vm2', tail, title)


def dc3a():
    vs_vmlgm('dc3a', 'R', 'DC3a leave-one-fixture-out recalibration of DC2')


def h1w():
    a, base, vm1m_, vm1_ = res('h1w'), res('combo'), res('vm1m'), res('vm1')
    pairs = {'H1 masked': [(a.get(f'H1_vm1mw/cand2_nblib{sfx(s)}'), base.get(f'H1/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'H1 unmasked': [(a.get(f'H1_vm1w/cand2_nblib{sfx(s)}'), base.get(f'H1/cand2_nblib{sfx(s)}')) for s in (0, 1)]}
    N.update({'H1 masked': 97, 'H1 unmasked': 97})
    show('H1 parity (v7 with whitehead_h1 allowed) vs the default', pairs, {})
    pairs = {'H1 masked': [(a.get(f'H1_vm1mw/cand2_nblib{sfx(s)}'), vm1m_.get(f'H1_vm1m/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'H1 unmasked': [(a.get(f'H1_vm1w/cand2_nblib{sfx(s)}'), vm1_.get(f'H1_vm1/cand2_nblib{sfx(s)}')) for s in (0, 1)]}
    show('H1 parity minus the original (whitehead_h1 banned) v7', pairs, {})


def vm1c():
    a, h, base = res('vm1c'), res('h1w'), res('combo')
    N.update({'H1 vs unmasked': 97, 'H1 vs masked': 97, 'H1 vs default': 97})
    pairs = {'H1 vs unmasked': [(a.get(f'H1_vm1cw/cand2_nblib{sfx(s)}'), h.get(f'H1_vm1w/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'H1 vs masked': [(a.get(f'H1_vm1cw/cand2_nblib{sfx(s)}'), h.get(f'H1_vm1mw/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'H1 vs default': [(a.get(f'H1_vm1cw/cand2_nblib{sfx(s)}'), base.get(f'H1/cand2_nblib{sfx(s)}')) for s in (0, 1)]}
    show('VM1c (v7 on support + tested genes), H1 parity v7', pairs, {})


def fb1c():
    a, h, u = res('fb1c'), res('h1w'), res('vmlg')
    pairs = {'H1': [(a.get(f'H1_fb1cw/cand2_nblib{sfx(s)}'), h.get(f'H1_vm1w/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'HEPG2': [(a.get(f'HEPG2_lgafbc/cand2_nblib{sfx(s)}'), u.get(f'HEPG2_lgavm/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'JURKAT': [(a.get(f'JURKAT_lgbfbc/cand2_nblib{sfx(s)}'), u.get(f'JURKAT_lgbvm/cand2_nblib{sfx(s)}')) for s in (0, 1)],
             'JURKAT32': [(a.get(f'JURKAT32_lgbfbc/cand2_nblib{sfx(s)}'), u.get(f'JURKAT32_lgbvm/cand2_nblib{sfx(s)}'))
                          for s in (0, 1)]}
    show('FB1c (fused kept on tested genes + v7 coverage mask) vs UNMASKED (f23a head) -- primary', pairs,
         {'primary (H1+HepG2+Jurkat20+Jurkat32)': ['H1', 'HEPG2', 'JURKAT', 'JURKAT32']})
    pairs = {'RPE1': [(a.get(f'RPE1_lgafbc/base_nblib{sfx(s)}'), u.get(f'RPE1_lgavm/base_nblib{sfx(s)}')) for s in (0, 1)],
             'K562': [(a.get(f'K562_lgbfbc/base_nblib{sfx(s)}'), u.get(f'K562_lgbvm/base_nblib{sfx(s)}')) for s in (0, 1)]}
    show('FB1c vs UNMASKED -- guards (l1opt sizes)', pairs, {})


if __name__ == '__main__':
    {'dh1': dh1, 'lg1': lg1, 'dm4': dm4, 'dm4lg': dm4lg, 'og1': og1, 'vm1': vm1, 'vmlg': vmlg, 'vm1m': vm1m,
     'vmlgm': vmlgm, 'mask': mask, 'vm2': vm2, 'dc3a': dc3a, 'h1w': h1w, 'vm1c': vm1c, 'fb1c': fb1c}[sys.argv[1]]()
