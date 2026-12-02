"""DC3a (10-22): recalibrate DC2's P2 on the finished LG1 + VM1-family heads.

DC2's isotonic map was fitted on heads without the lineage generic or the v7 mix; on the new heads it tracks under half
of the sign-accuracy gain (`dc3_calibration_check.py`). An isotonic map P2 -> agreement (sign of the final head == sign
of the real lfc on reference-DE genes, live and tested; per-target weights 1 / n_conf as DC2's) is fitted on fixture
heads of one head VARIANT:

  lofo            (default; the pre-registered test) each fixture's map is fitted on the OTHER fixtures (the sibling
                  Jurkat view left out too) and applied to its P2; sizes recomputed with l1opt's formula exactly as
                  `dc2_production_confidence.heads` does, signs unchanged. Writes heads<sfx>R.npz (a copy of the head)
                  and heads<sfx>R_dc2.npz (L_cand2, P2) for `de_calibration_experiment.py score --heads-suffix <sfx>R`.
  fit-production  one map fitted on all four fixtures' heads of the variant, saved for
                  `dc2_production_confidence.py final-sizes --recal` / `final_pipeline.py --dc3a-map`.

    python scripts/models/dc3_recalibrate.py [lofo|fit-production] --variant masked_orig|masked|unmasked|vm1c|fb1c
"""
from __future__ import annotations

import os as _os, pathlib as _pl; DATA_ROOT = _pl.Path(_os.environ.get('VCC_DATA_DIR') or _pl.Path(__file__).resolve().parents[2] / 'data')  # repo data root (standalone script: no vcc26 import)
from pathlib import Path
import argparse
import json
import pickle
import shutil
import sys

import numpy as np
import polars as pl
from sklearn.isotonic import IsotonicRegression

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import de_calibration_experiment as dc  # noqa: E402
from dc3_calibration_check import reference  # noqa: E402

OUT = dc.OUT
DC2_DIR = DATA_ROOT / 'campaign/20261021/dc2'
# fixture -> head suffix per variant (HepG2 / Jurkat views on the LG1 heads; H1 in the VM1 setting)
VARIANTS = {
    'masked_orig': {'HEPG2': '_lgavmm', 'JURKAT': '_lgbvmm', 'JURKAT32': '_lgbvmm', 'H1': '_vm1m'},   # 18:48 test
    'masked': {'HEPG2': '_lgavmm', 'JURKAT': '_lgbvmm', 'JURKAT32': '_lgbvmm', 'H1': '_vm1mw'},
    'unmasked': {'HEPG2': '_lgavm', 'JURKAT': '_lgbvm', 'JURKAT32': '_lgbvm', 'H1': '_vm1w'},
    'vm1c': {'HEPG2': '_lgavm', 'JURKAT': '_lgbvm', 'JURKAT32': '_lgbvm', 'H1': '_vm1cw'},
    'fb1c': {'HEPG2': '_lgafbc', 'JURKAT': '_lgbfbc', 'JURKAT32': '_lgbfbc', 'H1': '_fb1cw'},
}
FIT_ON = {'HEPG2': ['JURKAT', 'JURKAT32', 'H1'], 'JURKAT': ['HEPG2', 'H1'], 'JURKAT32': ['HEPG2', 'H1'],
          'H1': ['HEPG2', 'JURKAT', 'JURKAT32']}
# DC3b (10-22): the incumbent's support for an unmasked head = the support of its masked twin
SUPPORT_OF = {'_lgavm': '_lgavmm', '_lgbvm': '_lgbvmm', '_vm1w': '_vm1mw'}


def support_mask(ctx, sfx):
    return np.load(OUT / ctx / f'heads{SUPPORT_OF[sfx]}.npz')['c'] != 0


def entries(ctx, sfx, support_only=False):
    """(P2, agreement, weight) on the fixture's reference-DE genes where the head is live and the gene tested."""
    targets, genes, counts = dc.fixture(ctx)
    tested = dc.cpm_of(counts) > 5.0
    h = np.load(OUT / ctx / f'heads{sfx}.npz')
    d = np.load(OUT / ctx / f'heads{sfx}_dc2.npz')
    ref = reference(ctx)
    tix = {t: i for i, t in enumerate(targets)}
    gix = {g: i for i, g in enumerate(genes)}
    ref = ref.filter(pl.col('target').is_in(list(tix)) & pl.col('gene').is_in(list(gix)))
    rt = np.array([tix[t] for t in ref['target'].to_list()])
    rg = np.array([gix[g] for g in ref['gene'].to_list()])
    lr = ref['lfc'].to_numpy()
    sign = np.sign(h['call_lfc'].astype(np.float64))
    ok = (h['c'][rt, rg] != 0) & tested[rg] & (sign[rt, rg] != 0) & (lr != 0)
    if support_only:
        ok &= support_mask(ctx, sfx)[rt, rg]
    rt, rg, lr = rt[ok], rg[ok], lr[ok]
    y = (sign[rt, rg] == np.sign(lr)).astype(np.float64)
    p2 = d['P2'][rt, rg].astype(np.float64)
    n_conf = np.bincount(rt, minlength=len(targets)).astype(np.float64)
    return p2, y, 1.0 / n_conf[rt]


def fit(parts):
    P = np.concatenate([x[0] for x in parts])
    Y = np.concatenate([x[1] for x in parts])
    W = np.concatenate([x[2] for x in parts])
    return IsotonicRegression(y_min=0.0, y_max=1.0, out_of_bounds='clip').fit(P, Y, sample_weight=W), len(P)


def lofo(variant, support_aware=False):
    from percell_finish import h1_calibration
    cal = h1_calibration()
    nb = int(cal['nbins'])
    sfxs = VARIANTS[variant]
    report = {}
    for ctx, sfx in sfxs.items():
        iso, n = fit([entries(o, sfxs[o], support_only=support_aware) for o in FIT_ON[ctx]])
        targets, genes, counts = dc.fixture(ctx)
        cpm = dc.cpm_of(counts)
        tested = cpm > 5.0
        ex = np.log10(cpm + 1e-9)
        h = dict(np.load(OUT / ctx / f'heads{sfx}.npz'))
        d = np.load(OUT / ctx / f'heads{sfx}_dc2.npz')
        cell = h['c'].astype(np.float64)
        final_sign = np.sign(h['call_lfc'].astype(np.float64))
        live = cell != 0
        p_old = d['P2'].astype(np.float64)
        p = np.where(live & (final_sign != 0), iso.predict(p_old.ravel()).reshape(p_old.shape), 0.5)
        if support_aware:                    # DC3b: entries only v7 fills keep DC2's own P2
            p = np.where(support_mask(ctx, sfx), p, np.where(live & (final_sign != 0), p_old, 0.5))
        tag = 'B' if support_aware else 'R'
        tau = np.clip((p - 0.5) / np.maximum(p, 1e-9), 0, 1)
        eb = np.clip(np.digitize(ex, cal['eedges'][1:-1]), 0, nb - 1)
        mag = cal['qtab'][eb[None, :].repeat(len(cell), 0), np.clip(np.round(tau * 100).astype(int), 0, 100)]
        L = np.where(live & tested[None, :], final_sign * np.maximum(mag * dc.KAPPA, 0.01), final_sign * np.abs(cell))
        L = np.where(live, L, 0.0)
        old = d['L_cand2'].astype(np.float64)
        assert np.array_equal(np.sign(L)[live], np.sign(old)[live]), 'DC3a may change sizes only, never signs'
        shutil.copyfile(OUT / ctx / f'heads{sfx}.npz', OUT / ctx / f'heads{sfx}{tag}.npz')
        np.savez_compressed(OUT / ctx / f'heads{sfx}{tag}_dc2.npz', L_cand2=L.astype(np.float32), P2=p.astype(np.float32))
        lt = live & tested[None, :]
        report[ctx] = {'suffix': sfx, 'fit_on': FIT_ON[ctx], 'fit_entries': int(n),
                       'mean_p_live_tested': {'dc2': float(p_old[lt].mean()), 'dc3a': float(p[lt].mean())},
                       'mean_abs_lfc_live_tested': {'dc2': float(np.abs(old[lt]).mean()), 'dc3a': float(np.abs(L[lt]).mean())},
                       'size_ratio_quantiles': np.quantile(np.abs(L[lt]) / np.maximum(np.abs(old[lt]), 1e-12),
                                                           [0.1, 0.5, 0.9]).tolist()}
        print(ctx, json.dumps(report[ctx]), flush=True)
    (OUT / f'dc3{"b" if support_aware else "a"}_report_{variant}.json').write_text(json.dumps(report, indent=1))


def fit_production(variant):
    sfxs = VARIANTS[variant]
    iso, n = fit([entries(ctx, sfx) for ctx, sfx in sfxs.items()])
    out = DC2_DIR / f'dc3a_{variant}.pkl'
    grid = np.linspace(0.5, 1.0, 11)
    obj = {'iso': iso, 'variant': variant, 'fit_on': sfxs, 'entries': int(n),
           'map_on_grid': dict(zip([round(float(x), 2) for x in grid], [round(float(v), 4) for v in iso.predict(grid)]))}
    out.write_bytes(pickle.dumps(obj))
    print('wrote', out, json.dumps({k: v for k, v in obj.items() if k != 'iso'}), flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('mode', nargs='?', default='lofo', choices=['lofo', 'fit-production'])
    p.add_argument('--variant', default='masked_orig', choices=list(VARIANTS))
    p.add_argument('--support-aware', action='store_true',
                   help='DC3b: fit and apply the map only inside the incumbent support (unmasked variant)')
    a = p.parse_args()
    if a.mode == 'lofo':
        lofo(a.variant, support_aware=a.support_aware)
    else:
        fit_production(a.variant)


if __name__ == '__main__':
    main()
