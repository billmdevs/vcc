"""Read-only (10-22): gene-level corpus coverage and joint evidence on the tested genes only unmasked v7 fills.

Bill's question: v7's perturbation features are built from the screens that measured the TARGET; if the GENE was not
measured in any of them (gene-level coverage ncov[t, g] == 0) its features are all zero there and v7 can only output a
target-invariant destination bias. For each view, on tested genes (control CPM > 5) where the masked head is 0 (the
incumbent never predicts them -- the genes unmasked v7 fills):
  (a) the share with ncov[t, g] = 0, 1, >= 2 (ncov from `de_calibration_experiment.joint_z` over the same screens v7
      may use: each fixture's own family / study out; D/E/F every corpus screen, from the build's joint_z table);
  (b) fixtures: sign accuracy of v7's raw prediction (and of the final unmasked head) on reference-DE entries there, by
      ncov class and by |joint z| (< 1 vs >= 1).

    python scripts/eval/fill_coverage_check.py
"""
from __future__ import annotations

from pathlib import Path
import os
import sys

import numpy as np
import polars as pl

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import de_calibration_experiment as dc  # noqa: E402
from dc3_calibration_check import reference  # noqa: E402
from vcc26 import challenge  # noqa: E402

OUT = dc.OUT
V7 = Path.home() / 'vcc-data/campaign/20261023/vm1'
V7W = Path.home() / 'vcc-data/campaign/20261023/vm1_h1w'
NADIG = {'nadig_hepg2', 'nadig_jurkat'}
K562 = {'replogle_k562_gwps', 'replogle_k562_essential', 'viperturb_k562_filtered'}
# view: (fixture, masked head suffix, unmasked head suffix, v7 file, screens out of v7 / of the coverage count)
VIEWS = {'RPE1': ('RPE1', '_lgavmm', '_lgavm', V7 / 'RPE1.npz', {'replogle_rpe1'}),
         'HepG2': ('HEPG2', '_lgavmm', '_lgavm', V7 / 'HEPG2.npz', NADIG),
         'Jurkat-20': ('JURKAT', '_lgbvmm', '_lgbvm', V7 / 'JURKAT.npz', NADIG),
         'Jurkat-32': ('JURKAT32', '_lgbvmm', '_lgbvm', V7 / 'JURKAT32.npz', NADIG),
         'K562': ('K562', '_lgbvmm', '_lgbvm', V7 / 'K562.npz', K562),
         'H1 (orig v7)': ('H1', '_vm1m', '_vm1', V7 / 'H1.npz', {'vcc2025_h1_full', 'whitehead_h1'}),
         'H1 (parity v7)': ('H1', '_vm1mw', '_vm1w', V7W / 'H1.npz', {'vcc2025_h1_full'})}


def classes(n):
    return {'ncov 0': n == 0, 'ncov 1': n == 1, 'ncov >=2': n >= 2}


def fixtures():
    axis = challenge.axis().astype(str)
    apos = {g: i for i, g in enumerate(axis)}
    jz_cache = {}
    for view, (ctx, mk, un, vfile, out) in VIEWS.items():
        targets, genes, counts = dc.fixture(ctx)
        tested = dc.cpm_of(counts) > 5.0
        keep = np.array([g in apos for g in genes])
        ix = np.array([apos.get(g, 0) for g in genes])
        key = (ctx, frozenset(out))
        if key not in jz_cache:
            jz_cache[key] = dc.joint_z(targets, out)
        zs_full, nc_full = jz_cache[key]
        ncov = np.zeros((len(targets), len(genes)))
        zs = np.zeros((len(targets), len(genes)))
        ncov[:, keep] = nc_full[:, ix[keep]]
        zs[:, keep] = zs_full[:, ix[keep]]
        jz = zs / np.sqrt(np.maximum(ncov, 1.0))
        m = np.load(OUT / ctx / f'heads{mk}.npz')
        u = np.load(OUT / ctx / f'heads{un}.npz')
        v = np.load(vfile)['pred'].astype(np.float64)
        vf = np.zeros((len(targets), len(genes)))
        vf[:, keep] = v[:, ix[keep]]
        filled = (m['c'] == 0) & tested[None, :] & keep[None, :]
        n_f = ncov[filled]
        shares = {k: float(msk.mean()) for k, msk in classes(n_f).items()}
        print(f'\n{view}: filled tested entries {int(filled.sum())} (median per row '
              f'{np.median(filled.sum(axis=1)):.0f}); share ' + ', '.join(f'{k} {s:.3f}' for k, s in shares.items())
              + f'; |jz| >= 1: {float((np.abs(jz[filled]) >= 1).mean()):.3f}', flush=True)
        ref = reference(ctx)
        tix = {t: i for i, t in enumerate(targets)}
        gix = {g: i for i, g in enumerate(genes)}
        ref = ref.filter(pl.col('target').is_in(list(tix)) & pl.col('gene').is_in(list(gix)))
        rt = np.array([tix[t] for t in ref['target'].to_list()])
        rg = np.array([gix[g] for g in ref['gene'].to_list()])
        lr = np.sign(ref['lfc'].to_numpy())
        sel = filled[rt, rg] & (lr != 0)
        rt, rg, lr = rt[sel], rg[sel], lr[sel]
        v_sign = np.sign(vf[rt, rg])
        u_sign = np.sign(u['call_lfc'][rt, rg].astype(np.float64))
        n_e, z_e = ncov[rt, rg], np.abs(jz[rt, rg])
        rows = [('all', np.ones(len(rt), bool))] + list(classes(n_e).items()) + \
               [('|jz| < 1', z_e < 1), ('|jz| >= 1', z_e >= 1)]
        for name, msk in rows:
            ok = msk & (v_sign != 0)
            if ok.sum() == 0:
                print(f'    {name:10s} n      0', flush=True)
                continue
            acc_v = float((v_sign[ok] == lr[ok]).mean())
            okh = msk & (u_sign != 0)
            acc_u = float((u_sign[okh] == lr[okh]).mean()) if okh.any() else float('nan')
            print(f'    {name:10s} n {int(ok.sum()):6d}  v7 sign accuracy {acc_v:.3f}  final unmasked head {acc_u:.3f}', flush=True)


def production():
    print('\nD / E / F (masked build final_dh_lg_vmm cell_raw; coverage over every corpus screen, the build\'s joint_z)')
    os.environ['VCC_CHALLENGE_DIR'] = str(Path.home() / 'vcc-data/challenge2026_final')
    import importlib
    import vcc26.challenge as ch
    importlib.reload(ch)
    run = Path.home() / 'vcc-data/campaign/20261023/final_dh_lg_vmm'
    z = np.load(run / 'joint_z/panel_zsum.npz')
    for ctx in 'DEF':
        x = ch.controls(ctx).astype(np.float64).tocsr()
        depth = np.maximum(np.asarray(x.sum(axis=1)).ravel(), 1.0)
        cpm = np.asarray(x.multiply(1e6 / depth[:, None]).mean(axis=0)).ravel()
        cell = np.load(run / 'cell_raw' / f'{ctx}.npz')
        assert (cell['targets'].astype(str) == z['targets'].astype(str)).all()
        filled = (cell['lfc'] == 0) & (cpm > 5.0)[None, :]
        n = z['ncov'][filled]
        jz = np.abs(z['zsum'][filled] / np.sqrt(np.maximum(n, 1.0)))
        print(f'  {ctx}: filled tested entries {int(filled.sum())} (median per row {np.median(filled.sum(axis=1)):.0f}); '
              + ', '.join(f'{k} {float(msk.mean()):.3f}' for k, msk in classes(n).items())
              + f'; |jz| >= 1: {float((jz >= 1).mean()):.3f}', flush=True)


if __name__ == '__main__':
    fixtures()
    production()
