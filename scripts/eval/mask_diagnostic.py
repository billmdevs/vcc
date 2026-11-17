"""Why did unmasked VM1 beat masked on full-axis H1 (parity v7) while the sliced fixtures favoured masked? (10-22)

Reads existing files only.
1. Sliced fixtures: share of ||v7||^2 on the fixture's genes vs the challenge axis, and v7's effective mix weight
   within the fixture slice, unmasked vs masked (raw_head mixes on the full axis, then keeps the fixture genes).
2. Full-axis heads (H1 parity: H1_vm1w unmasked vs H1_vm1mw masked; D/E/F: final_dh_lg_vm vs final_dh_lg_vmm):
   (a) per row, genes the masked head leaves at 0 that unmasked fills, by control CPM class (> 5 tested; 0.5-5; < 0.5);
   (b) DC2's P2 and |L| on live tested entries both heads share, and on the tested entries only unmasked fills.

    python scripts/eval/mask_diagnostic.py
"""
from __future__ import annotations

from pathlib import Path
import os
import sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
import de_calibration_experiment as dc  # noqa: E402
from vcc26 import challenge  # noqa: E402

OUT = dc.OUT
V7 = Path.home() / 'vcc-data/campaign/20261023/vm1'
V7W = Path.home() / 'vcc-data/campaign/20261023/vm1_h1w'
W = 0.3


def slicing():
    print('1. fixture slicing: share of ||v7||^2 on the fixture genes, and v7 effective weight in the slice')
    axis = challenge.axis().astype(str)
    apos = {g: i for i, g in enumerate(axis)}
    for ctx, vdir in (('HEPG2', V7), ('JURKAT', V7), ('RPE1', V7), ('K562', V7), ('H1', V7W)):
        targets, genes, counts = dc.fixture(ctx)
        cols = np.array([apos[g] for g in genes if g in apos])
        v = np.load(vdir / f'{ctx}.npz')['pred'].astype(np.float64)
        h = np.load(OUT / ctx / 'heads.npz')
        keep = np.array([g in apos for g in genes])
        sup_cols = [cols[(h['c'][i][keep] != 0)] for i in range(len(targets))]
        rows = np.flatnonzero(np.linalg.norm(v, axis=1) > 0)
        f_fix = np.array([(v[i, cols] ** 2).sum() / (v[i] ** 2).sum() for i in rows])
        f_sup = np.array([(v[i, sup_cols[i]] ** 2).sum() / (v[i] ** 2).sum() for i in rows])
        w_eff = lambda f: W * np.sqrt(f) / ((1 - W) + W * np.sqrt(f))
        print(f'   {ctx:7s} fixture genes {len(genes):5d}: ||v7||^2 on fixture genes median {np.median(f_fix):.3f}, on the '
              f'head support {np.median(f_sup):.3f} -> v7 weight in the slice: unmasked ~{np.median(w_eff(f_fix)):.3f} '
              f'(on the support ~{np.median(w_eff(f_sup)):.3f}), masked {W:.3f}')


def classes(cpm):
    return {'tested (CPM > 5)': cpm > 5.0, 'CPM 0.5-5': (cpm >= 0.5) & (cpm <= 5.0), 'CPM < 0.5': cpm < 0.5}


def compare(label, c_un, c_mk, L_un, L_mk, P_un, P_mk, cpm):
    print(f'   {label}')
    filled = (c_mk == 0) & (c_un != 0)
    for name, m in classes(cpm).items():
        print(f'      filled by unmasked, {name:16s}: median per row {np.median(filled[:, m].sum(axis=1)):7.0f} '
              f'(genes in class {int(m.sum())})')
    tested = cpm > 5.0
    common = (c_mk != 0) & (c_un != 0) & tested[None, :]
    new = filled & tested[None, :]
    print(f'      common live tested entries {int(common.sum())}: mean P2 masked {P_mk[common].mean():.4f} vs unmasked '
          f'{P_un[common].mean():.4f}; mean |L| masked {np.abs(L_mk[common]).mean():.4f} vs unmasked '
          f'{np.abs(L_un[common]).mean():.4f}; sign differs on {np.mean(np.sign(L_mk[common]) != np.sign(L_un[common])):.4f}')
    if new.any():
        print(f'      tested entries only unmasked fills {int(new.sum())}: mean P2 {P_un[new].mean():.4f}, mean |L| '
              f'{np.abs(L_un[new]).mean():.4f}')


def h1():
    print('2. H1 parity heads (H1_vm1w unmasked vs H1_vm1mw masked; cand2 = DC2 sizes)')
    targets, genes, counts = dc.fixture('H1')
    cpm = dc.cpm_of(counts)
    u, m = np.load(OUT / 'H1' / 'heads_vm1w.npz'), np.load(OUT / 'H1' / 'heads_vm1mw.npz')
    ud, md = np.load(OUT / 'H1' / 'heads_vm1w_dc2.npz'), np.load(OUT / 'H1' / 'heads_vm1mw_dc2.npz')
    compare('H1 (fixture axis 18,080 genes)', u['c'], m['c'], ud['L_cand2'], md['L_cand2'], ud['P2'], md['P2'], cpm)


def production():
    print('   D/E/F builds (final_dh_lg_vm unmasked vs final_dh_lg_vmm masked)')
    os.environ['VCC_CHALLENGE_DIR'] = str(Path.home() / 'vcc-data/challenge2026_final')
    import importlib
    import vcc26.challenge as ch
    importlib.reload(ch)
    U = Path.home() / 'vcc-data/campaign/20261023/final_dh_lg_vm'
    M = Path.home() / 'vcc-data/campaign/20261023/final_dh_lg_vmm'
    for ctx in 'DEF':
        x = ch.controls(ctx).astype(np.float64).tocsr()
        depth = np.maximum(np.asarray(x.sum(axis=1)).ravel(), 1.0)
        cpm = np.asarray(x.multiply(1e6 / depth[:, None]).mean(axis=0)).ravel()
        cu, cm = np.load(U / 'cell_raw' / f'{ctx}.npz')['lfc'], np.load(M / 'cell_raw' / f'{ctx}.npz')['lfc']
        Lu, Lm = np.load(U / 'dc2/cell' / f'{ctx}.npz')['lfc'], np.load(M / 'dc2/cell' / f'{ctx}.npz')['lfc']
        Pu, Pm = (np.load(U / 'dc2/priority' / f'{ctx}.npz')['priority'],
                  np.load(M / 'dc2/priority' / f'{ctx}.npz')['priority'])
        compare(f'{ctx} (cell_raw support; DC2 P and sizes after percell_finish / shared response)', cu, cm, Lu, Lm, Pu,
                Pm, cpm)


if __name__ == '__main__':
    slicing()
    h1()
    production()
