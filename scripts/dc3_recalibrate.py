"""DC3a (10-22, pre-registered 18:48 UTC): recalibrate DC2's P2 on the LG1 + VM1m heads, leave one fixture out.

DC2's isotonic map was fitted on heads without the lineage generic or the v7 mix; on the new heads it tracks under half
of the sign-accuracy gain (`dc3_calibration_check.py`). Here an isotonic map P2 -> agreement (sign of the final head ==
sign of the real lfc on reference-DE genes, live and tested; per-target weights 1 / n_conf as DC2's) is fitted on the
OTHER fixtures' new heads and applied to this fixture's P2 (the sibling Jurkat view is left out too). Sizes are
recomputed with l1opt's formula exactly as `dc2_production_confidence.heads` does; signs are unchanged.
Writes heads<sfx>R.npz (a copy of the head) and heads<sfx>R_dc2.npz (L_cand2, P2) for `de_calibration_experiment.py
score --heads-suffix <sfx>R`.

    python scripts/dc3_recalibrate.py
"""
from __future__ import annotations

from pathlib import Path
import json
import shutil
import sys

import numpy as np
import polars as pl
from sklearn.isotonic import IsotonicRegression

sys.path.insert(0, str(Path(__file__).resolve().parent))
import de_calibration_experiment as dc  # noqa: E402
from dc3_calibration_check import reference  # noqa: E402

OUT = dc.OUT
NEW = {'HEPG2': '_lgavmm', 'JURKAT': '_lgbvmm', 'JURKAT32': '_lgbvmm', 'H1': '_vm1m'}
FIT_ON = {'HEPG2': ['JURKAT', 'JURKAT32', 'H1'], 'JURKAT': ['HEPG2', 'H1'], 'JURKAT32': ['HEPG2', 'H1'],
          'H1': ['HEPG2', 'JURKAT', 'JURKAT32']}


def entries(ctx):
    """(P2, agreement, weight) on the fixture's reference-DE genes where the new head is live and the gene tested."""
    targets, genes, counts = dc.fixture(ctx)
    tested = dc.cpm_of(counts) > 5.0
    sfx = NEW[ctx]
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
    rt, rg, lr = rt[ok], rg[ok], lr[ok]
    y = (sign[rt, rg] == np.sign(lr)).astype(np.float64)
    p2 = d['P2'][rt, rg].astype(np.float64)
    n_conf = np.bincount(rt, minlength=len(targets)).astype(np.float64)
    return p2, y, 1.0 / n_conf[rt]


def main():
    from percell_finish import h1_calibration
    cal = h1_calibration()
    nb = int(cal['nbins'])
    report = {}
    for ctx, sfx in NEW.items():
        parts = [entries(o) for o in FIT_ON[ctx]]
        P = np.concatenate([x[0] for x in parts])
        Y = np.concatenate([x[1] for x in parts])
        W = np.concatenate([x[2] for x in parts])
        iso = IsotonicRegression(y_min=0.0, y_max=1.0, out_of_bounds='clip').fit(P, Y, sample_weight=W)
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
        tau = np.clip((p - 0.5) / np.maximum(p, 1e-9), 0, 1)
        eb = np.clip(np.digitize(ex, cal['eedges'][1:-1]), 0, nb - 1)
        mag = cal['qtab'][eb[None, :].repeat(len(cell), 0), np.clip(np.round(tau * 100).astype(int), 0, 100)]
        L = np.where(live & tested[None, :], final_sign * np.maximum(mag * dc.KAPPA, 0.01), final_sign * np.abs(cell))
        L = np.where(live, L, 0.0)
        old = d['L_cand2'].astype(np.float64)
        assert np.array_equal(np.sign(L)[live], np.sign(old)[live]), 'DC3a may change sizes only, never signs'
        shutil.copyfile(OUT / ctx / f'heads{sfx}.npz', OUT / ctx / f'heads{sfx}R.npz')
        np.savez_compressed(OUT / ctx / f'heads{sfx}R_dc2.npz', L_cand2=L.astype(np.float32), P2=p.astype(np.float32))
        lt = live & tested[None, :]
        report[ctx] = {'fit_on': FIT_ON[ctx], 'fit_entries': int(len(P)),
                       'mean_p_live_tested': {'dc2': float(p_old[lt].mean()), 'dc3a': float(p[lt].mean())},
                       'mean_abs_lfc_live_tested': {'dc2': float(np.abs(old[lt]).mean()), 'dc3a': float(np.abs(L[lt]).mean())},
                       'size_ratio_quantiles': np.quantile(np.abs(L[lt]) / np.maximum(np.abs(old[lt]), 1e-12),
                                                           [0.1, 0.5, 0.9]).tolist()}
        print(ctx, json.dumps(report[ctx]), flush=True)
    (OUT / 'dc3a_report.json').write_text(json.dumps(report, indent=1))


if __name__ == '__main__':
    main()
