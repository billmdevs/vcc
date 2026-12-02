"""PIE in the POOLED channel: does blending Arc PIE's target-specific prediction into the fusion help pds/mse?

PIE was only ever tested as a DE call head (10-16: worse on jac). Its pooled value was dismissed on 10-07, plausibly
before masking the genes it blows up on (unexpressed genes reach +27 log2; masked, its predictions are 55-63%
target-specific). This screens it in production's pooled pipeline, on destinations PIE never trained on: K562 GWPS
(Replogle is evaluation-only in `PIE_replogle_xdataset`), TeloHAEC and KOLF. PIE's `lfc_pred` is masked to genes above
5 CPM in the destination's controls, clipped to +-3 log2, moved into the scored space at the destination's share
(log1p(TS p 2^lfc) - log1p(TS p)), centred across the destination's targets, and blended as a unit direction into the
fused one before production's remaining steps. Arms blend into all targets or only the weakest half by cross-source
agreement (where the public screens carry least).
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys

import numpy as np
import pyarrow.parquet as pq
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from vcc26.pooled_fusion import agreement, fuse, load_source, reexpress, se_shrink  # noqa: E402
from blend_bulk_abc import TS, control_pca_smooth, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY, PROD  # noqa: E402
from xcontext_gate import Corpus, mse_raw, pds_of  # noqa: E402

ROOT = Path('/mnt/scidrive/pie/fixture_panel')


def pie_pooled(dest, targets, axis, share):
    f = pq.ParquetFile(ROOT / dest / 'predictions.parquet')
    meta = json.loads(f.schema_arrow.metadata[b'pie'].decode())
    pg = meta['genes']['arc_vcc_25']
    t = f.read().to_pydict()
    row = {x: i for i, x in enumerate(t['perturbation'])}
    L = np.array(t['lfc_pred'], dtype=np.float64)
    gi = {g: i for i, g in enumerate(axis)}
    cols = np.array([gi[g] for g in pg])
    out = np.zeros((len(targets), len(axis)))
    for r, tg in enumerate(targets):
        out[r, cols] = L[row[tg]]
    out[:, share * 1e6 <= 5.0] = 0.0
    out = np.clip(out, -3.0, 3.0)
    base = np.log1p(TS * share)
    pooled = np.log1p(TS * share[None, :] * np.exp2(out)) - base[None, :]
    pooled[:, share * 1e6 <= 5.0] = 0.0
    return pooled - pooled.mean(axis=0, keepdims=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--dests', default='replogle_k562_gwps,telohaec_schnitzler,kolf2026')
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261017/panel_screen_pie.json')
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    arms = [('production', 0.0, 'all')] + [(f'PIE {b:g} {w}', b, w) for w in ('all', 'weak half') for b in (0.1, 0.25, 0.5)]
    rows = []
    for d in a.dests.split(','):
        gd = np.flatnonzero(c.mask(d))
        query = json.loads((ROOT / d / 'query.json').read_text())
        targets = next(iter(query.values()))
        A, B = c.halves(d, targets, gd)
        z = np.load(ATLAS / d / 'controls.npz')
        counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
        share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
        share /= share.sum()
        base = np.log1p(TS * share)
        fam, lab = c.screens[d]['family'], c.screens[d]['lab']
        names = [n for n in PROD
                 if n != d and (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) != fam
                 and (c.screens[n]['lab'] if n in c.screens else FAMILY[n][1]) != lab]
        raw = [load_source(n, targets, axis, center=True) for n in names]
        srcs = [se_shrink(reexpress(s, share, 'sens'), 1.5) for s in raw]
        fused, _ = fuse(srcs, {n: PROD[n] for n in names}, len(targets), len(axis))
        fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
        nF = np.linalg.norm(fused, axis=1, keepdims=True)
        agr = np.nan_to_num(agreement(srcs, len(targets)), nan=0.0)
        amp = nF ** 0.5 * np.clip(agr, 0.02, None)[:, None]
        Ppie = pie_pooled(d, targets, axis, share)
        nP = np.linalg.norm(Ppie, axis=1, keepdims=True)
        weakhalf = agr <= np.median(agr)
        feat = np.array([i for i, gname in enumerate(axis[gd]) if gname not in pset])
        cis_mask = neighbours(targets, axis, 10_000)
        res = {'dest': d, 'n_targets': len(targets), 'arms': {}}
        for name, beta, where in arms:
            u = fused / np.maximum(nF, 1e-12)
            if beta > 0:
                sel = np.ones(len(targets), bool) if where == 'all' else weakhalf
                mix = (1 - beta) * u + beta * Ppie / np.maximum(nP, 1e-12)
                mix /= np.maximum(np.linalg.norm(mix, axis=1, keepdims=True), 1e-12)
                u = np.where(sel[:, None], mix, u)
            P = control_pca_smooth(u * amp, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
            Q = P[:, gd]
            res['arms'][name] = {'mse': mse_raw(Q, A, B), 'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat])}
        rows.append(res)
        b = res['arms']['production']
        print(f'\n{d} (n={len(targets)})', flush=True)
        for name, m in res['arms'].items():
            print(f'   {name:18s} pds {m["pds"]:.4f} ({m["pds"] - b["pds"]:+.4f})   mse {m["mse"]:.4f} ({m["mse"] - b["mse"]:+.4f})',
                  flush=True)
    print('\n=== vs production ===')
    for name, *_ in arms[1:]:
        dp = np.array([r['arms'][name]['pds'] - r['arms']['production']['pds'] for r in rows])
        dm = np.array([r['arms'][name]['mse'] - r['arms']['production']['mse'] for r in rows])
        print(f'   {name:18s} pds up {int((dp > 0).sum())}/{len(rows)} mean {dp.mean():+.4f} | mse not raised '
              f'{int((dm <= 0).sum())}/{len(rows)} mean {dm.mean():+.5f}')
    a.out.write_text(json.dumps(rows, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
