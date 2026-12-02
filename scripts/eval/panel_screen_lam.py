"""Should the pooled channel stop giving half its direction to the Sept-29 incumbent (`--lam` 0.5 -> 1.0)?

Production blends unit directions `(1 - lam) * inc + lam * fused` with lam 0.5, where `inc` is the Sept-29 hybrid
predictor (GWPS + X-Atlas HCT116 + T-cell DESeq2) re-expressed at the context's control share. lam 1 was only ever
tested locally (journal 10-08: H1 +0.005, HEK293T -0.010, grid -0.004) and dropped.

Clean destinations are those the incumbent never saw: `kolf2026` and `telohaec_schnitzler`. HCT116 and K562 GWPS are
inside the incumbent and HEK293T is HCT116's same-lab sibling, so their rows are reported for information and marked
LEAKY (they favour the incumbent). The incumbent's per-context effects differ (cosine ~0.83 between A, B and C), so
the held-out proxy is their mean over A/B/C, re-expressed at the destination's share exactly as `blend_bulk_abc.py`
does for a challenge context. Every arm then runs production's remaining pooled steps (`panel_screen_combo.py`).
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json
import sys

import numpy as np
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from vcc26.atlas import ATLAS  # noqa: E402
from vcc26.pooled_fusion import agreement, fuse, load_source, reexpress, se_shrink  # noqa: E402
from blend_bulk_abc import TS, control_pca_smooth, weak_pds_transform  # noqa: E402
from cis_boost_effects import neighbours  # noqa: E402
from panel_screen_combo import FAMILY, PROD  # noqa: E402
from xcontext_gate import Corpus, mse_raw, pds_of  # noqa: E402

INC = DATA_ROOT / 'campaign/20261017/final_base8/effects'
LEAKY = {'orion_hct116', 'orion_hek293t', 'replogle_k562_gwps'}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--dests', default='kolf2026,telohaec_schnitzler,orion_hct116,orion_hek293t,replogle_k562_gwps')
    p.add_argument('--lams', default='0.5,0.75,1.0')
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'campaign/20261017/panel_screen_lam.json')
    a = p.parse_args()
    c = Corpus(a.corpus)
    axis = challenge.axis()
    pset = set(challenge.panel())
    inc_t = np.load(INC / 'A.npz')['targets'].astype(str)
    inc_lfc = np.mean([np.load(INC / f'{x}.npz')['lfc'].astype(np.float64) for x in 'ABC'], axis=0)
    inc_row = {t: i for i, t in enumerate(inc_t)}
    lams = [float(x) for x in a.lams.split(',')]
    rows = []
    for d in a.dests.split(','):
        gd = np.flatnonzero(c.mask(d))
        cand = [t for t in c.rows(d) if t in pset and t in inc_row]
        A, B = c.halves(d, cand, gd)
        e = np.einsum('ij,ij->i', A, B)
        targets = [t for t, ok in zip(cand, e > 0) if ok]
        A, B = A[e > 0], B[e > 0]
        z = np.load(ATLAS / d / 'controls.npz')
        counts = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))
        share = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
        share /= share.sum()
        base = np.log1p(TS * share)
        q = share[None, :] * np.exp2(inc_lfc[[inc_row[t] for t in targets]])
        q /= q.sum(axis=1, keepdims=True)
        inc = np.log1p(TS * q) - base[None, :]
        fam, lab = c.screens[d]['family'], c.screens[d]['lab']
        names = [n for n in PROD
                 if n != d and (c.screens[n]['family'] if n in c.screens else FAMILY[n][0]) != fam
                 and (c.screens[n]['lab'] if n in c.screens else FAMILY[n][1]) != lab]
        sources = [load_source(n, targets, axis, center=True) for n in names]
        raw = sources
        sources = [se_shrink(reexpress(s, share, 'sens'), 1.5) for s in sources]
        fused, _ = fuse(sources, {n: PROD[n] for n in names}, len(targets), len(axis))
        fused = np.maximum(base[None, :] + fused, 0.0) - base[None, :]
        nI = np.linalg.norm(inc, axis=1, keepdims=True)
        nF = np.linalg.norm(fused, axis=1, keepdims=True)
        agr = np.clip(np.nan_to_num(agreement(sources, len(targets)), nan=0.0), 0.02, None)[:, None]
        amp = np.where(nF > 0, nF, nI) ** 0.5 * agr
        feat = np.array([i for i, gname in enumerate(axis[gd]) if gname not in pset])
        cis_mask = neighbours(targets, axis, 10_000)
        res = {'dest': d, 'leaky': d in LEAKY, 'n_targets': len(targets), 'arms': {}}
        for lam in lams:
            u = (1 - lam) * inc / np.maximum(nI, 1e-12) + lam * fused / np.maximum(nF, 1e-12)
            u /= np.maximum(np.linalg.norm(u, axis=1, keepdims=True), 1e-12)
            P = control_pca_smooth(u * amp, counts, targets, axis, 100, 0.3, 0.2)
            P[cis_mask & (P < 0)] *= 8.0
            P, _ = weak_pds_transform(P, raw, targets, axis, share, 0.8, 0.5, 300, 1.0)
            Q = P[:, gd]
            res['arms'][f'lam {lam:g}'] = {'mse': mse_raw(Q, A, B), 'pds': pds_of(Q[:, feat], A[:, feat], B[:, feat])}
        rows.append(res)
        b = res['arms']['lam 0.5']
        print(f'\n{d}{"  [LEAKY: incumbent saw it or its sibling]" if res["leaky"] else ""}  n={len(targets)}', flush=True)
        for name, m in res['arms'].items():
            print(f'   {name:9s} pds {m["pds"]:.4f} ({m["pds"] - b["pds"]:+.4f})   mse {m["mse"]:.4f} ({m["mse"] - b["mse"]:+.4f})',
                  flush=True)
    a.out.write_text(json.dumps(rows, indent=1))
    print('wrote', a.out)


if __name__ == '__main__':
    main()
