"""Per-entry cross-source sign consensus for each challenge context's DE calls (H1 10-19: orders calls for reach).

For every (target, gene): the number of public screens whose own split-half z agrees with the sign our per-cell head
emits at |z| > 2, minus the number that disagree (`l1opt_consensus_check.py`'s measure; on H1 sign accuracy on DE
genes rises 0.47 -> 0.55 -> 0.64 -> 0.76 across net <= -1 / 0 / 1 / >= 2). All corpus screens count (a challenge
context has no sibling to exclude). Written as `priority` for `build_streaming.py --call-priority-dir`.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import os
import argparse
import sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from vcc26 import challenge  # noqa: E402
from xcontext_entry_model_v5 import source_profile  # noqa: E402
from xcontext_gate import Corpus  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--cell-dir', type=Path, default=None,
                   help='per-cell head whose emitted signs are scored (omit with --joint-z: write panel_zsum.npz only)')
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--corpus', type=Path, default=Path(os.environ.get('VCC_CORPUS_DIR', DATA_ROOT / 'corpus_xctx')))
    p.add_argument('--joint-z', action='store_true',
                   help='priority = continuous joint evidence (Stouffer: sign-aligned sum of clipped z over covering '
                        'screens / sqrt(count)) instead of the |z| > 2 vote count (H1: reach +0.026 vs +0.016 scaled); '
                        'also writes panel_zsum.npz (sign-free sums) for `percell_finish.py --jz-file`')
    a = p.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)
    c = Corpus(a.corpus)
    axis = challenge.axis()
    targets = list(challenge.panel())
    genes = np.arange(len(axis))
    Z = {}
    zsum = np.zeros((len(targets), len(axis)))
    ncov = np.zeros((len(targets), len(axis)))
    for s in c.screens:
        r = c.rows(s)
        mine = [t for t in targets if t in r]
        if len(mine) < 5:
            continue
        A, B = c.halves(s, mine, genes)
        sm = c.mask(s)
        M = (A + B) / 2
        M[:, ~sm] = 0.0
        M[:, sm] -= M[:, sm].mean(axis=0, keepdims=True)
        D = A - B
        D[:, ~sm] = 0.0
        _, cells = source_profile(s)
        n_t = np.array([cells.get(t, np.nan) for t in mine])
        nbar = np.nanmean(n_t) if np.isfinite(n_t).any() else 1.0
        n_t = np.where(np.isfinite(n_t) & (n_t > 0), n_t, nbar)
        v = (D.astype(np.float64) ** 2 / 4.0 * (n_t / nbar)[:, None]).mean(axis=0)
        sig = np.sqrt(v[None, :] * (nbar / n_t)[:, None])
        Z[s] = (np.array([targets.index(t) for t in mine]),
                np.divide(M, sig, out=np.zeros(M.shape), where=sig > 0).astype(np.float32))
        zsum[Z[s][0]] += np.clip(Z[s][1], -6, 6)
        ncov[Z[s][0]] += sig > 0
        print(f'{s:26s} {len(mine):4d} panel targets', flush=True)
    if a.cell_dir is None and not a.joint_z:
        raise SystemExit('--cell-dir is required unless --joint-z (panel_zsum.npz only)')
    if a.joint_z:
        np.savez_compressed(a.out_dir / 'panel_zsum.npz', targets=np.array(targets, dtype=str), genes=np.asarray(axis, dtype=str),
                            zsum=zsum.astype(np.float32), ncov=ncov.astype(np.float32))
    for ctx in (challenge.contexts() if a.cell_dir is not None else ()):
        with np.load(a.cell_dir / f'{ctx}.npz') as f:
            t_, g_ = f['targets'].astype(str), f['genes'].astype(str)
            sign = np.sign(f['call_lfc'] if 'call_lfc' in f.files else f['lfc']).astype(np.float64)
        assert list(t_) == targets and (g_ == axis).all()
        net = np.zeros(sign.shape)
        for rows, z in Z.values():
            conf = np.abs(z) > 2
            net[rows] += conf * np.where(np.sign(z) == sign[rows], 1.0, -1.0)
        prio = np.clip(net, -3, 6)
        if a.joint_z:
            prio = np.clip(sign * zsum / np.sqrt(np.maximum(ncov, 1.0)), -6, 6)
            print(ctx, 'joint z on emitted entries: share > 2:', round(float((prio[sign != 0] > 2).mean()), 4),
                  '| share < -1:', round(float((prio[sign != 0] < -1).mean()), 4), flush=True)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=t_, genes=g_, priority=prio.astype(np.float32))
        live = sign != 0
        print(ctx, 'net consensus on emitted entries: share >= 2:', round(float((net[live] >= 2).mean()), 4),
              '| share <= -1:', round(float((net[live] <= -1).mean()), 4), flush=True)


if __name__ == '__main__':
    main()
