"""f24a vs the incumbent f23cf, cell by cell (build_f24a.sh check; read-only).

The only intended difference is the pooled moment of the rows `--cis-repair` touched. Per context:
  * obs (target labels and order) identical;
  * rows the repair did NOT touch: all 400 cells byte-identical when the context's alpha did not change (the
    emitter's random stream is aligned row by row); if alpha changed, reported instead (every carrier moves);
  * repaired rows: realised pooled change (pseudobulk log2 vs the released controls) at the repaired genes, against
    the intended H1 Flex profile; the per-cell mean of the called genes (what the DE members read) nearly unchanged.
Exit 1 on an obs mismatch, an unexpected change in an untouched row, or a repaired entry moving the wrong way.
    compare_to_incumbent.py <new.h5ad> <incumbent.h5ad> <new build.json> --out <json>
"""
from __future__ import annotations

from pathlib import Path
import argparse
import json
import os
import sys

import anndata as ad
import numpy as np
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from build_from_effects import load_effects  # noqa: E402
from build_streaming import cis_repair_mask  # noqa: E402
from vcc26 import challenge  # noqa: E402

TS = 5e4
# 11-02 06:37Z: the first version flagged ln > li + 1e-9, finer than float renormalisation: 3 low-expression entries
# with IDENTICAL counts (2->2, 1->1, 3->3) moved by ~2e-7 log2 because their row's total changed, and the build stopped.
# A wrong-way move is now a rise in the entry's pooled COUNT, or a realised log2 rise above 1e-3.
RISE_TOL = 1e-3


def wrong_way(count_new, count_inc, l2_new, l2_inc):
    """True when a repaired entry moved UP: more pooled counts than the incumbent, or a realised log2 rise > RISE_TOL."""
    return bool(count_new > count_inc or (l2_new - l2_inc) > RISE_TOL)


# the criterion must reject what it exists to catch, and accept renormalisation noise
assert wrong_way(3, 2, -0.10, -0.20) and wrong_way(5, 5, 0.01, -0.5)
assert not wrong_way(2, 2, 0.224034 + 2.4e-7, 0.224034) and not wrong_way(1, 3, -1.8, -0.001)


def ctx_block(path, ctx):
    b = ad.read_h5ad(path, backed='r')
    try:
        m = (b.obs['context'].astype(str) == ctx).to_numpy()
        rows = np.flatnonzero(m)
        x = b[rows].to_memory()
    finally:
        b.file.close()
    return x.obs['target_gene'].astype(str).to_numpy(), sp.csr_matrix(x.X)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('new', type=Path)
    p.add_argument('inc', type=Path)
    p.add_argument('build', type=Path)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    rec = json.loads(a.build.read_text())
    inc_rec = json.loads((a.inc.parent / 'prediction.build.json').read_text())
    genes = challenge.axis().astype(str)
    targets = list(challenge.panel())
    out, bad = {}, []
    for ctx in rec['contexts']:
        bulk = load_effects(rec['inputs'][ctx]['bulk']['path'], targets, genes)
        mask, val = cis_repair_mask(ctx, bulk, targets, genes)
        rep_rows = set(np.flatnonzero(mask.any(axis=1)).tolist())
        alpha_new, alpha_inc = rec['contexts'][ctx]['alpha'], inc_rec['contexts'][ctx]['alpha']
        same_alpha = abs(alpha_new - alpha_inc) < 1e-12
        tn, Xn = ctx_block(a.new, ctx)
        ti, Xi = ctx_block(a.inc, ctx)
        if not np.array_equal(tn, ti):
            bad.append(f'{ctx}: obs differ'); continue
        ctrl = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ctx}.h5ad').X)
        cs = np.asarray(ctrl.sum(axis=0)).ravel().astype(np.float64); cs /= cs.sum()
        untouched_diff, touched_same = [], 0
        moves, wrong = [], 0
        cell_mean_rel = []
        for r, t in enumerate(targets):
            idx = np.flatnonzero(tn == t)
            A, B = Xn[idx], Xi[idx]
            identical = (A != B).nnz == 0
            if r not in rep_rows:
                if not identical:
                    untouched_diff.append(t)
                continue
            if identical:
                touched_same += 1
            ca = np.asarray(A.sum(axis=0)).ravel().astype(np.float64)
            cb = np.asarray(B.sum(axis=0)).ravel().astype(np.float64)
            sa, sb = ca / ca.sum(), cb / cb.sum()
            for g in np.flatnonzero(mask[r]):
                ln = np.log2((sa[g] + 1e-12) / (cs[g] + 1e-12))
                li = np.log2((sb[g] + 1e-12) / (cs[g] + 1e-12))
                moves.append((t, genes[g], float(val[r, g]), li, ln))
                if wrong_way(ca[g], cb[g], ln, li):   # the repair must not raise the gene's pooled level
                    wrong += 1
            # per-cell mean (CPM) of all genes: what the DE members read; should barely move
            def cpm_mean(X):
                lib = np.maximum(np.asarray(X.sum(axis=1)).ravel(), 1)
                return np.asarray(X.multiply(1e6 / lib[:, None]).mean(axis=0)).ravel()
            ma, mb = cpm_mean(A), cpm_mean(B)
            live = mb > 5
            cell_mean_rel.append(float(np.median(np.abs(ma[live] - mb[live]) / mb[live])))
        mv = np.array([(m[2], m[3], m[4]) for m in moves]) if moves else np.zeros((0, 3))
        out[ctx] = {'alpha_new': alpha_new, 'alpha_f23cf': alpha_inc, 'alpha_unchanged': same_alpha,
                    'repaired_rows': len(rep_rows), 'repaired_entries': int(mask.sum()),
                    'untouched_rows_differing': len(untouched_diff), 'untouched_examples': untouched_diff[:5],
                    'repaired_rows_unchanged': touched_same, 'repaired_entries_raised': wrong,
                    'realised_log2_at_repaired_median': {'f23cf': float(np.median(mv[:, 1])) if len(mv) else None,
                                                          'f24a': float(np.median(mv[:, 2])) if len(mv) else None,
                                                          'intended_profile': float(np.median(mv[:, 0])) if len(mv) else None},
                    'per_cell_mean_median_rel_change_repaired_rows': float(np.median(cell_mean_rel)) if cell_mean_rel else None}
        if same_alpha and untouched_diff:
            bad.append(f'{ctx}: {len(untouched_diff)} untouched rows differ although alpha is unchanged')
        if wrong:
            bad.append(f'{ctx}: {wrong} repaired entries moved UP')
        print(ctx, json.dumps(out[ctx]), flush=True)
    summary = {'contexts': out, 'failures': bad}
    a.out.write_text(json.dumps({'summary': summary}, indent=1))
    if bad:
        print('FAIL:', bad)
        return 1
    print('compare OK')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
