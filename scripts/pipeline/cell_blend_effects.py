"""Per-cell (DE) moment: the incumbent LFC blended with multi-source count fusion in log2 space.

On H1, through the emitter and the official scorer with the pooled moment held fixed, a 50% blend
raised all four Wilcoxon members (nmae -0.0305 -> -0.0117, fid -0.0980 -> -0.0860, reach 0.0890 ->
0.1015, jac 0.0004 -> 0.0037; overall 0.1262 -> 0.1337). The fusion is a log2 ratio of each source's
pseudo-UMI-shrunk pseudobulk to its own non-targeting profile at a 5 CPM pseudocount, centred on the
source's common response, restricted to the genes the incumbent predicts at all (it zeroes genes
below 0.5 CPM in the destination). Directions are unit-normalised per target and the blend carries
the incumbent's per-target norm, so the per-cell amplitude is unchanged.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import numpy as np

import vcc26.pooled_fusion as pf
from vcc26.pooled_fusion import fuse, load_source

DATA = DATA_ROOT
WEIGHTS = {'replogle_k562_gwps': 1, 'viperturb_k562': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
           'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}


def blend(lfc, fused, mu, fill=None):
    """`fill` (FB1, 10-22): a boolean gene mask (e.g. tested genes, control CPM > 5) where the fused sources are kept even
    if the incumbent is 0 there -- the incumbent is also 0 on tested genes its corpora never measured. None = shipped."""
    if fill is None:
        fused = np.where(lfc == 0, 0.0, fused)
    else:
        fused = np.where((lfc == 0) & ~np.asarray(fill, dtype=bool)[None, :], 0.0, fused)
    nI = np.linalg.norm(lfc, axis=1, keepdims=True)
    nF = np.linalg.norm(fused, axis=1, keepdims=True)
    out = (1 - mu) * lfc / np.maximum(nI, 1e-12) + mu * fused / np.maximum(nF, 1e-12)
    out = out / np.maximum(np.linalg.norm(out, axis=1, keepdims=True), 1e-12) * nI
    return np.where(nI > 0, out, lfc)


def fill_dead_rows(cell, lfc, fused, cpm, min_cpm=0.5):
    """DH1 (10-22): a target whose incumbent row is all zero gets its fused direction instead of a zero head.

    `blend` zeroes the fused vector wherever the incumbent is zero, so a target the incumbent's corpora do not cover
    leaves the per-cell head at zero and the target emits no DE calls (fid and reach 0). Here such a row takes the
    fused direction masked to genes with context control CPM >= `min_cpm` (the incumbent's own gene mask), scaled to
    the median norm of the context's live rows. Rows with an incumbent are untouched. Returns (cell, filled rows)."""
    nI = np.linalg.norm(lfc, axis=1)
    f = np.where((cpm >= min_cpm)[None, :], fused, 0.0)
    nF = np.linalg.norm(f, axis=1)
    dead = (nI == 0) & (nF > 0)
    if not dead.any() or not (nI > 0).any():
        return cell, np.flatnonzero(dead)
    scale = float(np.median(np.linalg.norm(cell[nI > 0], axis=1)))
    out = cell.copy()
    out[dead] = f[dead] / nF[dead, None] * scale
    return out, np.flatnonzero(dead)


def mix_model(cell, pred, w, mask_support=False, tested=None):
    """VM1 (10-22): the entry model's unit prediction mixed into the per-cell head, row norms kept.

    c' = |c| unit((1 - w) unit(c) + w unit(pred)) on rows where both are non-zero; other rows unchanged. Sign agreement
    is what the DE head carries, and sign(log2(q/p)) = sign(log1p(TS q) - log1p(TS p)), so the pooled-space model
    direction can be mixed into the log2-space head as the fused sources already are. Returns (cell, rows mixed)."""
    if mask_support == 2:                   # VM1c: the head's support plus every tested gene (control CPM > 5)
        pred = np.where((cell == 0) & ~np.asarray(tested, dtype=bool)[None, :], 0.0, pred)
    elif mask_support:                      # VM1m: the mix adds no support (pred is 0 where the head is 0)
        pred = np.where(cell == 0, 0.0, pred)
    nc = np.linalg.norm(cell, axis=1)
    nm = np.linalg.norm(pred, axis=1)
    both = (nc > 0) & (nm > 0)
    out = cell.copy()
    mixed = (1 - w) * cell[both] / nc[both, None] + w * pred[both] / nm[both, None]
    out[both] = mixed / np.maximum(np.linalg.norm(mixed, axis=1, keepdims=True), 1e-12) * nc[both, None]
    return out, np.flatnonzero(both)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--incumbent-dir', type=Path, default=DATA / 'submissions/20260929_cap_grade/effects')
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--mu', type=float, default=0.5)
    p.add_argument('--contexts', default='', help='context letters (default: the bundle manifest)')
    p.add_argument('--eps-cpm', type=float, default=5.0)
    p.add_argument('--se-shrink', type=float, default=0.0,
                   help='if > 0, shrink every source entry by its own sampling noise before fusion (H1: c 2 with the per-cell '
                        'control-PCA smoothing +0.0056, journal 10-06)')
    p.add_argument('--source-weight', default='',
                   help='name:weight pairs that SET a source weight, adding atlas sources outside the default set')
    p.add_argument('--kd-scale', type=float, default=0.0,
                   help="if > 0, weight each source per TARGET by its own on-target knockdown (`knockdown_factor`): full "
                        "weight at <= -(0.5 + scale) log2, 0.05 at >= -0.5")
    p.add_argument('--expr-gamma', type=float, default=0.0,
                   help="if > 0, weight each source per gene by its own pooled-space slope^gamma in the fusion (H1 fixture, "
                        "journal 10-08: nmae 0.9147 -> 0.9109, reach 0.2273 -> 0.2301 at gamma 1)")
    p.add_argument('--dead-fallback', type=int, default=0,
                   help='1: targets with an all-zero incumbent row get the fused direction (DH1, 10-22); 0 = shipped')
    p.add_argument('--model-dir', type=Path, default=None,
                   help='VM1 (10-22): <dir>/<ctx>.npz entry-model predictions (the v7 END model) mixed into the head')
    p.add_argument('--model-w', type=float, default=0.0, help='VM1 mix weight (0 = shipped; fixtures 0.3)')
    p.add_argument('--model-mask-support', type=int, default=0,
                   help='1 = VM1m: model prediction masked to the head support; 2 = VM1c: support plus tested genes')
    p.add_argument('--fill-tested', type=int, default=0,
                   help='FB1 (10-22): keep the fused sources on tested genes (control CPM > 5) where the incumbent is 0')
    a = p.parse_args()
    weights = dict(WEIGHTS)
    for item in filter(None, a.source_weight.split(',')):
        name, _, w = item.partition(':')
        if not (pf.ATLAS / name / 'targets.csv').exists():
            raise ValueError(f'unknown atlas source {name}')
        weights[name] = float(w)
    pf.SPACE.update(kind='ratio', eps_cpm=a.eps_cpm)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    meta = {'mu': a.mu, 'eps_cpm': a.eps_cpm, 'weights': weights, 'se_shrink': a.se_shrink, 'contexts': {}}
    if a.expr_gamma > 0:
        meta['expr_gamma'] = a.expr_gamma
    if a.kd_scale > 0:
        meta['kd_scale'] = a.kd_scale
    fused_cache = {}
    from vcc26 import challenge
    for ctx in (a.contexts or ''.join(challenge.contexts())):
        with np.load(a.incumbent_dir / f'{ctx}.npz') as f:
            targets, genes, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
        key = tuple(targets)
        if key not in fused_cache:
            sources = [load_source(n, targets, genes, center=True) for n in weights if weights[n] > 0]
            if a.se_shrink > 0:
                from vcc26.pooled_fusion import se_shrink
                sources = [se_shrink(src, a.se_shrink) for src in sources]
            fused_cache[key] = fuse(sources, weights, len(targets), len(genes), expr_gamma=a.expr_gamma, kd_scale=a.kd_scale)[0]
        cpm = None
        if a.dead_fallback or a.fill_tested or a.model_mask_support == 2:
            counts = challenge.controls(ctx).astype(np.float64).tocsr()
            depth = np.maximum(np.asarray(counts.sum(axis=1)).ravel(), 1.0)
            cpm = np.asarray(counts.multiply(1e6 / depth[:, None]).mean(axis=0)).ravel()
        out = blend(lfc, fused_cache[key], a.mu, fill=(cpm > 5.0) if a.fill_tested else None)
        if a.fill_tested:
            meta.setdefault('fill_tested', {})[ctx] = {'support_median': float(np.median((out != 0).sum(axis=1)))}
            print(ctx, 'FB1: fused kept on tested genes; support per row median',
                  meta['fill_tested'][ctx]['support_median'], flush=True)
        if a.dead_fallback:
            out, filled = fill_dead_rows(out, lfc, fused_cache[key], cpm)
            meta.setdefault('dead_fallback', {})[ctx] = [str(targets[i]) for i in filled]
            print(ctx, 'dead-head fallback filled', [str(targets[i]) for i in filled], flush=True)
        if a.model_w > 0:
            with np.load(a.model_dir / f'{ctx}.npz') as f:
                mt, mg, mp = f['targets'].astype(str), f['genes'].astype(str), f['pred'].astype(np.float64)
            if not ((mt == targets).all() and (mg == genes).all()):
                raise ValueError(f'{ctx}: --model-dir targets/genes do not match the incumbent effects')
            support = (out != 0).sum(axis=1)
            out, rows = mix_model(out, mp, a.model_w, mask_support=int(a.model_mask_support),
                                  tested=(cpm > 5.0) if cpm is not None else None)
            meta.setdefault('model_mix', {})[ctx] = {'dir': str(a.model_dir), 'w': a.model_w, 'rows': int(len(rows)),
                                                     'mask_support': int(a.model_mask_support),
                                                     'support_median_before_after': [float(np.median(support)),
                                                                                     float(np.median((out != 0).sum(axis=1)))]}
            print(ctx, f'VM1: entry model mixed at {a.model_w} into {len(rows)} rows', flush=True)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=targets, genes=genes, lfc=out)
        cos = [(out[i] @ lfc[i]) / (np.linalg.norm(out[i]) * np.linalg.norm(lfc[i]))
               for i in range(len(lfc)) if np.linalg.norm(lfc[i]) > 0]
        meta['contexts'][ctx] = {'median_cos_with_incumbent': float(np.median(cos))}
        print(ctx, meta['contexts'][ctx], flush=True)
    (a.out_dir / 'config.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
