"""Per-cell (DE) moment: the incumbent LFC blended with multi-source count fusion in log2 space.

On H1, through the emitter and the official scorer with the pooled moment held fixed, a 50% blend
raised all four Wilcoxon members (nmae -0.0305 -> -0.0117, fid -0.0980 -> -0.0860, reach 0.0890 ->
0.1015, jac 0.0004 -> 0.0037; overall 0.1262 -> 0.1337). The fusion is a log2 ratio of each source's
pseudo-UMI-shrunk pseudobulk to its own non-targeting profile at a 5 CPM pseudocount, centred on the
source's common response, restricted to the genes the incumbent predicts at all (it zeroes genes
below 0.5 CPM in the destination). Directions are unit-normalised per target and the blend carries
the incumbent's per-target norm, so the per-cell amplitude is unchanged.
"""
from pathlib import Path
import argparse
import json

import numpy as np

import vcc26.pooled_fusion as pf
from vcc26.pooled_fusion import fuse, load_source

DATA = Path.home() / 'vcc-data'
WEIGHTS = {'replogle_k562_gwps': 1, 'viperturb_k562': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
           'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}


def blend(lfc, fused, mu):
    fused = np.where(lfc == 0, 0.0, fused)
    nI = np.linalg.norm(lfc, axis=1, keepdims=True)
    nF = np.linalg.norm(fused, axis=1, keepdims=True)
    out = (1 - mu) * lfc / np.maximum(nI, 1e-12) + mu * fused / np.maximum(nF, 1e-12)
    out = out / np.maximum(np.linalg.norm(out, axis=1, keepdims=True), 1e-12) * nI
    return np.where(nI > 0, out, lfc)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--incumbent-dir', type=Path, default=DATA / 'submissions/20260929_cap_grade/effects')
    p.add_argument('--out-dir', type=Path, required=True)
    p.add_argument('--mu', type=float, default=0.5)
    p.add_argument('--contexts', default='ABC')
    p.add_argument('--eps-cpm', type=float, default=5.0)
    a = p.parse_args()
    pf.SPACE.update(kind='ratio', eps_cpm=a.eps_cpm)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    meta = {'mu': a.mu, 'eps_cpm': a.eps_cpm, 'weights': WEIGHTS, 'contexts': {}}
    fused_cache = {}
    for ctx in a.contexts:
        with np.load(a.incumbent_dir / f'{ctx}.npz') as f:
            targets, genes, lfc = f['targets'].astype(str), f['genes'].astype(str), f['lfc'].astype(np.float64)
        key = tuple(targets)
        if key not in fused_cache:
            sources = [load_source(n, targets, genes, center=True) for n in WEIGHTS]
            fused_cache[key] = fuse(sources, WEIGHTS, len(targets), len(genes))[0]
        out = blend(lfc, fused_cache[key], a.mu)
        np.savez_compressed(a.out_dir / f'{ctx}.npz', targets=targets, genes=genes, lfc=out)
        cos = [(out[i] @ lfc[i]) / (np.linalg.norm(out[i]) * np.linalg.norm(lfc[i]))
               for i in range(len(lfc)) if np.linalg.norm(lfc[i]) > 0]
        meta['contexts'][ctx] = {'median_cos_with_incumbent': float(np.median(cos))}
        print(ctx, meta['contexts'][ctx], flush=True)
    (a.out_dir / 'config.json').write_text(json.dumps(meta, indent=1))


if __name__ == '__main__':
    main()
