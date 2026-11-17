"""Write a pooled-moment effects directory with a per-context bulk alpha folded in (lfc x alpha_ctx).

    python scripts/pipeline/ctx_alpha.py <bulk_dir> <out_dir> A:1.24,B:1.284,C:1.293

`build_from_effects.py --bulk-alpha` is one global scale; the mse calibration (B / claim ~ 0.92, `measure_claim.py`) is per
context, so the scale is applied to each context's file here and the build then runs at --bulk-alpha 1.0.
"""
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import json
import sys

import numpy as np


def main():
    src, dst, spec = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    alpha = {k: float(v) for k, v in (x.split(':') for x in spec.split(',') if x)}
    dst.mkdir(parents=True, exist_ok=True)
    for ctx, s in alpha.items():
        with np.load(src / f'{ctx}.npz') as f:
            d = {k: f[k] for k in f.files}
        d['lfc'] = d['lfc'] * s
        np.savez_compressed(dst / f'{ctx}.npz', **d)
    (dst / 'config.json').write_text(json.dumps({'source': str(src), 'bulk_alpha_per_context': alpha}, indent=1))
    print(json.dumps({'source': str(src), 'out': str(dst), 'alpha': alpha}), flush=True)


if __name__ == '__main__':
    main()
