"""Held-out test: re-express each source's pooled effect at the DESTINATION's expression level.

Sources' effects are estimated in their own pooled space, d_s = log1p(TS q) - log1p(TS p_s), and the
fusion adds them in the destination's space. A gene the destination expresses far below the source
then receives the source's full log-space shift: an increase at a gene silent in the destination is
created out of nothing, and a decrease is only floored, not shrunk. The scored space moves a gene by
roughly d * s_dest / s_src, where s(p) = TS p / (1 + TS p) is the local slope of log1p(TS p) in log p.

Modes (applied per source, before fusion):
  sens       d * min(1, s_dest / s_src)                      first-order, shrink only
  exact      log1p(TS p_dest r) - log1p(TS p_dest) with r the source's fold change, |.| capped at |d|
  sens_free  d * s_dest / s_src, ratio clipped to [0, 4]      first-order, may amplify
Everything else (incumbent, blend, amplitude, cis x8, centring, weights) is the G1 pooled recipe.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import copy
import json
import sys

import numpy as np

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pooled_eval import BASE_W, Truth
from vcc26.pooled_fusion import TS


def slope(p):
    x = TS * p
    return x / (1.0 + x)


def reexpress(src, dest_control, mode):
    out = copy.copy(src)
    s_src = slope(src.control)[None, :]
    s_dst = slope(dest_control)[None, :]
    for attr in ('d', 'da', 'db'):
        d = getattr(src, attr).astype(np.float64)
        if mode in ('sens', 'sens_free'):
            ratio = np.divide(s_dst, s_src, out=np.zeros_like(s_dst), where=s_src > 0)
            ratio = np.minimum(ratio, 1.0) if mode == 'sens' else np.clip(ratio, 0.0, 4.0)
            new = d * ratio
        elif mode == 'exact':
            base_s = np.log1p(TS * src.control)[None, :]
            with np.errstate(divide='ignore', invalid='ignore'):
                r = np.expm1(np.maximum(base_s + d, 0.0)) / np.expm1(base_s)
            r = np.where(np.isfinite(r) & (src.control[None, :] > 0), r, 1.0)
            new = np.log1p(TS * dest_control[None, :] * r) - np.log1p(TS * dest_control)[None, :]
            new = np.sign(new) * np.minimum(np.abs(new), np.abs(d))
        else:
            raise ValueError(mode)
        new[:, ~src.measured] = 0.0
        setattr(out, attr, new.astype(np.float32))
    return out


def main():
    names = sys.argv[1].split(',') if len(sys.argv) > 1 else ['vcc2025_h1', 'orion_hct116', 'orion_hek293t', 'viperturb_k562']
    out = DATA_ROOT / 'campaign/20261005/pooled_reexpress_eval.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for n in names:
        t = Truth(n)
        plain = t.sources(True)
        # Diagnostic: how much fused energy sits where the destination is far less sensitive than the source.
        for mode in ('none', 'sens', 'exact', 'sens_free'):
            if mode != 'none':
                t.cache[('src', True)] = [reexpress(s, t.T.control, mode) for s in plain]
            else:
                t.cache[('src', True)] = plain
            for lam in (0.35, 0.50):
                C, P = t.score(dict(BASE_W), True, lam, 8.0)
                rows.append({'truth': n, 'mode': mode, 'lam': lam, 'C': C, 'pds': P})
                print(f'{n:16s} {mode:10s} lam={lam:.2f}  C {C:.4f}  pds {P:.4f}', flush=True)
        t.cache[('src', True)] = plain
        out.write_text(json.dumps(rows, indent=1))
    for mode in ('none', 'sens', 'exact', 'sens_free'):
        for lam in (0.35, 0.50):
            r = [x for x in rows if x['mode'] == mode and x['lam'] == lam]
            print(f'MEAN {mode:10s} lam={lam:.2f}  C {np.mean([x["C"] for x in r]):.4f}  pds {np.mean([x["pds"] for x in r]):.4f}')


if __name__ == '__main__':
    main()
