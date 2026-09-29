"""The ceiling on transfer: how well does a target's true response in one context
predict its true response in another?

Every model we have built, and every one we could build from the atlas, predicts a
held-out context's response from the same target's response elsewhere. So there is a
bound on the whole family that owes nothing to any model: hand it the *measured*
effect in the source context, noise-corrected on both sides, and ask what cosine it
reaches. If that number is far below the 0.53 the leader's expression error implies,
the leader is not transferring, and neither should we.

Both sides use split halves, so the correlation is corrected for sampling noise on
the source and on the destination: the source's two halves estimate its signal norm,
the destination's estimate its own, and the cross term uses opposite halves so no
noise is shared. The perturbed gene's own row is removed, as the metric removes it.
"""
from pathlib import Path
import argparse
import itertools
import time

import numpy as np
import pandas as pd

from vcc26.atlas import CONTROL, Screen, profile
from vcc26.provenance import atomic_json, file_identity

DATA = Path.home() / 'vcc-data'
OUT = DATA / 'campaign/20260912/transfer_ceiling'


def axis():
    return pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()


def essential():
    names = set()
    for n in ['replogle_k562_essential', 'replogle_rpe1']:
        names |= set(pd.read_parquet(DATA / f'signatures/{n}.stats.pert.parquet').target)
    return names - {CONTROL}


def halves(screen, targets, genes, names):
    """Split-half effects with each target's own gene zeroed."""
    s = screen.halves(targets, genes)
    c = screen.control_halves(genes)
    a = profile(s[0]) - profile(c[0])[None, :]
    b = profile(s[1]) - profile(c[1])[None, :]
    column = {g: i for i, g in enumerate(names)}
    for i, t in enumerate(targets):
        if t in column:
            a[i, column[t]] = b[i, column[t]] = 0.0
    return a, b


def pair(x, y, names_all, n, min_cells, seed, exclude):
    genes = np.flatnonzero(x.measured & y.measured)
    names = names_all[genes]
    shared = [t for t in x.targets.target
              if t != CONTROL and t not in exclude
              and x.cells.get(t, 0) >= min_cells and y.cells.get(t, 0) >= min_cells]
    if len(shared) > n:
        shared = sorted(np.random.default_rng(seed).choice(shared, size=n, replace=False).tolist())
    else:
        shared = sorted(shared)
    if len(shared) < 20:
        return None
    xa, xb = halves(x, shared, genes, names)
    ya, yb = halves(y, shared, genes, names)
    # Signal norms from each side's own halves; the cross term pairs opposite halves,
    # so no sampling noise is shared between the two factors of the correlation.
    sx = float((xa * xb).sum())
    sy = float((ya * yb).sum())
    cross = 0.5 * float((xa * yb).sum() + (xb * ya).sum())
    mx, my = 0.5 * (xa + xb), 0.5 * (ya + yb)
    plug = float((mx * my).sum())
    plug_norm = np.sqrt(float((mx * mx).sum()) * float((my * my).sum()))
    per = []
    for i in range(len(shared)):
        nx, ny = float((xa[i] * xb[i]).sum()), float((ya[i] * yb[i]).sum())
        if nx > 0 and ny > 0:
            per.append(0.5 * float((xa[i] * yb[i]).sum() + (xb[i] * ya[i]).sum()) / np.sqrt(nx * ny))
    return {'targets': len(shared), 'genes': int(len(genes)),
            'corrected_cosine': cross / np.sqrt(sx * sy) if sx > 0 and sy > 0 else float('nan'),
            'plugin_cosine': plug / plug_norm if plug_norm > 0 else float('nan'),
            'source_signal_share': sx / float((mx * mx).sum()) if sx > 0 else float('nan'),
            'per_target_median': float(np.median(per)) if per else float('nan'),
            'per_target_q90': float(np.quantile(per, 0.9)) if per else float('nan'),
            'per_target_usable': len(per)}


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--screens', default='K562=replogle_k562_gwps,HCT116=orion_hct116,'
                                        'HEK293T=orion_hek293t,TcellRest=tcell_rest,Jurkat=nadig_jurkat,HepG2=nadig_hepg2')
    p.add_argument('--n', type=int, default=400)
    p.add_argument('--min-cells', type=int, default=100)
    p.add_argument('--keep-essential', action='store_true')
    a = p.parse_args()
    names_all = axis()
    exclude = set() if a.keep_essential else essential()
    screens = {}
    for item in a.screens.split(','):
        key, _, value = item.partition('=')
        try:
            screens[key] = Screen.load(value)
        except FileNotFoundError:
            print(f'  skipping {key}: {value} not built', flush=True)
    rows = []
    for u, v in itertools.combinations(screens, 2):
        started = time.time()
        result = pair(screens[u], screens[v], names_all, a.n, a.min_cells, 0, exclude)
        if result is None:
            print(f'{u} x {v}: too few shared targets', flush=True)
            continue
        result.update(source=u, destination=v, seconds=round(time.time() - started, 1))
        rows.append(result)
        print(f'{u:9s} x {v:9s} {result["targets"]:4d} targets  corrected cosine '
              f'{result["corrected_cosine"]:6.3f}  plug-in {result["plugin_cosine"]:6.3f}  '
              f'per-target median {result["per_target_median"]:6.3f}  ({result["seconds"]:.0f}s)', flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    atomic_json(OUT / 'ceiling.json', {'rows': rows, 'n': a.n, 'min_cells': a.min_cells,
                                       'essential_excluded': not a.keep_essential,
                                       'code': file_identity(__file__)})
    if rows:
        print()
        print(pd.DataFrame(rows)[['source', 'destination', 'targets', 'corrected_cosine',
                                  'plugin_cosine', 'per_target_median', 'per_target_q90']].round(3).to_string(index=False))
