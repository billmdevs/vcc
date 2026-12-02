"""Track B substrate: a leave-one-context-out training corpus of perturbation responses.

For every atlas screen and every target it measures with enough cells, write the pooled
scorer-space effect of each independent half:

    delta = log1p(TS * p_target) - log1p(TS * p_control),  TS = 5e4

Both halves are kept because every honest quantity downstream needs them: <dA, dB> is an
unbiased estimate of the noise-free energy, and a model trained on half A can only be scored
against half B. Stored float16 on the 18,533-gene challenge axis with a per-screen measured
mask, so screens that assay different gene sets stay comparable.

Only targets measured in at least `--min-screens` screens are kept: a target no other context
has seen gives the cross-context model no input to transfer from.

    python scripts/data/build_xcontext_corpus.py --out data/corpus_xctx
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd

from vcc26 import challenge
from vcc26.atlas import ATLAS, Screen, profile

SCREENS = [
    'replogle_k562_gwps', 'replogle_k562_essential', 'viperturb_k562_filtered',
    'replogle_rpe1', 'nadig_hepg2', 'nadig_jurkat',
    'orion_hct116', 'orion_hek293t', 'kolf2026',
    'tcell_rest', 'tcell_stim8hr', 'tcell_stim48hr',
    'telohaec_schnitzler', 'vcc2025_h1_full', 'whitehead_h1',
]
# screens that are the same biological context: never let one predict another
FAMILY = {
    'replogle_k562_gwps': 'K562', 'replogle_k562_essential': 'K562',
    'viperturb_k562_filtered': 'K562', 'replogle_rpe1': 'RPE1', 'nadig_hepg2': 'HEPG2',
    'nadig_jurkat': 'JURKAT', 'orion_hct116': 'HCT116', 'orion_hek293t': 'HEK293T',
    'kolf2026': 'IPSC', 'tcell_rest': 'TCELL', 'tcell_stim8hr': 'TCELL',
    'tcell_stim48hr': 'TCELL', 'telohaec_schnitzler': 'TELOHAEC',
    'vcc2025_h1_full': 'H1', 'whitehead_h1': 'H1',
}
# Orion HCT116 and HEK293T are one lab, one library and one platform; so are the T-cell states.
LAB = {'orion_hct116': 'ORION', 'orion_hek293t': 'ORION',
       'tcell_rest': 'MARSON', 'tcell_stim8hr': 'MARSON', 'tcell_stim48hr': 'MARSON'}
CONTROL = 'non-targeting'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--min-cells', type=int, default=40)
    p.add_argument('--min-screens', type=int, default=2)
    p.add_argument('--max-targets', type=int, default=20000)
    p.add_argument('--chunk', type=int, default=1500)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    axis = challenge.axis()
    ng = len(axis)
    panel = set(challenge.panel())

    # ---- pass 1: which targets does each screen measure deeply enough
    have: dict[str, list[str]] = {}
    for name in SCREENS:
        try:
            s = Screen.load(name)
        except FileNotFoundError:
            print(f'skip {name}: not built', flush=True)
            continue
        tab = s.targets.set_index('target')
        cells = tab.cells_a + tab.cells_b
        have[name] = [t for t in s.targets.target
                      if t != CONTROL and cells.get(t, 0) >= a.min_cells]
        print(f'{name:26s} {len(have[name]):6d} targets >= {a.min_cells} cells', flush=True)

    count: dict[str, int] = {}
    for name, ts in have.items():
        for t in ts:
            count[t] = count.get(t, 0) + 1
    keep = sorted(t for t, c in count.items() if c >= a.min_screens)
    # the challenge panel always rides along, even where only one screen covers it
    keep = sorted(set(keep) | {t for t in panel if count.get(t, 0) >= 1})
    if len(keep) > a.max_targets:
        # prefer the most widely measured targets, panel first
        keep = sorted(keep, key=lambda t: (t not in panel, -count[t]))[:a.max_targets]
        keep = sorted(keep)
    index = {t: i for i, t in enumerate(keep)}
    print(f'\ncorpus: {len(keep)} targets ({sum(t in panel for t in keep)} of the challenge panel)',
          flush=True)

    meta = {'axis_sha': challenge.CHALLENGE.name, 'n_genes': ng, 'targets': keep,
            'min_cells': a.min_cells, 'min_screens': a.min_screens, 'screens': {}}

    # ---- pass 2: write each screen's two halves
    for name, ts in have.items():
        s = Screen.load(name)
        genes = np.flatnonzero(s.measured)
        mine = [t for t in ts if t in index]
        if len(mine) < 50:
            print(f'{name:26s} only {len(mine)} corpus targets, skipped', flush=True)
            continue
        rows = np.array([index[t] for t in mine])
        ctrl = s.control_halves(genes)
        cprof = (profile(ctrl[0]), profile(ctrl[1]))
        out = {h: np.lib.format.open_memmap(a.out / f'{name}.h{h}.npy', mode='w+',
                                            dtype=np.float16, shape=(len(mine), ng))
               for h in (0, 1)}
        for start in range(0, len(mine), a.chunk):
            block = mine[start:start + a.chunk]
            raw = s.halves(block, genes)
            for h in (0, 1):
                d = profile(raw[h]) - cprof[h]
                buf = np.zeros((len(block), ng), dtype=np.float16)
                buf[:, genes] = d.astype(np.float16)
                out[h][start:start + len(block)] = buf
            print(f'  {name} {start + len(block)}/{len(mine)}', flush=True)
        for h in (0, 1):
            out[h].flush()
            del out[h]
        np.save(a.out / f'{name}.mask.npy', s.measured)
        tab = s.targets.set_index('target')
        pd.DataFrame({'target': mine, 'corpus_row': rows,
                      'cells': [int(tab.cells_a.get(t, 0) + tab.cells_b.get(t, 0)) for t in mine]}
                     ).to_csv(a.out / f'{name}.targets.csv', index=False)
        # the context's own control profile, which is the only thing we get for A/B/C
        np.save(a.out / f'{name}.control.npy',
                ((cprof[0] + cprof[1]) / 2).astype(np.float32))
        meta['screens'][name] = {'family': FAMILY[name], 'lab': LAB.get(name, name),
                                 'n_targets': len(mine), 'n_genes': int(len(genes))}
        print(f'{name:26s} WROTE {len(mine)} targets', flush=True)

    (a.out / 'corpus.json').write_text(json.dumps(meta, indent=1))
    print('\ndone ->', a.out, flush=True)


if __name__ == '__main__':
    main()
