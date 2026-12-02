"""Export an atlas screen's control cells for Arc's PIE, and list its responsive targets.

PIE (`arcinstitute/PIE_replogle_xdataset`) predicts p_de / lfc_pred / delta_p_pred for a
(context, perturbation) pair from knowledge sources plus the context's own control cells. To ask
whether its call ordering beats ours we need a screen with measured truth that PIE did NOT train
on. Tahoe, Jiang, ARC VCC 25 and Orion are its training sets, so `kolf2026`, `telohaec_schnitzler`
and the T-cell screens are clean; anything H1 is contaminated through ARC VCC 25.

Writes, per screen: a controls h5ad on the screen's own measured genes intersected with PIE's
`gene_text` vocabulary, and a PIE query file over that screen's most responsive targets. The
context is named after the screen, which is absent from PIE's `context_text`, so the run falls
back on control means and evidence -- the same regime as our own contexts B and C.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26 import challenge
from vcc26.atlas import ATLAS


def gene_text_keys(sources_root: Path) -> set[str]:
    meta = next(sources_root.glob('*/gene_text/meta.json'), None)
    if meta is None:
        raise SystemExit(f'no gene_text/meta.json under {sources_root}; run pie infer once first')
    return set(json.loads(meta.read_text())['keys'])


def main():
    p = argparse.ArgumentParser()
    p.add_argument('screens', nargs='+')
    p.add_argument('--corpus', type=Path, default=DATA_ROOT / 'corpus_xctx')
    p.add_argument('--sources-root', type=Path,
                   default=Path('/mnt/scidrive/pie/data/hf/datasets/arcinstitute/pie_sources'))
    p.add_argument('--out-root', type=Path, default=Path('/mnt/scidrive/pie/fixture'))
    p.add_argument('--n-targets', type=int, default=300)
    p.add_argument('--panel', action='store_true',
                   help='query the challenge-panel targets the screen covers with <A,B> > 0 instead of its most responsive')
    p.add_argument('--context-name', default='', help='screen:pie_context[,...] (e.g. a PIE context_text key)')
    a = p.parse_args()

    import sys
    sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
    from xcontext_gate import Corpus
    from xcontext_rank_ceiling import responsive

    c = Corpus(a.corpus)
    axis = challenge.axis()
    known = gene_text_keys(a.sources_root)
    rename = dict(x.split(':') for x in a.context_name.split(',') if x)
    pset = set(challenge.panel())

    for screen in a.screens:
        out = a.out_root / screen
        out.mkdir(parents=True, exist_ok=True)
        mask = c.mask(screen)
        keep = np.flatnonzero(mask & np.array([g in known for g in axis]))
        genes = axis[keep]

        z = np.load(ATLAS / screen / 'controls.npz')
        x = sp.csr_matrix((z['data'], z['indices'], z['indptr']), shape=tuple(z['shape']))[:, keep]
        ctx = rename.get(screen, screen)
        obs = pd.DataFrame({'target_gene': pd.Categorical(['non-targeting'] * x.shape[0]),
                            'context': pd.Categorical([ctx] * x.shape[0])},
                           index=[f'{screen}_{i:06d}' for i in range(x.shape[0])])
        h = ad.AnnData(x.astype(np.float32), obs=obs)
        h.var_names = genes
        h.write_h5ad(out / 'controls.h5ad')

        (out / 'genes.txt').write_text('\n'.join(genes) + '\n')
        if a.panel:
            cand = [t for t in c.rows(screen) if t in pset]
            A, B = c.halves(screen, cand, np.flatnonzero(mask))
            targets = [t for t, e in zip(cand, np.einsum('ij,ij->i', A, B)) if e > 0 and t in known]
        else:
            targets = [t for t in responsive(c, screen, np.flatnonzero(mask), a.n_targets) if t in known]
        (out / 'query.json').write_text(json.dumps({f'arc_vcc_25.{ctx}': targets}, indent=1))
        print(f'{screen:22s} {x.shape[0]:6d} control cells  {len(genes):6d} genes  '
              f'{len(targets):4d} responsive targets -> {out}', flush=True)


if __name__ == '__main__':
    main()
