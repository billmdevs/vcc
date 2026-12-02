"""Write PIE controls-only inputs: CP10k + log1p control cells of each context as one h5ad, plus a query JSON.

    python scripts/pipeline/pie_controls.py <out_dir> --dataset vcc26 --context jurkat=challenge:A --context k562=atlas:viperturb_k562

`challenge:X` reads the released context_X.h5ad (raw counts); `atlas:NAME` reads that atlas source's controls.npz (raw counts
on the challenge gene axis). The context NAME is what PIE looks up in its context_text source (jurkat, k562, hepg2, rpe1,
hct116, hek293t, ARC_H1 and Cellosaurus ids exist there); unknown names run with that source masked. The query asks for every
challenge panel target (or --targets) in every context. Then (PIE env):
    pie prep dataset=arc_vcc_25 name=<dataset> controls_only=true h5ad=<out_dir>/controls.h5ad output_dir=<out_dir>/prep genes=<out_dir>/genes.txt
    pie infer experiment_name=replogle_xdataset run_dir=... rows_kind=query rows_path=<out_dir>/query.json preprocessed_dirs=[<out_dir>/prep]
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26 import challenge

DATA = DATA_ROOT


def log1p_cp10k(X):
    X = sp.csr_matrix(X, dtype=np.float32)
    totals = np.asarray(X.sum(axis=1)).ravel()
    X = sp.diags((1e4 / np.maximum(totals, 1.0)).astype(np.float32)) @ X
    X.data = np.log1p(X.data)
    return sp.csr_matrix(X, dtype=np.float32)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('out', type=Path)
    p.add_argument('--dataset', default='vcc26')
    p.add_argument('--context', action='append', required=True, help='NAME=challenge:X or NAME=atlas:SOURCE')
    p.add_argument('--targets', type=Path, default=None, help='one target per line (default: the challenge panel)')
    p.add_argument('--max-cells', type=int, default=20000)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    genes = challenge.axis()
    (a.out / 'genes.txt').write_text('\n'.join(genes) + '\n')
    blocks, ctx_col = [], []
    rng = np.random.default_rng(0)
    for item in a.context:
        name, _, spec = item.partition('=')
        kind, _, ref = spec.partition(':')
        if kind == 'challenge':
            X = sp.csr_matrix(ad.read_h5ad(challenge.CHALLENGE / f'context_{ref}.h5ad').X)
        elif kind == 'atlas':
            X = sp.load_npz(DATA / 'atlas' / ref / 'controls.npz').tocsr()
        else:
            raise ValueError(item)
        if X.shape[1] != len(genes):
            raise ValueError(f'{item}: controls are not on the challenge axis')
        if X.shape[0] > a.max_cells:
            X = X[np.sort(rng.choice(X.shape[0], a.max_cells, replace=False))]
        blocks.append(log1p_cp10k(X))
        ctx_col += [name] * X.shape[0]
        print(f'{name}: {X.shape[0]} control cells from {spec}', flush=True)
    obs = pd.DataFrame({'context': ctx_col, 'target_gene': 'non-targeting'},
                       index=[f'c{i}' for i in range(len(ctx_col))])
    adata = ad.AnnData(sp.vstack(blocks).tocsr(), obs=obs)
    adata.var_names = genes
    adata.write_h5ad(a.out / 'controls.h5ad')
    targets = (a.targets.read_text().split() if a.targets else
               pd.read_csv(challenge.CHALLENGE / 'pert_counts.csv').target_gene.astype(str).tolist())
    names = [item.partition('=')[0] for item in a.context]
    (a.out / 'query.json').write_text(json.dumps({f'{a.dataset}.{n}': sorted(set(targets)) for n in names}, indent=1))
    print(f'wrote {a.out / "controls.h5ad"} and query.json ({len(set(targets))} targets x {len(names)} contexts)', flush=True)


if __name__ == '__main__':
    main()
