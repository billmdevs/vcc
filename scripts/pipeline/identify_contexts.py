"""What cell types are the challenge's contexts?

Cross-context conservation of CRISPRi responses is 0.24-0.35, which caps any transfer
model far below the cosine the leader's expression error implies. Conservation *within*
a cell type is 1 by construction. So the question worth asking before building another
transfer model is whether a context simply is a line that already has a genome-scale
screen -- in which case the right prediction is that screen's own measurements, and the
ceiling moves from 0.35 to the estimation noise floor.

Each context ships 18,400 control cells. Their pooled profile is compared against two
panels of references: DepMap's expression for ~1,100 characterised lines, and the control
profile of every screen in our atlas, which is the directly actionable comparison because
those are the screens we could transfer from.

Reads only control cells, which are model inputs; no held-out data is involved.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import h5py
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

from vcc26.atlas import CONTROL, Screen
from vcc26.provenance import atomic_json, file_identity

DATA = DATA_ROOT
from vcc26 import challenge as _challenge
CHALLENGE = _challenge.CHALLENGE
DEPMAP = DATA / 'raw/depmap'
OUT = DATA / 'campaign/20260912/identify'
# Every built screen, not a subset: on 10-22 this panel is the only thing that can propose a
# matched source, and D/E/F is unlikely to be all cancer lines. Arc's "Behind the Data" post says
# the six span hTERT-immortalised healthy-tissue lines, cancer lines, and lineage-diverse lines
# unlike H1, while A/B/C identified as Jurkat / HeLa / CAL33 -- all cancer. telohaec_schnitzler,
# kolf2026, whitehead_h1 and viperturb were missing entirely, including both hTERT screens we own.
ATLAS_SCREENS = ['replogle_k562_gwps', 'replogle_k562_essential', 'viperturb_k562_filtered',
                 'replogle_rpe1', 'orion_hct116', 'orion_hek293t', 'nadig_jurkat', 'nadig_hepg2',
                 'kolf2026', 'telohaec_schnitzler', 'whitehead_h1',
                 'vcc2025_h1', 'tcell_rest', 'tcell_stim8hr', 'tcell_stim48hr']


def axis():
    return pd.read_csv(CHALLENGE / 'gene_names.csv').gene_name.astype(str).to_numpy()


def context_profile(context):
    """log1p CPM of the pooled control cells of one challenge context."""
    with h5py.File(CHALLENGE / f'context_{context}.h5ad', 'r') as f:
        g = f['X']
        n, p = (int(v) for v in g.attrs['shape'])
        x = sp.csr_matrix((g['data'][:].astype(np.float64), g['indices'][:], g['indptr'][:]), shape=(n, p))
    total = np.asarray(x.sum(axis=0)).ravel()
    return np.log1p(1e6 * total / total.sum())


def correlate(profile, reference, names, reference_names, top=4000):
    """Pearson correlation over the most variable shared genes, after centring."""
    shared = [g for g in names if g in set(reference_names)]
    if len(shared) < 200:
        return None
    left = {g: i for i, g in enumerate(names)}
    right = {g: i for i, g in enumerate(reference_names)}
    cols = np.array([left[g] for g in shared])
    rcols = np.array([right[g] for g in shared])
    r = reference[:, rcols]
    variable = np.argsort(-r.std(axis=0))[:top]
    a = profile[cols][variable]
    b = r[:, variable]
    a = a - a.mean()
    b = b - b.mean(axis=1, keepdims=True)
    denominator = np.linalg.norm(a) * np.maximum(np.linalg.norm(b, axis=1), 1e-12)
    return (b @ a) / denominator


def main(contexts):
    names = axis()
    profiles = {c: context_profile(c) for c in contexts}
    report = {}

    print('=== atlas screens (the sources we could actually transfer from) ===', flush=True)
    reference, labels = [], []
    for name in ATLAS_SCREENS:
        try:
            screen = Screen.load(name)
        except FileNotFoundError:
            continue
        genes = np.arange(len(names))
        control = screen.control_halves(genes).sum(axis=0)
        if control.sum() <= 0:
            continue
        vector = np.log1p(1e6 * control / control.sum())
        vector[~screen.measured] = np.nan
        reference.append(vector)
        labels.append(name)
    matrix = np.vstack(reference)
    usable = np.isfinite(matrix).all(axis=0)
    print(f'  {len(labels)} screens, {int(usable.sum())} genes measured everywhere', flush=True)
    for c in contexts:
        scores = correlate(profiles[c][usable], matrix[:, usable], names[usable], names[usable])
        order = np.argsort(-scores)
        report.setdefault(c, {})['atlas'] = [{'name': labels[i], 'r': float(scores[i])} for i in order]
        line = '  '.join(f'{labels[i]} {scores[i]:.3f}' for i in order[:5])
        print(f'  context {c}: {line}', flush=True)

    path = DEPMAP / 'OmicsExpressionProteinCodingGenesTPMLogp1.csv'
    if path.exists():
        print('\n=== DepMap expression, ~1,100 characterised lines ===', flush=True)
        frame = pl.read_csv(path)
        model_ids = frame[frame.columns[0]].to_list()
        symbols = [c.split(' (')[0] for c in frame.columns[1:]]
        values = frame.select(frame.columns[1:]).to_numpy().astype(np.float64)
        values = np.nan_to_num(values, nan=0.0)
        info = {}
        model_path = DEPMAP / 'Model.csv'
        if model_path.exists():
            models = pd.read_csv(model_path)
            key = 'ModelID' if 'ModelID' in models.columns else models.columns[0]
            label = 'StrippedCellLineName' if 'StrippedCellLineName' in models.columns else 'CellLineName'
            info = dict(zip(models[key].astype(str), models[label].astype(str)))
        for c in contexts:
            scores = correlate(profiles[c], values, names, np.array(symbols))
            order = np.argsort(-scores)[:12]
            report.setdefault(c, {})['depmap'] = [
                {'model': model_ids[i], 'line': info.get(model_ids[i], '?'), 'r': float(scores[i])} for i in order]
            print(f'  context {c}:', flush=True)
            for i in order[:8]:
                print(f'      {info.get(model_ids[i], "?"):28s} {model_ids[i]:12s} r={scores[i]:.4f}', flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    atomic_json(OUT / 'contexts.json', {'report': report, 'code': file_identity(__file__)})
    print(f'\nwrote {OUT / "contexts.json"}', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('contexts', nargs='*', default=None)
    p.add_argument('--out', type=Path, default=None, help='directory for contexts.json (default: the 09-12 location)')
    a = p.parse_args()
    if a.out is not None:
        OUT = a.out
    main(a.contexts or list(_challenge.contexts()))
