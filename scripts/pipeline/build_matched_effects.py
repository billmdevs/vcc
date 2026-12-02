"""Per-context effects: weight each source screen by how much it resembles the context.

Two measurements drive this. Response conservation between two contexts is 0.04-0.35 for
non-essential targets and rises with how alike the two contexts are basally -- across
twelve measured pairs, basal correlation predicts conservation with Spearman 0.895. And
the campaign's published entries weighted every source identically in every context, which
the leave-one-out benchmarks show is strictly worse than weighting by similarity: on a
held-out T-cell context the matched sources reach cosine 0.72 while the unmatched ones
reach 0.03, and averaging them uniformly throws most of that away.

So each context gets its own weights, computed from its released control cells against each
source's control profile -- both quantities are model inputs, and no perturbed data from the
context is read. Effects are per-gene empirical-Bayes shrunk inside each source first, using
that source's own split halves, because the raw per-target estimate is about 95% noise.

Writes `effects/<context>.npz` in the form `scripts/pipeline/build_from_effects.py` consumes.
"""
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json

import h5py
import numpy as np
import pandas as pd
import polars as pl
import scipy.sparse as sp

from vcc26.atlas import CONTROL, TS, Screen, profile
from vcc26.provenance import atomic_json, complete, file_identity

DATA = DATA_ROOT
CHALLENGE = DATA / 'challenge2026'
SOURCES = ['replogle_k562_gwps', 'orion_hct116', 'orion_hek293t',
           'tcell_rest', 'tcell_stim8hr', 'tcell_stim48hr', 'vcc2025_h1']


def axis():
    return pd.read_csv(CHALLENGE / 'gene_names.csv').gene_name.astype(str).to_numpy()


def panel():
    return pd.read_csv(CHALLENGE / 'pert_counts.csv').target_gene.astype(str).tolist()


def context_profile(context):
    with h5py.File(CHALLENGE / f'context_{context}.h5ad', 'r') as f:
        g = f['X']
        n, p = (int(v) for v in g.attrs['shape'])
        x = sp.csr_matrix((g['data'][:].astype(np.float64), g['indices'][:], g['indptr'][:]), shape=(n, p))
    total = np.asarray(x.sum(axis=0)).ravel()
    return np.log1p(1e6 * total / total.sum()), total / total.sum()


# Each atlas screen's cell line as a DepMap model, and the DepMap model each challenge
# context was identified as. Screens with no DepMap entry -- primary CD4+ T cells, the H1
# embryonic stem line -- carry a measured prior instead: T-cell-to-Jurkat conservation is
# 0.200 and T-cell-to-HCT116 is 0.117, well below what K562 reaches, so they must not be
# weighted as if they were the closest line.
SCREEN_LINE = {'replogle_k562_gwps': 'K562', 'replogle_k562_essential': 'K562',
               'orion_hct116': 'HCT116', 'nadig_hepg2': 'HEPG2', 'nadig_jurkat': 'JURKAT'}
NO_DEPMAP_PRIOR = {'tcell_rest': 0.20, 'tcell_stim8hr': 0.20, 'tcell_stim48hr': 0.20,
                   'orion_hek293t': 0.30, 'replogle_rpe1': 0.30, 'vcc2025_h1': 0.15}
CONTEXT_LINE = {'A': 'ACH-000995', 'B': 'ACH-001086', 'C': 'ACH-000518'}
# Screens of the same cell type COULD share one vote, and measurement says they should not.
# Giving the three T-cell conditions one vote between them is the biologically tidy choice --
# they are one cell type in three states, and ungrouped they gave context A 0.30 T-cell
# weight while primary-T-cell-to-Jurkat transfer measures cosine 0.03-0.05 against K562's
# 0.27. But the held-out round trip lost on both contexts under grouping: HCT116 0.1968 vs
# 0.2009 and K562 0.1503 vs 0.1535, best scaled mse +0.0283 vs +0.0307 and +0.0121 vs
# +0.0131. Three correlated screens with independent noise denoise each other, and grouping
# also lifted H1 -- which covers 9 of 199 panel targets -- from 0.08 to 0.14. Kept as an
# empty map so the decision, and the measurement behind it, stay visible.
GROUP: dict[str, str] = {}


def depmap_expression():
    """DepMap bulk expression, its model ids, and its gene symbols."""
    frame = pl.read_csv(DATA / 'raw/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv')
    ids = frame[frame.columns[0]].to_list()
    values = np.nan_to_num(frame.select(frame.columns[1:]).to_numpy().astype(np.float64))
    return ids, values


def line_similarity(target_model, screens, top=4000):
    """Similarity of one line to each source screen's line, both as DepMap profiles.

    Comparing a context's control cells to a source screen's control cells ranks the
    chemistry, not the biology: the challenge, the T-cell screens and H1 are all 10x Flex,
    so that comparison put 74% of context A's weight on primary T cells, whose measured
    transfer to Jurkat is cosine 0.04 against K562's 0.27. Going through DepMap puts both
    sides on one bulk platform, and the resulting order reproduces the measured one.

    `target_model` is a DepMap model id, so this serves both a challenge context and a
    held-out atlas screen, which is what lets the weighting be validated before it ships.
    """
    ids, values = depmap_expression()
    position = {m: i for i, m in enumerate(ids)}
    models = pd.read_csv(DATA / 'raw/depmap/Model.csv')
    key = 'ModelID' if 'ModelID' in models.columns else models.columns[0]
    label = 'StrippedCellLineName' if 'StrippedCellLineName' in models.columns else 'CellLineName'
    by_name = {str(r[label]).upper(): str(r[key]) for _, r in models.iterrows() if isinstance(r[label], str)}
    variable = np.argsort(-values.std(axis=0))[:top]
    target = target_model
    out = {}
    for name in screens:
        line = SCREEN_LINE.get(name)
        model = by_name.get(line) if line else None
        if target in position and model in position:
            a = values[position[target]][variable]
            b = values[position[model]][variable]
            a, b = a - a.mean(), b - b.mean()
            out[name] = float(a @ b / max(np.linalg.norm(a) * np.linalg.norm(b), 1e-12))
        else:
            out[name] = NO_DEPMAP_PRIOR.get(name, 0.2)
    return out


def basal_similarity(profile, screen, genes, top=6000):
    """Centred correlation over the most expressed shared genes.

    Kept as a diagnostic only. It ranks platform rather than biology whenever the context
    and some sources share a chemistry, which is exactly the case here; `line_similarity`
    is what drives the weights.
    """
    control = screen.control_halves(genes).sum(axis=0)
    if control.sum() <= 0:
        return -1.0, np.zeros(len(genes), bool)
    reference = np.log1p(1e6 * control / control.sum())
    usable = screen.measured[genes] & (control > 0)
    if usable.sum() < 500:
        return -1.0, usable
    a, b = profile[usable], reference[usable]
    keep = np.argsort(-(a + b))[:top]
    a, b = a[keep] - a[keep].mean(), b[keep] - b[keep].mean()
    return float(a @ b / max(np.linalg.norm(a) * np.linalg.norm(b), 1e-12)), usable


def shrunk_effect(screen, targets, genes):
    """Per-gene empirical-Bayes shrunk effects in SCORED space, and source coverage.

    The two halves differ only by sampling, so their difference estimates the noise and
    their product the signal; a gene keeps the fraction of itself that is signal.

    Built in scored space -- log1p(TS*p) differences, what the metric reads -- and not in
    log2 proportion-ratio space. In ratio space a gene expressed at a few counts carries a
    huge ratio AND a huge apparent signal, so this shrinkage fails to suppress it: the same
    sources, panel and weights reach cosine 0.040 that way against 0.184 here, with median
    row norms of 200+ and an implied optimal scale of 0.004, which is the estimator asking
    to predict nothing at all.
    """
    present = np.array([screen.cells.get(t, 0) >= 50 for t in targets])
    out = np.zeros((len(targets), len(genes)))
    rows = np.flatnonzero(present)
    if not rows.size:
        return out, present
    chosen = [targets[i] for i in rows]
    s = screen.halves(chosen, genes)
    c = screen.control_halves(genes)
    a = profile(s[0]) - profile(c[0])[None, :]
    b = profile(s[1]) - profile(c[1])[None, :]
    noise = ((a - b) ** 2 / 4.0).mean(axis=0)
    signal = np.maximum((a * b).mean(axis=0), 0.0)
    out[rows] = 0.5 * (a + b) * (signal / np.maximum(signal + noise, 1e-12))[None, :]
    out[:, ~screen.measured[genes]] = 0.0
    return out, present


def scored_to_lfc(delta, proportions, floor_cpm=1.0, clip=3.0):
    """The log2 multiplier that realizes a scored-space effect: the inverse of `realize`.

    Effects are estimated and combined in scored space, where the validated benchmark
    lives, and converted here only because the emitter is parameterised by a multiplier on
    the context's control composition.

    Two guards, both on the conversion rather than the estimate. A gene the context barely
    expresses turns a negligible scored-space delta into an enormous multiplier -- ungated,
    the 99th percentile of |lfc| is 15.4 and 8.7% of entries exceed 1 -- and the emitter
    would then rescale those whole columns, which makes them significant and destroys the
    control over the call set that the emission design rests on. Our estimate there is
    noise in any case: at 1 CPM, log1p(TS*p) is 0.049, so gating costs almost no signal.
    """
    proportions = np.asarray(proportions, dtype=np.float64)
    delta = np.where((proportions * 1e6 >= floor_cpm)[None, :], delta, 0.0)
    base = np.log1p(TS * proportions)
    q = np.maximum(np.expm1(delta + base[None, :]) / TS, 1e-12)
    q /= q.sum(axis=1, keepdims=True)
    with np.errstate(divide='ignore', invalid='ignore'):
        lfc = np.log2(q / np.maximum(proportions, 1e-12)[None, :])
    return np.clip(np.nan_to_num(lfc, nan=0.0, posinf=0.0, neginf=0.0), -clip, clip)


def build(contexts, out_dir, sources=SOURCES, gamma=2.0, scale=0.25, floor=0.0,
          floor_cpm=1.0, clip=3.0):
    genes_all = axis()
    targets = panel()
    genes = np.arange(len(genes_all))
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    loaded = {}
    for name in sources:
        try:
            loaded[name] = Screen.load(name)
        except FileNotFoundError:
            print(f'  skipping {name}: not built', flush=True)
    report = {}
    for context in contexts:
        observed, proportions = context_profile(context)
        similarity = line_similarity(CONTEXT_LINE[context], list(loaded))
        basal = {}
        weights, effects, present = {}, {}, {}
        members = {}
        for name in loaded:
            members.setdefault(GROUP.get(name, name), []).append(name)
        for name, screen in loaded.items():
            basal[name], _ = basal_similarity(observed, screen, genes)
            weights[name] = max(similarity[name] - floor, 0.0) ** gamma / len(members[GROUP.get(name, name)])
            effects[name], present[name] = shrunk_effect(screen, targets, genes)
        # With GROUP empty every screen is its own group, so the division above is a no-op
        # and each screen votes for itself -- the configuration the round trip preferred.
        total = sum(weights.values())
        if total <= 0:
            raise ValueError(f'context {context}: no source resembles it')
        stack = np.stack([effects[n] for n in loaded])
        mask = np.stack([present[n].astype(float) * weights[n] for n in loaded])
        denominator = np.maximum(mask.sum(axis=0), 1e-12)
        # Combined and scaled in scored space, where the scale was calibrated, then
        # converted once for the emitter.
        delta = np.einsum('st,stg->tg', mask, stack) / denominator[:, None] * scale
        lfc = scored_to_lfc(delta, proportions, floor_cpm=floor_cpm, clip=clip)
        covered = int((mask.sum(axis=0) > 0).sum())
        np.savez_compressed(out_dir / f'{context}.npz', targets=np.array(targets, dtype=object).astype(str),
                            genes=genes_all.astype(str), lfc=lfc.astype(np.float64))
        report[context] = {'weights': {n: round(weights[n] / total, 4) for n in loaded},
                           'line_similarity': {n: round(float(similarity[n]), 4) for n in loaded},
                           'basal_similarity_diagnostic': {n: round(float(basal[n]), 4) for n in loaded},
                           'targets_covered': covered, 'scale': scale,
                           'median_nonzero_genes': int(np.median((np.abs(lfc) > 1e-9).sum(axis=1))),
                           'median_row_norm': round(float(np.median(np.linalg.norm(lfc, axis=1))), 4)}
        print(f'[{context}] covered {covered}/{len(targets)} targets; weights ' +
              ', '.join(f'{n.replace("replogle_", "").replace("orion_", "")} {weights[n] / total:.2f}'
                        for n in sorted(loaded, key=lambda k: -weights[k])), flush=True)
    # `floor_cpm` and `clip` belong in the identity, not just in the call: the gate is worth
    # +0.013 cosine on the held-out round trip and the clip bounds the emitted multiplier, so
    # two builds differing only in those are different artifacts. Left out, `cache_valid`
    # would treat a rebuild at a different gate as a cache hit and silently skip it.
    identity = {'sources': {n: file_identity(DATA / f'atlas/{n}/complete.json') for n in loaded},
                'contexts': list(contexts), 'gamma': gamma, 'scale': scale, 'floor': floor,
                'floor_cpm': floor_cpm, 'clip': clip, 'code': file_identity(__file__)}
    atomic_json(out_dir / 'config.json', {'identity': identity, 'report': report})
    complete(out_dir / 'complete.json', identity, [out_dir / f'{c}.npz' for c in contexts])
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('out', type=Path)
    p.add_argument('--contexts', default='A,B,C')
    p.add_argument('--gamma', type=float, default=2.0, help='sharpness of the similarity weighting')
    p.add_argument('--scale', type=float, default=0.25, help='global multiplier on the combined effect')
    p.add_argument('--floor', type=float, default=0.0, help='similarity below this earns no weight')
    p.add_argument('--floor-cpm', type=float, default=1.0, help='genes below this control CPM get no effect')
    p.add_argument('--clip', type=float, default=3.0, help='bound on |log2 multiplier|')
    p.add_argument('--sources', default=','.join(SOURCES))
    a = p.parse_args()
    report = build(a.contexts.split(','), a.out, sources=a.sources.split(','),
                   gamma=a.gamma, scale=a.scale, floor=a.floor, floor_cpm=a.floor_cpm, clip=a.clip)
    print()
    print(json.dumps(report, indent=1))
