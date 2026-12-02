"""Where does the reproducible pooled effect live: near the target's TSS, or in trans?

For each held-out source, the noise-corrected pooled-space energy of every panel target's
effect (cross-half product <d_a, d_b>, unbiased for d^2) is split by the gene's TSS distance
from the target's TSS. The same bins are scored for transferability: the panel-level cosine
between the multi-source prediction from OTHER cell lines and the held-out truth, per bin.

If the CRISPRi neighbourhood holds a material share of the reproducible energy and transfers
well, a pooled prediction that keeps the neighbourhood at full amplitude while shrinking trans
effects raises the effect cosine that mse and pds read.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import json

import numpy as np
import pandas as pd

from vcc26.pooled_fusion import TS, fuse, load_source

DATA = DATA_ROOT
BINS = [(0, 1_000), (1_000, 10_000), (10_000, 50_000), (50_000, 1_000_000)]
CELL_LINE = {'viperturb_k562': 'K562', 'replogle_k562_gwps': 'K562', 'orion_hct116': 'HCT116',
             'orion_hek293t': 'HEK293T', 'kolf2026': 'iPSC', 'tcell_rest': 'T', 'tcell_stim8hr': 'T',
             'tcell_stim48hr': 'T'}


def distance_bins(panel, genes):
    ann = pd.read_csv(DATA / 'raw/annotation/ensembl110_genes.tsv', sep='\t')
    ann = ann.drop_duplicates('gene_name').set_index('gene_name')
    chrom = ann.chrom.astype(str).reindex(genes).to_numpy()
    tss = ann.tss.reindex(genes).to_numpy(dtype=np.float64)
    out = np.full((len(panel), len(genes)), len(BINS), dtype=np.int8)   # default: trans
    for r, t in enumerate(panel):
        if t not in ann.index:
            continue
        c, x = str(ann.at[t, 'chrom']), float(ann.at[t, 'tss'])
        same = (chrom == c) & np.isfinite(tss)
        d = np.abs(tss - x)
        for b, (lo, hi) in enumerate(BINS):
            out[r, same & (d >= lo) & (d < hi)] = b
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--truths', default='viperturb_k562,orion_hek293t,orion_hct116,tcell_rest,kolf2026')
    p.add_argument('--sources', default='viperturb_k562,replogle_k562_gwps,orion_hct116,orion_hek293t,'
                                        'kolf2026,tcell_rest,tcell_stim8hr,tcell_stim48hr')
    p.add_argument('--out', type=Path, default=DATA / 'campaign/20261002/cis_energy.json')
    a = p.parse_args()
    panel = pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str).to_numpy()
    genes = pd.read_csv(DATA / 'challenge2026/gene_names.csv').iloc[:, 0].astype(str).to_numpy()
    bins = distance_bins(panel, genes)
    gi = {g: i for i, g in enumerate(genes)}
    names = sorted(set(a.sources.split(',')) | set(a.truths.split(',')))
    raw = {n: load_source(n, panel, genes, center=False) for n in names}
    cen = {n: load_source(n, panel, genes, center=True) for n in names}
    report = []
    labels = [f'{lo//1000}-{hi//1000}kb' for lo, hi in BINS] + ['trans']
    for truth in a.truths.split(','):
        T = raw[truth]
        allowed = [n for n in a.sources.split(',') if CELL_LINE[n] != CELL_LINE[truth]]
        fused, den = fuse([cen[n] for n in allowed], {n: 1.0 for n in allowed}, len(panel), len(genes))
        rows = T.rows
        keep = T.measured.copy()
        ta, tb = T.da.astype(np.float64), T.db.astype(np.float64)
        pred = fused[rows]
        base = np.log1p(TS * T.control)
        pred = np.maximum(base[None, :] + pred, 0.0) - base[None, :]
        b = bins[rows]
        mask = np.broadcast_to(keep[None, :], ta.shape).copy()
        for j, r in enumerate(rows):
            g = gi.get(panel[r])
            if g is not None:
                mask[j, g] = False          # the target's own gene is never scored
        energy = np.einsum('ij,ij->ij', ta, tb)
        total = float(energy[mask].sum())
        rec = {'truth': truth, 'n_targets': int(len(rows)), 'bins': {}}
        for k, lab in enumerate(labels):
            m = mask & (b == k)
            e = float(energy[m].sum())
            tt = 0.5 * (ta + tb)
            num = float((pred[m] * tt[m]).sum())
            ep = float((pred[m] ** 2).sum())
            c = num / np.sqrt(max(ep, 1e-30) * max(e, 1e-30)) if e > 0 else float('nan')
            rec['bins'][lab] = {'energy_share': e / total, 'n_entries': int(m.sum()),
                                'transfer_cos': c, 'pred_energy_share': ep}
        pe = sum(v['pred_energy_share'] for v in rec['bins'].values())
        for v in rec['bins'].values():
            v['pred_energy_share'] /= max(pe, 1e-30)
        report.append(rec)
        print(truth, json.dumps({k: {kk: round(vv, 4) if isinstance(vv, float) else vv for kk, vv in v.items()}
                                 for k, v in rec['bins'].items()}), flush=True)
    a.out.write_text(json.dumps(report, indent=1))


if __name__ == '__main__':
    main()
