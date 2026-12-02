"""Held-out grid for the pooled direction: blend weight, source weights, centring, cis boost.

Scores, against each held-out screen's split halves in the scorer's pooled space:
  C    panel-level noise-corrected cosine with the production amplitude rule
       (fused_norm^0.5 x agreement x (1 + 2 essentiality)), i.e. what sets raw mse at a fixed spread;
  pds  the scorer's retrieval rule with all panel genes excluded (amplitude-invariant).
Truths: H1 (its fixture's 97 targets; Arc, 10x Flex), HCT116, HEK293T, VIPerturb K562 (challenge panel).
Sources from a truth's own cell line are excluded everywhere, including from the incumbent.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import itertools
import json
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

sys.path[:0] = [str(d) for d in Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from cis_boost_effects import neighbours
from vcc26.hybrid import HybridPredictor
from vcc26.pooled_fusion import TS, agreement, fuse, load_source

DATA = DATA_ROOT
LINE = {'viperturb_k562': 'K562', 'replogle_k562_gwps': 'K562', 'orion_hct116': 'HCT116',
        'orion_hek293t': 'HEK293T', 'kolf2026': 'iPSC', 'tcell_rest': 'T', 'tcell_stim8hr': 'T',
        'tcell_stim48hr': 'T', 'vcc2025_h1': 'H1'}
CORPUS_LINE = {'replogle_k562_gwps': 'K562', 'xatlas_hct116': 'HCT116', 'xatlas_hek293t': 'HEK293T'}
DEPMAP_ID = {'orion_hct116': 'ACH-000971', 'viperturb_k562': 'ACH-000551'}
BASE_W = {'replogle_k562_gwps': 1, 'viperturb_k562': 1, 'orion_hct116': 2, 'orion_hek293t': 2,
          'kolf2026': 0.5, 'tcell_rest': 1, 'tcell_stim8hr': 1, 'tcell_stim48hr': 1}


def pds(pred, truth):
    pn = pred / np.maximum(np.linalg.norm(pred, axis=1, keepdims=True), 1e-12)
    tn = truth / np.maximum(np.linalg.norm(truth, axis=1, keepdims=True), 1e-12)
    s = pn @ tn.T
    d = np.diag(s)[:, None]
    r = (s > d).sum(1) + ((s == d).sum(1) - 1) / 2
    return float(np.mean(1 - r / (len(pred) - 1)))


def essentiality(targets, truth):
    ge = pd.read_csv(DATA / 'raw/depmap/CRISPRGeneEffect.csv', index_col=0)
    ge.columns = [c.split(' (')[0] for c in ge.columns]
    ge = ge.loc[:, ~ge.columns.duplicated()]
    pan = (-ge.mean(axis=0)).clip(lower=0).reindex(targets).fillna(0).to_numpy()
    mid = DEPMAP_ID.get(truth)
    if mid in ge.index:
        own = (-ge.loc[mid]).clip(lower=0).reindex(targets).fillna(0).to_numpy()
        return 0.5 * (own + pan)
    return pan


class Truth:
    def __init__(self, name):
        axis = pd.read_csv(DATA / 'challenge2026/gene_names.csv').iloc[:, 0].astype(str).to_numpy()
        panel = pd.read_csv(DATA / 'challenge2026/pert_counts.csv').target_gene.astype(str).to_numpy()
        if name == 'vcc2025_h1':
            panel = np.load(DATA / 'campaign/20261001/corpus3/incumbent.npz')['targets'].astype(str)
        self.name, self.axis, self.panel = name, axis, panel
        self.T = load_source(name, panel, axis, center=False)
        self.targets = panel[self.T.rows]
        line = LINE[name]
        cfg = json.loads((DATA / 'submissions/20260929_cap_grade/effects/config.json').read_text())
        cfg = dict(cfg.get('identity', {}).get('config', cfg))
        cfg['corpora'] = [c for c in cfg.get('corpora', ['replogle_k562_gwps', 'xatlas_hct116']) if CORPUS_LINE.get(c) != line]
        lfc = np.clip(HybridPredictor(cfg).predict(list(self.targets), self.T.control) * float(cfg.get('scale', 1.0)),
                      -float(cfg.get('trans_cap', 8.0)), float(cfg.get('trans_cap', 8.0)))
        q = self.T.control[None, :] * np.exp2(lfc)
        q /= q.sum(1, keepdims=True)
        self.base = np.log1p(TS * self.T.control)
        self.inc = np.log1p(TS * q) - self.base[None, :]
        self.keep = self.T.measured & ~np.isin(axis, panel)
        self.ta = self.T.da[:, self.keep].astype(float)
        self.tb = self.T.db[:, self.keep].astype(float)
        self.ess = essentiality(self.targets, name)
        self.cis = neighbours(self.targets, axis, 10_000)
        self.cache = {}

    def control_pcs(self, k=300, max_cells=10_000, seed=0):
        """Gene loadings learned only from this held-out context's control cells.

        The controls are normalized into the scorer's log1p(TS * share) space before
        PCA. The cache is keyed by the exact gene mask and sampling parameters so no
        treated cells or prediction-derived programs enter the basis.
        """
        root = DATA / 'campaign/20261004/control_pca'
        root.mkdir(parents=True, exist_ok=True)
        key = f'{self.name}_k{k}_n{max_cells}_s{seed}_{int(self.keep.sum())}.npz'
        path = root / key
        if path.exists():
            return np.load(path)['V']
        import torch
        controls = sp.load_npz(DATA / 'atlas' / self.name / 'controls.npz').tocsr()
        if controls.shape[0] > max_cells:
            rng = np.random.default_rng(seed)
            rows = np.sort(rng.choice(controls.shape[0], max_cells, replace=False))
            controls = controls[rows]
        controls = controls[:, self.keep].astype(np.float32)
        depth = np.maximum(np.asarray(controls.sum(axis=1)).ravel(), 1.0)
        controls = sp.diags((TS / depth).astype(np.float32)) @ controls
        controls.data = np.log1p(controls.data)
        x = torch.from_numpy(controls.toarray()).cuda()
        x -= x.mean(dim=0, keepdim=True)
        torch.manual_seed(seed)
        _, _, v = torch.svd_lowrank(x, q=k, niter=4)
        V = v.cpu().numpy().astype(np.float32)
        np.savez_compressed(path, V=V)
        del x, v
        return V

    def sources(self, center):
        key = ('src', center)
        if key not in self.cache:
            self.cache[key] = [load_source(n, self.panel, self.axis, center=center)
                               for n in BASE_W if LINE[n] != LINE[self.name]]
        return self.cache[key]

    def neighbour_prior(self, strength):
        """Predicted pooled-space change at genes near each target's TSS from CRISPRi spreading alone.

        Remaining fraction at TSS distance d: f(d) = 1 - strength * max(0, 1 - log10(max(d, 500)/500)) on 0-5 kb
        (strength 0.85 = 85% knockdown within 500 bp, none at 5 kb) and 1 - 0.1 * strength on 5-10 kb, shaped
        after the public source signatures (journal 09-11: -0.8 to -1.1 log2 within 1 kb, ~-0.1 at 5-10 kb).
        """
        if ('prior', strength) in self.cache:
            return self.cache[('prior', strength)]
        ann = pd.read_csv(DATA / 'raw/annotation/ensembl110_genes.tsv', sep='\t').drop_duplicates('gene_name').set_index('gene_name')
        chrom = ann.chrom.astype(str).reindex(self.axis).to_numpy()
        tss = ann.tss.reindex(self.axis).to_numpy(dtype=np.float64)
        prior = np.zeros((len(self.targets), len(self.axis)))
        p = self.T.control
        for r, t in enumerate(self.targets):
            if t not in ann.index:
                continue
            d = np.abs(tss - float(ann.at[t, 'tss']))
            near = (chrom == str(ann.at[t, 'chrom'])) & np.isfinite(d) & (d <= 10_000) & (self.axis != t)
            dd = np.maximum(d[near], 500)
            f = np.where(dd <= 5000, 1 - strength * np.clip(1 - np.log10(dd / 500), 0, 1), 1 - 0.1 * strength)
            prior[r, near] = np.log1p(TS * p[near] * f) - np.log1p(TS * p[near])
        self.cache[('prior', strength)] = prior
        return prior

    def score(self, weights, center, lam, cis_boost, prior_strength=0.0, topk=0, drop_pcs=0, texpr=0.0,
              control_pca_k=0, control_pca_retain=1.0, control_pca_fraction=0.2):
        src = [s for s in self.sources(center) if weights.get(s.name, 0) > 0]
        fused, _ = fuse(src, weights, len(self.panel), len(self.axis))
        A = np.nan_to_num(agreement(src, len(self.panel))[self.T.rows], nan=0.0)
        F = np.maximum(self.base[None, :] + fused[self.T.rows], 0.0) - self.base[None, :]
        I = self.inc
        nI, nF = np.linalg.norm(I, axis=1), np.linalg.norm(F, axis=1)
        live = (nI > 0) & (nF > 0)
        U = (1 - lam) * I / np.maximum(nI, 1e-12)[:, None] + lam * F / np.maximum(nF, 1e-12)[:, None]
        U = U / np.maximum(np.linalg.norm(U, axis=1), 1e-12)[:, None]
        amp = nF ** 0.5 * np.clip(A, 0.02, None) * (1 + 2 * self.ess)
        if texpr:
            # Target's own expression in the destination relative to the sources that measured it:
            # a knockdown of a gene the destination barely expresses should move less there.
            gi = {g: i for i, g in enumerate(self.axis)}
            col = np.array([gi.get(t, -1) for t in self.targets])
            dest = np.where(col >= 0, self.T.control[np.maximum(col, 0)], 0.0)
            srcs = [s_ for s_ in src]
            ratios = []
            for s_ in srcs:
                ratios.append(np.where(col >= 0, s_.control[np.maximum(col, 0)], np.nan))
            ref = np.nanmedian(np.vstack(ratios), axis=0)
            rel = np.log2((dest * 1e6 + 1) / (np.nan_to_num(ref, nan=0.0) * 1e6 + 1))
            amp = amp * np.exp2(texpr * np.clip(rel, -3, 3))
        D = U * amp[:, None]
        if cis_boost != 1.0:
            m = self.cis & (D < 0)
            D[m] *= cis_boost
        if prior_strength > 0:
            prior = self.neighbour_prior(prior_strength)
            # The amplitude rule scales whole targets; put the prior on the same per-target scale as a
            # unit-norm direction times amp, i.e. in absolute pooled units relative to the target's norm.
            scale = amp / np.maximum(np.linalg.norm(U * amp[:, None], axis=1), 1e-12)
            D = np.where(prior < D, prior * np.maximum(scale, 1e-12)[:, None] * np.linalg.norm(U * amp[:, None], axis=1)[:, None] / np.maximum(amp, 1e-12)[:, None], D)
        D = D[:, self.keep][live]
        if drop_pcs:
            # Project out the panel's own top shared directions (computed on the PREDICTION only).
            Dc = D - D.mean(axis=0, keepdims=True)
            _, _, Vt = np.linalg.svd(Dc, full_matrices=False)
            V = Vt[:drop_pcs].T
            D = D - (D @ V) @ V.T
        if topk:
            k = min(topk, D.shape[1] - 1)
            cut = -np.partition(-np.abs(D), k - 1, axis=1)[:, k - 1:k]
            D = np.where(np.abs(D) >= cut, D, 0.0)
        if control_pca_k and control_pca_retain < 1:
            V = self.control_pcs(max(300, control_pca_k))[:, :control_pca_k]
            n = max(1, int(np.ceil(control_pca_fraction * len(D))))
            chosen = np.argpartition(np.linalg.norm(D, axis=1), -n)[-n:]
            before = np.linalg.norm(D[chosen], axis=1, keepdims=True)
            projected = (D[chosen] @ V) @ V.T
            smoothed = projected + control_pca_retain * (D[chosen] - projected)
            smoothed *= before / np.maximum(np.linalg.norm(smoothed, axis=1, keepdims=True), 1e-12)
            D[chosen] = smoothed
        ta, tb = self.ta[live], self.tb[live]
        tt = 0.5 * (ta + tb)
        C = float((D * tt).sum() / np.sqrt((D * D).sum() * (ta * tb).sum()))
        return C, pds(D, tt)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--truths', default='vcc2025_h1,orion_hct116,orion_hek293t,viperturb_k562')
    p.add_argument('--out', type=Path, default=DATA / 'campaign/20261003/pooled_eval.json')
    p.add_argument('--round', type=int, default=1)
    a = p.parse_args()
    truths = [Truth(t) for t in a.truths.split(',')]
    flex = {'tcell_rest', 'tcell_stim8hr', 'tcell_stim48hr', 'viperturb_k562'}
    configs = []
    if a.round == 6:
        rows = []
        for k in (50, 100, 300):
            for retain in (0.0, 0.1, 0.3, 0.5):
                for fraction in (0.1, 0.2, 0.4, 1.0):
                    res = [t.score(dict(BASE_W), True, 0.35, 8.0,
                                   control_pca_k=k, control_pca_retain=retain,
                                   control_pca_fraction=fraction) for t in truths]
                    C = [r[0] for r in res]; P = [r[1] for r in res]
                    rec = {'k': k, 'retain': retain, 'fraction': fraction, 'C': C, 'pds': P,
                           'C_mean': float(np.mean(C)), 'pds_mean': float(np.mean(P))}
                    rows.append(rec)
                    print(f'ctrl_pca k={k:<3d} retain={retain:.1f} frac={fraction:.1f} '
                          f'C_mean {np.mean(C):.4f} pds_mean {np.mean(P):.4f} | '
                          + ' '.join(f'{t.name[:6]}:{c:.3f}/{pp:.3f}'
                                     for t, c, pp in zip(truths, C, P)), flush=True)
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(rows, indent=1))
        return
    if a.round == 5:
        for k in (0.0, 0.25, 0.5, 1.0):
            res = [t.score(dict(BASE_W), True, 0.35, 8.0, texpr=k) for t in truths]
            C = [r[0] for r in res]; P = [r[1] for r in res]
            print(f'texpr={k:<5g} cis=8 C_mean {np.mean(C):.4f} pds_mean {np.mean(P):.4f} | '
                  + ' '.join(f'{t.name[:6]}:{c:.3f}/{pp:.3f}' for t, c, pp in zip(truths, C, P)), flush=True)
        return
    if a.round == 4:
        for k in (0, 1, 2, 3, 5, 10):
            res = [t.score(dict(BASE_W), True, 0.35, 8.0, drop_pcs=k) for t in truths]
            C = [r[0] for r in res]; P = [r[1] for r in res]
            print(f'drop_pcs={k:<3d} cis=8 C_mean {np.mean(C):.4f} pds_mean {np.mean(P):.4f} | '
                  + ' '.join(f'{t.name[:6]}:{c:.3f}/{pp:.3f}' for t, c, pp in zip(truths, C, P)), flush=True)
        return
    if a.round == 3:
        for k in (100, 300, 1000, 3000, 0):
            res = [t.score(dict(BASE_W), True, 0.35, 8.0, topk=k) for t in truths]
            C = [r[0] for r in res]; P = [r[1] for r in res]
            print(f'topk={k:<5d} cis=8 C_mean {np.mean(C):.4f} pds_mean {np.mean(P):.4f} | '
                  + ' '.join(f'{t.name[:6]}:{c:.3f}/{pp:.3f}' for t, c, pp in zip(truths, C, P)), flush=True)
        return
    if a.round == 2:
        for boost in (8.0, 16.0, 32.0):
            configs.append(('base', dict(BASE_W), True, 0.35, boost))
        configs.append(('uncentred', dict(BASE_W), False, 0.35, 8.0))
        configs.append(('uncentred', dict(BASE_W), False, 0.35, 16.0))
        rows = []
        for tag, w, center, lam, boost in configs:
            res = [t.score(w, center, lam, boost) for t in truths]
            C = [r[0] for r in res]; P = [r[1] for r in res]
            print(f'{tag:12s} center={int(center)} lam={lam:.2f} cis={boost:<4g} C_mean {np.mean(C):.4f} pds_mean {np.mean(P):.4f} | '
                  + ' '.join(f'{t.name[:6]}:{c:.3f}/{pp:.3f}' for t, c, pp in zip(truths, C, P)), flush=True)
        return
    for lam in (0.25, 0.35, 0.45):
        configs.append(('base', dict(BASE_W), True, lam, 4.0))
    for boost in (1.0, 2.0, 8.0):
        configs.append(('base', dict(BASE_W), True, 0.35, boost))
    configs.append(('uncentred', dict(BASE_W), False, 0.35, 4.0))
    for mult in (2.0, 4.0):
        w = {k: v * (mult if k in flex else 1.0) for k, v in BASE_W.items()}
        configs.append((f'flex_x{mult:g}', w, True, 0.35, 4.0))
    w = {k: v for k, v in BASE_W.items() if k != 'kolf2026'}
    configs.append(('no_kolf', w, True, 0.35, 4.0))
    rows = []
    for tag, w, center, lam, boost in configs:
        res = [t.score(w, center, lam, boost) for t in truths]
        C = [r[0] for r in res]
        P = [r[1] for r in res]
        rows.append({'tag': tag, 'center': center, 'lam': lam, 'cis': boost, 'C': C, 'pds': P,
                     'C_mean': float(np.mean(C)), 'pds_mean': float(np.mean(P))})
        print(f'{tag:12s} center={int(center)} lam={lam:.2f} cis={boost:<4g} C_mean {np.mean(C):.4f} pds_mean {np.mean(P):.4f} | '
              + ' '.join(f'{t.name[:6]}:{c:.3f}/{pp:.3f}' for t, c, pp in zip(truths, C, P)), flush=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(rows, indent=1))


if __name__ == '__main__':
    main()
