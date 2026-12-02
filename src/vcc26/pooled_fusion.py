"""Multi-source effects for the POOLED moment -- the group-summed profile pds and mse read.

The scorer's pooled space is b = log1p(TS * share) with TS = 5e4 (log1p of CPM/20), so a
gene moves the metric by its change in that space, and a gene far below 20 CPM barely moves
it at all. Effects are therefore estimated directly in that space from each source's own
pseudobulk sums, rather than as log2 fold changes that are later squashed by it:

    d_s,t = log1p(TS * (S_t + k p_s) / (N_t + k)) - log1p(TS * p_s)

where S_t are target t's summed counts, N_t its UMIs, p_s the source's non-targeting share
and k a pseudo-UMI prior that shrinks thinly sampled targets toward the control. Each source
then has its own mean response over all of its targets removed (its common mode is a
property of that screen, not of the target), and sources are averaged per gene over the
sources that measure it. The atlases store two disjoint halves of every target, which give
a noise-free estimate of each source's own reliability and of cross-source agreement.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

TS = 5e4
ATLAS = DATA_ROOT / 'atlas'


@dataclass
class Source:
    name: str
    targets: np.ndarray          # panel-aligned target names present in the source
    rows: np.ndarray             # row index in the panel for each present target
    d: np.ndarray                # (n_present, G) pooled-space effect, both halves
    da: np.ndarray               # half a
    db: np.ndarray               # half b
    measured: np.ndarray         # (G,) bool
    control: np.ndarray          # (G,) non-targeting share
    common: np.ndarray           # (G,) the source's mean effect over all its targets
    ontarget: np.ndarray | None = None   # (n_present,) log2 ratio of the target's own gene (NaN where unmeasurable)


SPACE = {'kind': 'pooled', 'eps_cpm': 1.0}
# Sources whose name starts with KO_PREFIX are Cas9-knockout screens (10-31, item 6): their rows are trans-only -- the own
# gene (as every source) and every gene within KO_CIS_WINDOW bp of the target's TSS are zeroed. No production source has
# the prefix, so production is unchanged.
KO_PREFIX = 'ko_'
KO_CIS_WINDOW = 10_000
TSS_ANNOTATION = DATA_ROOT / 'raw/annotation/ensembl110_genes.tsv'


def cis_window(targets, genes, window):
    """(len(targets), len(genes)) bool: genes on the target's chromosome with TSS within `window` bp of the target's TSS,
    the target itself excluded (`cis_boost_effects.neighbours`, same annotation)."""
    ann = pd.read_csv(TSS_ANNOTATION, sep='\t').drop_duplicates('gene_name').set_index('gene_name')
    chrom = ann.chrom.astype(str).reindex(genes).to_numpy()
    tss = ann.tss.reindex(genes).to_numpy(dtype=np.float64)
    mask = np.zeros((len(targets), len(genes)), dtype=bool)
    for r, t in enumerate(targets):
        if t not in ann.index:
            continue
        dist = np.abs(tss - float(ann.at[t, 'tss']))
        mask[r] = (chrom == str(ann.at[t, 'chrom'])) & np.isfinite(dist) & (dist <= window) & (genes != t)
    return mask


def _delta(sums, umis, control, prior):
    q = (sums + prior * control[None, :]) / (umis[:, None] + prior)
    if SPACE['kind'] == 'ratio':
        # Multiplicative transfer: a log2 ratio at a small pseudocount, so a gene absent in
        # the destination context stays absent instead of being created by an additive shift.
        eps = SPACE['eps_cpm'] * 1e-6
        return np.log2((q + eps) / (control[None, :] + eps))
    return np.log1p(TS * q) - np.log1p(TS * control)[None, :]


def load_source(name, panel, genes, *, prior=1e5, min_cells=20, center=True, chunk=2048):
    """Pooled-space effects of `name` for the panel targets it covers."""
    root = ATLAS / name
    sums = np.load(root / 'sums.npy', mmap_mode='r')
    table = pd.read_csv(root / 'targets.csv')
    names = table.target.astype(str).to_numpy()
    measured = np.load(root / 'measured.npy').astype(bool)
    if sums.shape[2] != len(genes) or measured.shape[0] != len(genes):
        raise ValueError(f'{name}: atlas is not on the scored gene axis')
    cells = (table.cells_a + table.cells_b).to_numpy()
    umis = (table.umi_a + table.umi_b).to_numpy().astype(np.float64)
    ntc = np.flatnonzero(names == 'non-targeting')
    if len(ntc) != 1:
        raise ValueError(f'{name}: expected one non-targeting row')
    k = int(ntc[0])
    control = (np.asarray(sums[0, k], dtype=np.float64) + np.asarray(sums[1, k], dtype=np.float64))
    control /= control.sum()
    usable = (cells >= min_cells) & (names != 'non-targeting')
    common = np.zeros(len(genes))
    if center:
        # Mean effect over every usable target in the screen, streamed in blocks.
        idx = np.flatnonzero(usable)
        total = np.zeros(len(genes))
        for s in range(0, len(idx), chunk):
            block = idx[s:s + chunk]
            both = np.asarray(sums[0, block], dtype=np.float64) + np.asarray(sums[1, block], dtype=np.float64)
            total += _delta(both, umis[block], control, prior).sum(axis=0)
        common = total / max(len(idx), 1)
    lookup = {t: i for i, t in enumerate(names)}
    present = [(r, lookup[t]) for r, t in enumerate(panel) if t in lookup and usable[lookup[t]]]
    rows = np.array([r for r, _ in present], dtype=np.int64)
    src = np.array([i for _, i in present], dtype=np.int64)
    a = np.asarray(sums[0, src], dtype=np.float64)
    b = np.asarray(sums[1, src], dtype=np.float64)
    ua = table.umi_a.to_numpy().astype(np.float64)[src]
    ub = table.umi_b.to_numpy().astype(np.float64)[src]
    d = _delta(a + b, ua + ub, control, prior) - common[None, :]
    da = _delta(a, ua, control, prior) - common[None, :]
    db = _delta(b, ub, control, prior) - common[None, :]
    for m in (d, da, db):
        m[:, ~measured] = 0.0
    gi = {g: i for i, g in enumerate(genes)}
    # The target's own knockdown in this screen, before its column is zeroed: a perturbation the screen barely knocked down
    # reports an attenuated or absent response (journal 09-30: cross-study reliability is monotone in it, 2.7x).
    ontarget = np.full(len(rows), np.nan)
    for j, r in enumerate(rows):
        g = gi.get(panel[r])
        if g is not None and control[g] * 1e6 >= 2.0:
            q = (a[j, g] + b[j, g]) / max(ua[j] + ub[j], 1.0)
            ontarget[j] = np.log2((q + 1e-7) / (control[g] + 1e-7))
    for j, r in enumerate(rows):
        g = gi.get(panel[r])
        if g is not None:
            d[j, g] = da[j, g] = db[j, g] = 0.0
    if name.startswith(KO_PREFIX) and len(rows):
        # 10-31 (Bill, item 6): a Cas9-knockout source contributes TRANS responses only. CRISPRi silences genes near the
        # target's TSS and a knockout does not, so those entries (and the own gene, above) stay production's CRISPRi
        # prediction instead of being diluted by the knockout's.
        cis = cis_window(np.asarray(panel)[rows], np.asarray(genes).astype(str), KO_CIS_WINDOW)
        for m in (d, da, db):
            m[cis] = 0.0
    return Source(name, np.asarray(panel)[rows], rows, d.astype(np.float32), da.astype(np.float32),
                  db.astype(np.float32), measured, control, common, ontarget)


def knockdown_factor(source, kd_scale, floor=0.05):
    """Per-row weight from the source's own on-target knockdown: 1 at <= -(0.5 + kd_scale) log2, `floor` at >= -0.5 log2,
    linear between; rows whose knockdown is unmeasurable (target barely expressed in the screen) keep weight 1."""
    if source.ontarget is None or kd_scale <= 0:
        return np.ones(len(source.rows))
    ot = np.asarray(source.ontarget, dtype=np.float64)
    return np.where(np.isfinite(ot), np.clip((-ot - 0.5) / kd_scale, floor, 1.0), 1.0)


def fuse(sources, weights, n_panel, n_genes, expr_gamma=0.0, kd_scale=0.0):
    """Per-gene weighted mean over the sources that measure a gene and cover a target.

    With `expr_gamma` > 0 each source's weight at a gene is also scaled by s(p)^gamma, s(p) = TS p / (1 + TS p) the local
    slope of the pooled space at the source's own control share: a source that barely expresses a gene can only report
    ~0 there, and that 0 otherwise dilutes the sources that do see the gene. Held out (journal 10-08): on the H1 simulator
    pds +0.008 and C +6%; with the weak-row source blend it beats the blend alone on H1, HCT116 and HEK293T truths.
    With `kd_scale` > 0 each source's weight for a TARGET is scaled by its own on-target knockdown (`knockdown_factor`):
    Orion HEK293T knocks half the panel down by less than 2-fold, K562 GWPS and the CD4 T screens almost none (journal 10-09)."""
    num = np.zeros((n_panel, n_genes), dtype=np.float64)
    den = np.zeros((n_panel, n_genes), dtype=np.float64)
    for s in sources:
        w = float(weights.get(s.name, 0.0))
        if w <= 0:
            continue
        rw = w * knockdown_factor(s, kd_scale)                     # (n_present,)
        gw = s.measured.astype(np.float64)
        if expr_gamma > 0:
            gw = gw * (TS * s.control / (1.0 + TS * s.control)) ** expr_gamma
        if expr_gamma > 0 or kd_scale > 0:
            wg = rw[:, None] * gw[None, :]
            num[s.rows] += wg * s.d
            den[s.rows] += wg
            continue
        num[s.rows] += w * s.d
        den[np.ix_(s.rows, np.flatnonzero(s.measured))] += w
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0), den


def agreement(sources, n_panel):
    """Mean pairwise cosine between sources' effects for each target (NaN if < 2 sources)."""
    vecs = [dict(zip(s.rows.tolist(), s.d)) for s in sources]
    out = np.full(n_panel, np.nan)
    for r in range(n_panel):
        have = [v[r] for v in vecs if r in v]
        if len(have) < 2:
            continue
        cs = []
        for i in range(len(have)):
            for j in range(i + 1, len(have)):
                x, y = have[i], have[j]
                nx, ny = np.linalg.norm(x), np.linalg.norm(y)
                if nx > 0 and ny > 0:
                    cs.append(float(x @ y / (nx * ny)))
        out[r] = np.mean(cs) if cs else np.nan
    return out


def reexpress(source, dest_control, mode='sens'):
    """A copy of `source` with its effects moved to a destination's expression level.

    A pooled-space shift d estimated where the source expresses a gene at share p_s moves the
    scored space of a destination at share p_d by about d * s(p_d) / s(p_s), with
    s(p) = TS p / (1 + TS p) the local slope of log1p(TS p) in log p. 'sens' applies that ratio
    capped at 1 (shrink only): a gene the destination barely expresses no longer receives the
    source's full shift. Held out on four screens it raised the pooled cosine on all four
    (mean +4.5%) with pds unchanged; letting the ratio amplify was worse (low-count noise).
    """
    if mode != 'sens':
        raise ValueError(mode)
    s_src = TS * source.control / (1.0 + TS * source.control)
    s_dst = TS * dest_control / (1.0 + TS * dest_control)
    ratio = np.minimum(np.divide(s_dst, s_src, out=np.zeros_like(s_dst), where=s_src > 0), 1.0)
    out = Source(**{k: getattr(source, k) for k in source.__dataclass_fields__})
    for attr in ('d', 'da', 'db'):
        m = getattr(source, attr).astype(np.float64) * ratio[None, :]
        m[:, ~source.measured] = 0.0
        setattr(out, attr, m.astype(np.float32))
    return out


def se_shrink(source, c=1.5):
    """A copy of `source` with every entry shrunk by its own sampling noise: d * d^2 / (d^2 + c * sigma^2).

    sigma^2 per (target, gene) comes from the source's two independent halves: v_g = mean_t[(da - db)^2 / 4 * n_t / nbar],
    sigma^2_tg = v_g * nbar / n_t (n_t = target t's cells). Large, reproducible effects pass almost unchanged; entries at the
    noise level are halved or less. Held out (S3 recipe, lambda 0.5, c 1.5; journal 10-06): pds +0.005, C +3%.
    """
    table = pd.read_csv(ATLAS / source.name / 'targets.csv')
    cells = dict(zip(table.target.astype(str), (table.cells_a + table.cells_b).to_numpy(dtype=float)))
    n = np.array([cells.get(x, np.nan) for x in source.targets], dtype=float)
    nbar = np.nanmean(n)
    n = np.where(np.isfinite(n) & (n > 0), n, nbar)
    da, db = source.da.astype(np.float64), source.db.astype(np.float64)
    v = ((da - db) ** 2 / 4.0 * (n / nbar)[:, None]).mean(axis=0)
    sig2 = v[None, :] * (nbar / n)[:, None]
    out = Source(**{k: getattr(source, k) for k in source.__dataclass_fields__})
    for attr in ('d', 'da', 'db'):
        x = getattr(source, attr).astype(np.float64)
        s2 = sig2 if attr == 'd' else 2 * sig2
        y = x * x * x / (x * x + c * s2 + 1e-30)
        y[:, ~source.measured] = 0.0
        setattr(out, attr, y.astype(np.float32))
    return out


def apply_to_context(control_share, effect, alpha):
    """Group-sum share in a context: additive in log1p(TS * share), floored at zero."""
    base = np.log1p(TS * control_share)
    b = np.maximum(base[None, :] + alpha * effect, 0.0)
    q = np.expm1(b)
    return q / q.sum(axis=1, keepdims=True)


def source_programs(name, genes, k, *, prior=1e5, min_cells=20, chunk=2048, seed=0, device=None):
    """Top-k response programs of a whole screen in pooled space, by randomized SVD.

    Every usable target of the screen contributes (thousands, not just the panel), so the
    programs are estimated from far more perturbations than any one target's noise; projecting
    a target's effect onto them keeps the shared response structure and drops the isotropic
    sampling noise that dominates a ~150-cell pseudobulk. Unsupervised on the source alone: no
    truth is read. Returns (mean effect, V) with V genes x k, both on `genes`.
    """
    import torch
    root = ATLAS / name
    sums = np.load(root / 'sums.npy', mmap_mode='r')
    table = pd.read_csv(root / 'targets.csv')
    names = table.target.astype(str).to_numpy()
    measured = np.load(root / 'measured.npy').astype(bool)
    cells = (table.cells_a + table.cells_b).to_numpy()
    umis = (table.umi_a + table.umi_b).to_numpy().astype(np.float64)
    k_ntc = int(np.flatnonzero(names == 'non-targeting')[0])
    control = np.asarray(sums[0, k_ntc], dtype=np.float64) + np.asarray(sums[1, k_ntc], dtype=np.float64)
    control /= control.sum()
    idx = np.flatnonzero((cells >= min_cells) & (names != 'non-targeting'))
    cols = np.flatnonzero(measured)
    blocks = []
    for s in range(0, len(idx), chunk):
        b = idx[s:s + chunk]
        both = np.asarray(sums[0, b], dtype=np.float64) + np.asarray(sums[1, b], dtype=np.float64)
        blocks.append(_delta(both, umis[b], control, prior)[:, cols].astype(np.float32))
    X = np.concatenate(blocks)
    mean = X.mean(axis=0)
    dev = torch.device(device or ('cuda' if torch.cuda.is_available() else 'cpu'))
    Xt = torch.from_numpy(X - mean[None, :]).to(dev)
    torch.manual_seed(seed)
    U, S, V = torch.svd_lowrank(Xt, q=k, niter=4)
    Vfull = np.zeros((len(genes), k), dtype=np.float32)
    Vfull[cols] = V.cpu().numpy()
    mfull = np.zeros(len(genes), dtype=np.float32)
    mfull[cols] = mean
    del Xt, U, S, V
    return mfull, Vfull


def denoise(source, mean, V):
    """Project a loaded Source's effects onto its own programs, in place."""
    for attr in ('d', 'da', 'db'):
        m = getattr(source, attr).astype(np.float32)
        centred = m - mean[None, :]
        setattr(source, attr, (mean[None, :] + (centred @ V) @ V.T).astype(np.float32))
    return source
