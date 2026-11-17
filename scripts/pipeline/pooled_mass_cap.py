"""O8 (pre-registered JOURNAL 2026-11-02 07:07Z): per-gene mass-gain cap on the EMITTED pooled profile.

The blend stage (blend_bulk_abc) saves an already-normalised row, so when one highly expressed gene's predicted gain
runs away (D/E/F SLC30A1: metallothioneins gaining 17-34% of the row's mass, vs <= 0.7% in every other row and in every
board-scored A/B/C row), the shift it forces on every other gene is baked into their lfc. Here, per row of the emitted
profile e (log2 vs control, alpha-scaled, clipped at +-8): q = share * 2^e normalised; genes gaining more than `dmax` of
the row's mass are capped at share + dmax and the remaining mass is redistributed over the other genes in proportion to
share * 2^e -- which divides the baked-in shift back out. Rows without such a gene are returned unchanged.
"""
from __future__ import annotations

import numpy as np


def mass_cap_rows(E, share, dmax, clip=8.0, allow=None):
    """(E', touched rows). E: (rows, genes) emitted log2 changes; share: control proportions (sum 1).
    `allow` (O9): optional bool (rows, genes); True marks a gain the evidence supports, which is never capped."""
    E = np.asarray(E, dtype=np.float64)
    out = E.copy()
    touched = []
    live = share > 0
    for r in range(E.shape[0]):
        ok = live if allow is None else live & ~allow[r]
        e = np.clip(E[r], -clip, clip)
        w = np.where(live, share * np.exp2(e), 0.0)
        q = w / w.sum()
        V = ok & (q - share > dmax)
        if not V.any():
            continue
        for _ in range(50):                         # capping lifts the rest; repeat until nothing else crosses
            M = float((share[V] + dmax).sum())
            W = float(w[~V].sum())
            qn = np.where(V, share + dmax, w * (1.0 - M) / W)
            nv = ok & ~V & (qn - share > dmax)
            if not nv.any():
                break
            V |= nv
        out[r] = np.where(live, np.log2(np.maximum(qn, 1e-300) / np.where(live, share, 1.0)), E[r])
        touched.append(r)
    return out, touched


def source_max_fold(corpus, sources, targets, n_genes, min_cpm=10.0, ts=5e4):
    """(targets, genes) LARGEST log2 fold any covering source measured (corpus split-half mean against the source's own
    control profile, genes at source control >= min_cpm); NaN where no source measured the pair."""
    F = np.full((len(targets), n_genes), -np.inf)
    seen = np.zeros((len(targets), n_genes), dtype=bool)
    floor = np.log1p(ts * min_cpm * 1e-6)
    for s in sources:
        if s not in corpus.screens:
            continue
        rows = corpus.rows(s)
        mine = [i for i, t in enumerate(targets) if t in rows]
        if not mine:
            continue
        m = corpus.mask(s)
        c = np.zeros(n_genes)
        c[np.flatnonzero(m)] = np.load(corpus.root / f'{s}.control.npy').astype(np.float64)
        usable = m & (c >= floor)
        A, B = corpus.halves(s, [targets[i] for i in mine], np.arange(n_genes))
        d = (A + B) / 2.0
        with np.errstate(divide='ignore', invalid='ignore'):
            fold = np.log2(np.expm1(c[None, :] + d) / np.expm1(c[None, :]))
        fold = np.where(usable[None, :] & np.isfinite(fold), fold, -np.inf)
        F[mine] = np.maximum(F[mine], fold)
        seen[mine] |= usable[None, :]
    F[~seen] = np.nan
    return F


def evidence_allow(E, F, margin=1.0):
    """O9: True where an emitted log2 change is SUPPORTED: within `margin` log2 of the largest measured fold."""
    with np.errstate(invalid='ignore'):
        return np.isfinite(F) & (np.asarray(E) <= F + margin)


def _selftest():
    rng = np.random.default_rng(0)
    share = rng.dirichlet(np.ones(200))
    E = rng.normal(0, 0.3, (3, 200))
    big = int(np.argmax(share))
    E[1, big] = 8.0                                 # one runaway gene in row 1
    out, touched = mass_cap_rows(E, share, 0.02)
    assert touched == [1], touched
    assert np.array_equal(out[0], E[0]) and np.array_equal(out[2], E[2])
    q = share * np.exp2(out[1]); q /= q.sum()
    assert q[big] - share[big] <= 0.02 + 1e-9, q[big] - share[big]
    # the other genes' RELATIVE profile is exactly preserved (only their common normaliser changes)
    others = np.arange(200) != big
    ratio = (share * np.exp2(out[1]))[others] / (share * np.exp2(E[1]))[others]
    assert np.allclose(ratio, ratio[0]), 'non-capped genes must keep their relative profile'
    # O9: a supported runaway gain is left alone; an unsupported one is capped
    allow = np.zeros_like(E, dtype=bool)
    allow[1, big] = True
    out2, touched2 = mass_cap_rows(E, share, 0.02, allow=allow)
    assert touched2 == [] and np.array_equal(out2, E)
    return True


assert _selftest()
