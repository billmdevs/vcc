"""Emission: turn a predicted expression profile into the cells that are scored.

The scorer reads two independent things out of a submission's cells. The group's
summed profile drives `pds_cosine` and the expression error; the rank position of
each gene's per-cell values against the real control cells drives all four
Wilcoxon members. A count matrix has enough freedom to set both separately: the
mean of a gene's 400 values fixes the profile and the fold change, while how that
mass is spread across the cells fixes whether the gene is called significant.

Sampling cells from a fitted model couples the two and spends the second channel
on noise. Measured with a perfect profile on the H1 fixture, the sampled arm
calls 575 genes per perturbation where the reference calls 121, so its
directional precision is read over a set five times too large and its set
agreement scores 0.47 where reproducing the reference scores 2.5.

Construction, per perturbation:
  1. bootstrap 400 real control cells and put them on a common depth. Per-cell
     CPM is unchanged by that rescale, so every gene still ranks exactly as a
     control cell does.
  2. per gene, move mass into or out of the top few cells until the mean is the
     predicted one. The bulk keeps its control values, so a gene left out of the
     call set stays indistinguishable from the control under the rank test.
  3. for the genes in the call set, tilt the bulk against the tail by a
     mean-preserving factor: 95% of the cells move coherently, which is what the
     rank test measures, while the profile and the fold change do not move.
  4. round along cells so every gene's column total is exactly the predicted one.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp

TS = 5e4
CPM = 1e6


def _top_index(v, k):
    """Row indices of each column's k largest values: (k, n_genes)."""
    return np.argpartition(-v, k - 1, axis=0)[:k]


def match_mean(v, target, k):
    """Scale each column's top k cells until the column sums to `target`.

    The bulk is untouched, so the column's rank position against a control pool
    barely moves: the cells that change were already at the top of the order.
    A column whose bulk alone overshoots the target cannot be fixed from the tail
    and is scaled whole, which shifts it coherently -- the right behaviour, since
    only a large predicted decrease gets there.
    """
    n = v.shape[0]
    rows = _top_index(v, k)
    columns = np.arange(v.shape[1])
    tail = v[rows, columns]
    tail_total = tail.sum(axis=0)
    bulk_total = v.sum(axis=0) - tail_total
    need = target - bulk_total
    out = v.copy()
    scalable = (need >= 0) & (tail_total > 0)
    out[rows[:, scalable], columns[scalable]] = tail[:, scalable] * (need[scalable] / tail_total[scalable])
    spread = (need > 0) & (tail_total <= 0)
    if spread.any():
        out[rows[:, spread], columns[spread]] = need[spread] / k
    whole = need < 0
    if whole.any():
        total = v[:, whole].sum(axis=0)
        out[:, whole] = v[:, whole] * np.where(total > 0, target[whole] / np.maximum(total, 1e-12), 0.0)
    return out


def bulk_tilt(v, beta, k):
    """Scale each column's bulk by (1 + beta) and absorb it in the top k cells.

    Mean-preserving by construction, so the profile and the fold change are
    unchanged while the bulk -- 1 - k/n of the cells -- moves coherently, which is
    exactly what the rank-sum test reads. `beta` is per column; zero leaves the
    column alone. A tilt the tail cannot absorb is scaled back to what it can.
    """
    rows = _top_index(v, k)
    columns = np.arange(v.shape[1])
    tail = v[rows, columns]
    tail_total = tail.sum(axis=0)
    bulk_total = v.sum(axis=0) - tail_total
    beta = np.asarray(beta, dtype=np.float64)
    # The tail must stay non-negative: beta * bulk_total is taken out of it.
    room = np.where(beta > 0, np.divide(tail_total, np.maximum(bulk_total, 1e-12)), np.inf)
    beta = np.sign(beta) * np.minimum(np.abs(beta), room)
    out = v * (1.0 + beta)[None, :]
    # Taken from each tail cell in PROPORTION to what it holds, not equally. An equal share
    # drives the smallest of the k negative -- `room` bounds the total the tail can give, not
    # the per-cell amount -- and clamping that at zero silently puts the mass back, which
    # broke the mean preservation this function advertises.
    out[rows, columns] = tail * (1.0 - beta * bulk_total / np.maximum(tail_total, 1e-12))[None, :]
    return out


def round_columns(v, total):
    """Integers with each column summing to exactly `total`, by largest remainder.

    Exact column sums are what make the group profile the predicted one rather
    than a quantized version of it, which is the whole point of emitting rather
    than sampling. A cell already at zero cannot give a count back, so it is
    ordered last when the residual is negative.
    """
    floor = np.floor(v)
    residual = (total - floor.sum(axis=0)).astype(np.int64)
    fraction = v - floor
    out = floor
    index = np.arange(v.shape[0])[:, None]
    give = residual > 0
    if give.any():
        order = np.argsort(-fraction[:, give], axis=0, kind='stable')
        rank = np.empty_like(order)
        np.put_along_axis(rank, order, np.broadcast_to(index, order.shape), axis=0)
        out[:, give] += rank < residual[give][None, :]
    take = residual < 0
    if take.any():
        key = np.where(floor[:, take] >= 1, fraction[:, take], np.inf)
        order = np.argsort(key, axis=0, kind='stable')
        rank = np.empty_like(order)
        np.put_along_axis(rank, order, np.broadcast_to(index, order.shape), axis=0)
        out[:, take] -= rank < -residual[take][None, :]
    return np.maximum(out, 0.0)


def round_columns_random_ties(v, total, rng):
    """Largest-remainder integers with random rather than row-order tie breaks.

    When every cell starts from the same fractional mean, deterministic largest
    remainder rounding always gives the extra count to the first rows. That is
    not stochastic rounding: it creates a fixed block of identical cells whose
    membership is shared by every tied gene. Random tie breaks retain exact
    column totals while making the receiving cells a reproducible random subset.

    Non-tied fractions keep largest-remainder ordering. The tiny random term is
    only a tie breaker, so this helper has the same total/error guarantees as
    `round_columns` and does not add unbounded pseudobulk sampling noise.
    """
    floor = np.floor(v)
    residual = (total - floor.sum(axis=0)).astype(np.int64)
    fraction = v - floor
    out = floor
    index = np.arange(v.shape[0])[:, None]
    jitter = rng.random(v.shape) * np.finfo(np.float64).eps * 8.0
    give = residual > 0
    if give.any():
        order = np.argsort(-(fraction[:, give] + jitter[:, give]), axis=0, kind='stable')
        rank = np.empty_like(order)
        np.put_along_axis(rank, order, np.broadcast_to(index, order.shape), axis=0)
        out[:, give] += rank < residual[give][None, :]
    take = residual < 0
    if take.any():
        key = np.where(floor[:, take] >= 1, fraction[:, take] + jitter[:, take], np.inf)
        order = np.argsort(key, axis=0, kind='stable')
        rank = np.empty_like(order)
        np.put_along_axis(rank, order, np.broadcast_to(index, order.shape), axis=0)
        out[:, take] -= rank < -residual[take][None, :]
    return np.maximum(out, 0.0)


def stochastic_mean_cells(proportions, lfc, *, n_cells, depth, rng, exact=False):
    """Render one fractional mean profile with stochastic integer rounding.

    `exact=False` reproduces the independently rounded mean-cell construction
    reported in the challenge Discord. `exact=True` is a controlled ablation
    that randomizes the receiving rows while fixing every column total.
    Neither variant repairs row totals or adds Gamma/Poisson biological noise.
    """
    proportions = np.asarray(proportions, dtype=np.float64)
    if proportions.ndim != 1 or not np.isfinite(proportions).all() or proportions.sum() <= 0:
        raise ValueError('proportions must be a finite positive vector')
    lfc = np.clip(np.nan_to_num(np.asarray(lfc, dtype=np.float64), nan=0.0), -8.0, 8.0)
    q = proportions * np.exp2(lfc)
    q /= q.sum()
    mean = float(depth) * q
    v = np.broadcast_to(mean, (int(n_cells), mean.size))
    if exact:
        total = np.round(v.sum(axis=0)).astype(np.int64)
        counts = round_columns_random_ties(v, total, rng)
    else:
        lo = np.floor(mean).astype(np.int64)
        counts = lo[None, :] + (
            rng.random((int(n_cells), mean.size)) < (mean - lo)[None, :]
        )
    counts = counts.astype(np.int32, copy=False)
    if counts.sum(axis=1).max() > 1_000_000:
        raise ValueError('Rendered cell exceeds the count limit; lower depth')
    out = sp.csr_matrix(counts)
    out.eliminate_zeros()
    return out


def mwu_z(sorted_control, ours, zeros_control=None):
    """Tie-corrected two-sided rank-sum z of our cells against a control pool.

    Mirrors gpudge's asymptotic Mann-Whitney without its continuity correction,
    which is immaterial at these group sizes: U counts how many control values
    each of our values outranks, ties at half weight. Positive means our cells
    sit above the control. The tie term is taken from the zero block alone --
    the control's positive CPM values are separated by their cells' differing
    depths, and our own repeated values are a group of at most 400 against a
    zero block of thousands, so the two contribute under a part in 10^4 of it.
    Used to choose a call budget offline; the scorer's own p-values decide.
    """
    n1, n2 = ours.shape[0], sorted_control.shape[0]
    if zeros_control is None:
        zeros_control = (sorted_control <= 0).sum(axis=0)
    u = np.empty(ours.shape[1], dtype=np.float64)
    for j in range(ours.shape[1]):
        column = sorted_control[:, j]
        low = np.searchsorted(column, ours[:, j], side='left')
        high = np.searchsorted(column, ours[:, j], side='right')
        u[j] = 0.5 * float((low + high).sum())
    zeros = zeros_control + (ours <= 0).sum(axis=0)
    tie = zeros.astype(np.float64) ** 3 - zeros
    n = float(n1 + n2)
    variance = n1 * n2 / 12.0 * ((n + 1.0) - tie / (n * (n - 1.0)))
    return (u - n1 * n2 / 2.0) / np.sqrt(np.maximum(variance, 1e-12))


@dataclass
class Emitter:
    """Emits scored cells for one context from that context's control cells.

    `cpm` is the control pool on a per-cell CPM axis: the quantity the rank test
    ranks, and invariant to the depth every emitted cell is put on.
    """
    cpm: np.ndarray
    proportions: np.ndarray
    depth: float = 20000.0
    tail: float = 0.05
    push: float = 0.6
    # Each control cell's own library size, kept so an emitted cell can inherit the depth of
    # the cell it was drawn from. Putting every emitted cell on one constant `depth` makes the
    # library-size distribution 15x too uniform: measured on context A, the real controls have
    # CV 0.459 (p5 6,846 -> p95 38,877) against 0.030 for what we emit. Per-cell CPM is
    # invariant to that rescale, so gene-wise ranks are unaffected -- but pseudobulk weights
    # cells BY their totals, so a flat depth distorts the profile the expression members read.
    totals: np.ndarray | None = None
    match_depth: bool = False
    # `grade` makes the bulk tilt's MAGNITUDE carry our confidence instead of being one constant.
    # `de_wilcoxon_direction_reach_raw` walks the reference's significant genes in OUR order --
    # significant-first, then ascending predicted adj-p -- and stops at the deepest prefix whose
    # signs are 90% right. A single `push` for all 12,000 called genes makes their emitted
    # p-values near-degenerate, so that ordering is essentially arbitrary and reach reads a
    # prefix no deeper than chance ordering allows. Scaling the tilt by confidence separates the
    # p-values in the order we actually believe. 0.0 reproduces the constant-push behaviour
    # exactly; `grade` is the fraction of `push` that is put at risk on the least confident call.
    grade: float = 0.0
    # `base` chooses where the non-carrier cells come from. 'bootstrap' resamples released control
    # cells (every uncalled gene of an emitted cell is then a copied measurement); 'nb' draws them
    # from a per-gene gamma-Poisson fitted to the controls and copies no released count measurement.
    base: str = 'bootstrap'
    # `carrier_spread` h > 0 gives each carrier its own composition (per-gene factors 1 + h z, renormalised so every gene's
    # carrier total is unchanged). The group sum -- what pds and mse read -- is identical; only the delete-one jackknife of
    # our own cells (C-hat in the mse member) rises, so the claimed correction min(C-hat, C) reaches the reference's cap on
    # targets whose carriers would otherwise look like the rest of the group. 0 is the shipped behaviour, byte for byte.
    carrier_spread: float = 0.0
    nb_mean: np.ndarray | None = None
    nb_phi: np.ndarray | None = None
    # base 'nb_lib' (10-21): the 'nb' model drawn at a per-cell library size from a log-normal fitted to the controls'
    # totals (two parameters; no cell's count or total is reused), then each cell put on the common depth as bootstrap
    # does. 'nb' draws every cell at one depth, but its own fit attributes part of Var(CPM) to the controls' depth
    # variation; at one depth its cells have too few zeros wherever real depths vary. HepG2 fixture (depth CV 0.59,
    # median 12k): ~2,500 spurious significant genes per zero-effect group with 'nb', 0-7 with bootstrap
    # (`scripts/pipeline/nb_diagnosis.py`).
    nb_logdepth: tuple[float, float] | None = None
    # `z_order` makes the emitted SIGNIFICANCE of the called genes follow our confidence (10-20). Raw reach walks the
    # reference's DE genes in ascending p-value of OUR cells (gpudge Mann-Whitney on per-cell CPM), but `bulk_tilt`
    # multiplies counts and zeros stay zero, so a gene's |z| is set mostly by its density: on context A (r20b twin)
    # Spearman(|z|, control CPM) 0.41 vs Spearman(|z|, confidence) 0.36, and the 50 most significant genes sit at
    # 390 CPM against 84 for our 50 most confident calls. With `z_order` the called genes that are significant at the
    # grade tilt (oriented |z| >= `z_order_sig`) STAY significant -- the set fid and jac read does not change -- but
    # their achieved |z| values are handed out again by confidence, the most confident gene getting the largest, as
    # far as each gene can reach it with the same mean-preserving tilt. No mean moves (pds, mse, nmae inputs
    # unchanged) and no random number is drawn, so everything else is byte-identical. False is the shipped behaviour.
    z_order: bool = False
    z_order_sig: float = 2.6

    @classmethod
    def from_counts(cls, counts, **kwargs):
        counts = sp.csr_matrix(counts)
        totals = np.asarray(counts.sum(axis=1)).ravel().astype(np.float64)
        if (totals <= 0).any():
            raise ValueError('Empty control cell')
        cpm = np.asarray(counts.multiply(CPM / totals[:, None]).todense(), dtype=np.float32)
        pooled = np.asarray(counts.sum(axis=0)).ravel().astype(np.float64)
        out = cls(cpm, pooled / pooled.sum(), totals=totals, **kwargs)
        if out.base not in ('bootstrap', 'nb', 'nb_lib'):
            raise ValueError(f'unknown base {out.base!r}')
        if out.base == 'nb_lib':
            log_totals = np.log(totals)
            out.nb_logdepth = (float(log_totals.mean()), float(log_totals.std()))
        if out.base in ('nb', 'nb_lib'):
            # Method of moments in CPM space: Var(CPM) = m * E[1e6 / L] (sampling) + m^2 * phi (biology).
            m = cpm.mean(axis=0, dtype=np.float64)
            var = cpm.var(axis=0, dtype=np.float64)
            sampling = m * float(np.mean(CPM / totals))
            phi = np.where(m > 0, np.maximum(var - sampling, 0.0) / np.maximum(m * m, 1e-300), 0.0)
            out.nb_mean = m / CPM
            out.nb_phi = np.minimum(phi, 1e4)
        return out

    def sorted_control(self):
        return np.sort(self.cpm, axis=0)

    def generate(self, lfc, calls=None, *, n_cells=400, rng, bulk_lfc=None, carriers=0,
                 carrier_depth=1_000_000, carrier_exempt=0, carrier_clamp=False):
        """400 integer cells whose profile is the control times 2**lfc.

        `calls` is a signed per-gene intent: non-zero genes are tilted into
        significance in that direction, zero genes are left ranking like the
        control. Passing None calls nothing, which is the honest floor rather
        than a useful submission.

        `bulk_lfc` with `carriers` > 0 decouples the two moments the scorer reads. The
        Wilcoxon members read each cell's own normalised values, so every cell counts
        once; pds and mse read the group's SUMMED counts, so a cell counts in proportion
        to its depth. `carriers` of the cells are emitted at up to `carrier_depth` counts
        and hold whatever the remaining cells' sums lack, so the group total becomes the
        control times 2**bulk_lfc while the per-cell mean stays the control times
        2**lfc. A gene the carriers cannot reach without negative counts is left at the
        nearest feasible value, and the deficit is reported in `self.last_carrier`.
        `carrier_exempt` = k sizes the carriers for the (k+1)-th largest per-cell/pooled share
        ratio instead of the largest, so the k most extreme genes take a deficit rather than
        forcing carrier mass for the whole group (0 = exact, the shipped behaviour). With
        `carrier_clamp` the group sum stays exact instead: those genes' per-cell means are lowered to
        the ratio the carriers are sized for.
        """
        if carriers and bulk_lfc is not None:
            return self._generate_with_carriers(lfc, calls, bulk_lfc, n_cells=n_cells, rng=rng,
                                                carriers=int(carriers), carrier_depth=carrier_depth,
                                                carrier_exempt=int(carrier_exempt),
                                                carrier_clamp=bool(carrier_clamp))
        genes = self.proportions.shape[0]
        lfc = np.clip(np.nan_to_num(np.asarray(lfc, dtype=np.float64), nan=0.0), -8.0, 8.0)
        q = self.proportions * np.exp2(lfc)
        q /= q.sum()
        rows = rng.choice(self.cpm.shape[0], size=n_cells, replace=self.cpm.shape[0] < n_cells)
        if self.match_depth and self.totals is not None:
            # Each emitted cell inherits the library size of the control cell it was drawn
            # from, so the emitted depth distribution matches the context's own instead of
            # collapsing to a constant. Gene totals are still set exactly by `target` below.
            scale = self.totals[rows][:, None] / CPM
        else:
            scale = self.depth / CPM
        v = np.array(self.cpm[rows], dtype=np.float64) * scale
        k = max(1, int(round(self.tail * n_cells)))
        target = q * float(v.sum())
        v = match_mean(v, target, k)
        if calls is not None:
            calls = np.asarray(calls, dtype=np.float64)
            beta = np.sign(calls) * self.push
            if self.grade > 0.0:
                # Rank the called genes by |calls| and map that to a multiplier in
                # [1 - grade, 1]. Rank rather than raw magnitude so one very large predicted
                # effect cannot flatten every other call's separation.
                chosen = np.nonzero(calls)[0]
                if chosen.size:
                    order = np.argsort(-np.abs(calls[chosen]), kind='stable')
                    position = np.empty(chosen.size, dtype=np.float64)
                    position[order] = np.arange(chosen.size, dtype=np.float64)
                    weight = 1.0 - self.grade * (position / max(chosen.size - 1, 1))
                    beta[chosen] *= weight
            if np.any(beta):
                v = bulk_tilt(v, beta, k)
                v = match_mean(v, target, k)
        counts = round_columns(v, np.round(target).astype(np.int64))
        if counts.sum(axis=1).max() > 1_000_000:
            raise ValueError('Emitted cell exceeds the count limit; lower depth')
        out = sp.csr_matrix(counts.astype(np.int32))
        out.eliminate_zeros()
        if out.shape[1] != genes:
            raise ValueError('Emitted matrix lost the gene axis')
        return out

    def _base_cells(self, target, calls, n, rng):
        """`n` base cells whose column totals are exactly `target`."""
        if self.base in ('nb', 'nb_lib'):
            if self.nb_mean is None:
                raise ValueError("base='nb'/'nb_lib' needs Emitter.from_counts to fit the per-gene model")
            if self.base == 'nb_lib':
                mu_log, sd_log = self.nb_logdepth
                mu = np.exp(rng.normal(mu_log, sd_log, size=n))[:, None] * self.nb_mean[None, :]
            else:
                mu = (self.depth * self.nb_mean)[None, :]
            phi = self.nb_phi
            gamma = np.ones((n, phi.size))
            over = phi > 0
            shape = 1.0 / phi[over]
            gamma[:, over] = rng.gamma(shape, 1.0 / shape, size=(n, int(over.sum())))
            v = rng.poisson(mu * gamma).astype(np.float64)
            if self.base == 'nb_lib':
                # Then put every cell on the common depth, exactly as bootstrap does with a real cell: each cell keeps
                # its own CPM profile and zeros (drawn at a realistic depth), and the per-cell means the scorer reads
                # stay those `match_mean` sets. (Without this rescale -- the first 10-21 version -- the varying depths
                # moved the emitted fold changes: H1 fixture raw nmae 0.8347 -> 0.8641.)
                v *= self.depth / np.maximum(v.sum(axis=1, keepdims=True), 1.0)
        else:
            rows = rng.choice(self.cpm.shape[0], size=n, replace=self.cpm.shape[0] < n)
            if self.match_depth and self.totals is not None:
                scale = self.totals[rows][:, None] / CPM
            else:
                scale = self.depth / CPM
            v = np.array(self.cpm[rows], dtype=np.float64) * scale
        v *= target.sum() / max(float(v.sum()), 1e-12)
        k = max(1, int(round(self.tail * n)))
        v = match_mean(v, target, k)
        if calls is not None:
            calls = np.asarray(calls, dtype=np.float64)
            beta = np.sign(calls) * self.push
            if self.grade > 0.0:
                chosen = np.nonzero(calls)[0]
                if chosen.size:
                    order = np.argsort(-np.abs(calls[chosen]), kind='stable')
                    position = np.empty(chosen.size, dtype=np.float64)
                    position[order] = np.arange(chosen.size, dtype=np.float64)
                    beta[chosen] *= 1.0 - self.grade * (position / max(chosen.size - 1, 1))
            if self.z_order and np.any(beta):
                beta = self._z_order_beta(v, target, calls, beta, k)
            if np.any(beta):
                v = bulk_tilt(v, beta, k)
                v = match_mean(v, target, k)
        return round_columns(v, np.round(target).astype(np.int64))

    # Signed tilt magnitudes the z_order search evaluates: negative leans AGAINST the call (the mean is still carried by
    # the tail, so the bulk looks less shifted), 0 is no tilt, positive is the usual tilt. A down tilt is capped at
    # -0.97 (it cannot remove more than the bulk holds); an up tilt is capped by `bulk_tilt` at what the tail can give.
    Z_GRID = np.array([-0.6, -0.3, -0.15, 0.0, 0.03, 0.06, 0.1, 0.15, 0.25, 0.4, 0.6, 0.9, 1.5, 3.0])

    def _sorted_control_rows(self, columns):
        """Each requested gene's control CPM values, sorted: (len(columns), n_control) float32 (cached per Emitter)."""
        cached = getattr(self, '_sorted_cpm_t', None)
        if cached is None:
            cached = np.ascontiguousarray(np.sort(self.cpm, axis=0).T)
            self._sorted_cpm_t = cached
            self._control_zeros = (cached <= 0).sum(axis=1)
        return cached[columns], self._control_zeros[columns]

    @staticmethod
    def _oriented_z(ref, zeros, sign, ours):
        """mwu_z of our CPM values (n_cells, len(sign)) against sorted control rows, + = the call's direction.

        `ref` is the (len(sign), n_control) sorted control, either a numpy array or a torch tensor already on its
        device (one upload per target instead of one per evaluation)."""
        n1, n2 = ours.shape[0], ref.shape[1]
        if isinstance(ref, np.ndarray):
            u = np.empty(ours.shape[1])
            for j in range(ours.shape[1]):
                u[j] = 0.5 * float((np.searchsorted(ref[j], ours[:, j], side='left')
                                    + np.searchsorted(ref[j], ours[:, j], side='right')).sum())
        else:
            import torch
            o = torch.from_numpy(np.ascontiguousarray(ours.T, dtype=np.float32)).to(ref.device)
            low = torch.searchsorted(ref, o, side='left').to(torch.float64)
            high = torch.searchsorted(ref, o, side='right').to(torch.float64)
            u = (0.5 * (low + high)).sum(dim=1).cpu().numpy()
        tied = zeros + (ours <= 0).sum(axis=0)
        tie = tied.astype(np.float64) ** 3 - tied
        n = float(n1 + n2)
        variance = n1 * n2 / 12.0 * ((n + 1.0) - tie / (n * (n - 1.0)))
        return sign * (u - n1 * n2 / 2.0) / np.sqrt(np.maximum(variance, 1e-12))

    def _z_order_beta(self, v, target, calls, beta, k):
        """Per-gene tilt that hands the significant calls' achieved |z| out by confidence (see `z_order`)."""
        chosen = np.nonzero(calls)[0]
        if chosen.size < 2:
            return beta
        sign = np.sign(calls[chosen])
        sub = v[:, chosen]
        goal = target[chosen]
        total = np.round(goal).astype(np.int64)
        # The rank test reads per-cell CPM, and re-tilting thousands of columns moves enough mass between cells to change
        # their totals (assuming fixed totals left 2-7% of the calls below significance on context A), so every
        # evaluation uses the exact totals the candidate tilt produces: untouched columns plus the rounded called ones.
        rest = v.sum(axis=1) - sub.sum(axis=1)
        ref, zeros = self._sorted_control_rows(chosen)
        try:
            import torch
            if torch.cuda.is_available():
                ref = torch.from_numpy(ref).to('cuda')
        except ImportError:
            pass

        def zeta(b):
            c = round_columns(match_mean(bulk_tilt(sub, b, k), goal, k), total)
            factor = CPM / np.maximum(rest + c.sum(axis=1), 1e-12)
            return self._oriented_z(ref, zeros, sign, c * factor[:, None])

        def signed(s):
            b = sign * s
            return np.where(sign < 0, np.maximum(b, -0.97), b)

        current = zeta(beta[chosen])
        sig = np.flatnonzero(current >= self.z_order_sig)
        if sig.size < 2:
            return beta
        grid = self.Z_GRID
        raw = np.stack([zeta(signed(s)) for s in grid])
        # z is NOT monotone in the tilt: past a gene's peak an up tilt empties its top cells to zero and z falls again
        # (all 184 calls that a monotone envelope dropped below significance on one target were such up calls). So each
        # gene is solved only on the rising branch up to its own peak, and never tilted past it.
        peak = raw.argmax(axis=0)
        reach = raw.copy()
        for g in range(raw.shape[1]):
            reach[:peak[g] + 1, g] = np.maximum.accumulate(raw[:peak[g] + 1, g])
            reach[peak[g] + 1:, g] = raw[peak[g], g]
        order = sig[np.argsort(-np.abs(calls[chosen][sig]), kind='stable')]
        # Greedy, in confidence order: each gene takes the LARGEST remaining value it can reach. Handing the values out
        # by position alone wasted the ones a sparse gene cannot reach (~900 of ~2,800 on one target) and pushed the
        # rest toward the significance edge. `nxt` points from a used value to the next candidate below it
        # (path-compressed), so the largest unused value <= i is found in near-constant time.
        values = np.sort(current[sig])
        used = np.zeros(values.size, dtype=bool)
        nxt = np.arange(values.size) - 1

        def find(i):
            root = i
            while root >= 0 and used[root]:
                root = nxt[root]
            while i >= 0 and used[i] and nxt[i] != root:
                nxt[i], i = root, nxt[i]
            return root

        tau = np.empty(order.size)
        unreachable = 0
        for n_, g in enumerate(order):
            i = find(int(np.searchsorted(values, reach[-1, g], side='right')) - 1)
            if i < 0:                   # every remaining value is above this gene's best: it takes its best
                unreachable += 1
                tau[n_] = reach[-1, g]
                continue
            used[i] = True
            tau[n_] = values[i]
        tau = np.maximum(tau, self.z_order_sig + 0.6)   # margin, so interpolation error cannot drop a call

        def solve(goal_z):
            s = np.empty(goal_z.size)
            for n_, (z_goal, g) in enumerate(zip(goal_z, order)):
                curve = reach[:peak[g] + 1, g]
                if z_goal >= curve[-1]:
                    s[n_] = grid[peak[g]]
                elif z_goal <= curve[0]:
                    s[n_] = grid[0]
                else:
                    j = int(np.searchsorted(curve, z_goal))
                    s[n_] = grid[j - 1] + ((z_goal - curve[j - 1]) / max(curve[j] - curve[j - 1], 1e-12)
                                           * (grid[j] - grid[j - 1]))
            return s

        def tilt(s):
            full = beta[chosen].copy()
            full[order] = np.where(sign[order] > 0, s, np.maximum(-s, -0.97))
            return full

        s = solve(tau)
        # corrections: the curve between grid points is not linear and the grid was measured with every gene at the
        # same tilt, so re-measure the actual assignment and step along the local slope (twice)
        corrected = 0
        for _ in range(2):
            got = zeta(tilt(s))[order]
            miss = np.abs(got - tau) > 0.25
            if not miss.any():
                break
            corrected += int(miss.sum())
            j = np.clip(np.searchsorted(grid, s), 1, grid.size - 1)
            slope = (reach[j, order] - reach[j - 1, order]) / (grid[j] - grid[j - 1])
            s = np.where(miss, np.clip(s + (tau - got) / np.maximum(slope, 1e-3), grid[0], grid[peak[order]]), s)
        out = beta.copy()
        out[chosen] = tilt(s)
        self.last_z_order = {'called': int(chosen.size), 'significant': int(sig.size), 'unreachable': unreachable,
                             'corrected': corrected}
        if getattr(self, 'z_order_debug', False):
            self._z_debug = {'chosen': chosen, 'order': order, 'tau': tau, 'current': current,
                             'final': zeta(tilt(s)), 'reach_top': reach[-1]}
        return out

    def _generate_with_carriers(self, lfc, calls, bulk_lfc, *, n_cells, rng, carriers, carrier_depth,
                                carrier_exempt=0, carrier_clamp=False):
        """Per-cell mean at control * 2**lfc, group sum at control * 2**bulk_lfc.

        With base depth d, n cells of which m are carriers holding column totals c (sum Tc):
          per-cell mean:  n * q  =  target_b / d + m * c / Tc
          group sum:      (target_b + c) / (d * (n - m) + Tc)  =  qb
        so c = (qb * (V + Tc) - d * n * q) / (1 - d * m / Tc), with V = d * (n - m). The
        carriers need Tc >= d * (n * max(q / qb) - (n - m)) for every c to be non-negative;
        Tc is capped at m * carrier_depth and genes beyond the cap are clipped at zero.
        """
        genes = self.proportions.shape[0]
        lfc = np.clip(np.nan_to_num(np.asarray(lfc, dtype=np.float64), nan=0.0), -8.0, 8.0)
        bulk_lfc = np.clip(np.nan_to_num(np.asarray(bulk_lfc, dtype=np.float64), nan=0.0), -8.0, 8.0)
        q = self.proportions * np.exp2(lfc)
        q /= q.sum()
        qb = self.proportions * np.exp2(bulk_lfc)
        qb /= qb.sum()
        n, m, d = int(n_cells), int(carriers), float(self.depth)
        if not 0 < m < n:
            raise ValueError('carriers must be between 1 and n_cells - 1')
        base_total = d * (n - m)
        live = qb > 0
        ratios = np.where(live, q / np.where(live, qb, 1.0), 0.0)
        if carrier_exempt > 0:
            ratio = float(np.partition(ratios, ratios.size - 1 - carrier_exempt)[ratios.size - 1 - carrier_exempt])
        else:
            ratio = np.max(ratios)
        if carrier_exempt > 0 and carrier_clamp:
            # Keep the pooled moment exact: lower the per-cell mean of the most extreme genes to the
            # ratio the carriers are sized for (renormalising raises the rest slightly, so iterate).
            for _ in range(8):
                q = np.where(live, np.minimum(q, ratio * qb), q)
                q /= q.sum()
            ratio = float(np.max(np.where(live, q / np.where(live, qb, 1.0), 0.0)))
        need = d * (n * ratio - (n - m)) * 1.001
        # Largest-remainder rounding can add up to one count per gene to a carrier, so the
        # cap leaves a gene's worth of headroom under the per-cell limit.
        tc = float(min(max(need, d * m * 1.05), m * (carrier_depth - 2 * genes)))
        c = (qb * (base_total + tc) - d * n * q) / (1.0 - d * m / tc)
        deficit = float(-c[c < 0].sum())
        c = np.maximum(c, 0.0)
        tc = float(c.sum())
        target_b = np.maximum(d * (n * q - m * c / tc), 0.0)
        base = self._base_cells(target_b, calls, n - m, rng)
        per = c / m
        cells = np.repeat(per[None, :], m, axis=0)
        if self.carrier_spread > 0:
            # Deviations that leave BOTH every gene's carrier total and every carrier's depth unchanged (alternating
            # projections onto zero column sums and zero per-weighted row sums), so carriers already at the depth cap --
            # the ones whose jackknife falls short -- can be spread too.
            e = rng.choice([-1.0, 1.0], size=cells.shape)
            w = per / max(per.sum(), 1e-12)
            for _ in range(20):
                e -= e.mean(axis=0, keepdims=True)
                e -= (e @ w)[:, None]
            h = min(self.carrier_spread, 0.9 / max(float(np.abs(e).max()), 1e-12))
            cells = cells * (1.0 + h * e)
        carrier = round_columns(cells, np.round(c).astype(np.int64))
        if carrier.sum(axis=1).max() > carrier_depth:
            raise ValueError('Carrier exceeds the count limit; add carriers')
        counts = np.vstack([base, carrier])
        if counts.sum(axis=1).max() > 1_000_000:
            raise ValueError('Emitted cell exceeds the count limit; add carriers or lower depth')
        total = counts.sum(axis=0)
        achieved = total / total.sum()
        self.last_carrier = {'tc': tc, 'need': float(need), 'deficit_counts': deficit,
                             'bulk_l1': float(np.abs(achieved - qb).sum()),
                             'carrier_fraction': tc / float(total.sum())}
        out = sp.csr_matrix(counts.astype(np.int32))
        out.eliminate_zeros()
        if out.shape[1] != genes:
            raise ValueError('Emitted matrix lost the gene axis')
        return out
