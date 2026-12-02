"""Scored-space profiles, effects and split-half noise from the pseudobulk atlas.

Profiles follow the metric definition, b = log1p(TS * P / sum P), always over an
explicit gene set so that screens measuring different genes are compared on the
same normalization. Effects are b(target) - b(control). Because each atlas screen
holds two random halves, the sampling variance of a full-data effect is estimated
without bias as |delta_A - delta_B|^2 / 4.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
from dataclasses import dataclass
from functools import cached_property
from pathlib import Path

import numpy as np
import pandas as pd

TS = 5e4
CONTROL = 'non-targeting'
ATLAS = DATA_ROOT / 'atlas'


def profile(counts):
    """log1p(TS * P / sum P) row-wise over the given columns."""
    counts = np.asarray(counts, dtype=np.float64)
    total = counts.sum(axis=-1, keepdims=True)
    return np.log1p(TS * counts / np.maximum(total, 1e-12))


@dataclass
class Screen:
    name: str
    targets: pd.DataFrame
    sums: np.ndarray
    measured: np.ndarray

    @classmethod
    def load(cls, name, root=ATLAS):
        r = Path(root) / name
        if not (r / 'complete.json').exists():
            raise FileNotFoundError(f'Atlas screen not built: {r}')
        return cls(name, pd.read_csv(r / 'targets.csv'), np.load(r / 'sums.npy', mmap_mode='r'), np.load(r / 'measured.npy'))

    @cached_property
    def row(self):
        return {t: i for i, t in enumerate(self.targets.target)}

    @cached_property
    def cells(self):
        return pd.Series((self.targets.cells_a + self.targets.cells_b).to_numpy(), index=self.targets.target)

    def halves(self, targets, genes):
        """Summed counts per half: (2, len(targets), len(genes))."""
        rows = [self.row[t] for t in targets]
        return np.asarray(self.sums[:, rows][:, :, genes], dtype=np.float64)

    def control_halves(self, genes):
        return self.halves([CONTROL], genes)[:, 0]

    def effects(self, targets, genes):
        """Full effects (targets x genes) and per-gene sampling variance of each effect."""
        s = self.halves(targets, genes)
        c = self.control_halves(genes)
        full = profile(s[0] + s[1]) - profile(c[0] + c[1])
        a = profile(s[0]) - profile(c[0])
        b = profile(s[1]) - profile(c[1])
        return full, (a - b) ** 2 / 4.0

    def control_proportions(self, genes):
        c = self.control_halves(genes)
        total = c[0] + c[1]
        return total / total.sum()

    def log_ratio(self, targets, genes, prior_cells=5.0):
        """log2 pooled-proportion ratio, shrunk by adding prior_cells worth of control profile."""
        return self.log_ratio_halves(targets, genes, prior_cells)[0]

    def log_ratio_halves(self, targets, genes, prior_cells=5.0):
        """log2 ratios from all cells and from each half separately: (full, half_a, half_b)."""
        s = self.halves(targets, genes)
        c = self.control_halves(genes)
        table = self.targets.set_index('target')
        cells_a = table.loc[list(targets), 'cells_a'].to_numpy(dtype=np.float64)
        cells_b = table.loc[list(targets), 'cells_b'].to_numpy(dtype=np.float64)
        control = table.loc[CONTROL]
        return (_log_ratio(s[0] + s[1], c[0] + c[1], cells_a + cells_b, control.cells_a + control.cells_b, prior_cells),
                _log_ratio(s[0], c[0], cells_a, control.cells_a, prior_cells),
                _log_ratio(s[1], c[1], cells_b, control.cells_b, prior_cells))


def _log_ratio(counts, control, cells, control_cells, prior_cells):
    per_cell = control / max(float(control_cells), 1.0)
    depth = counts.sum(axis=1, keepdims=True) / np.maximum(np.asarray(cells)[:, None] * per_cell.sum(), 1e-12)
    shrunk = counts + prior_cells * per_cell[None, :] * depth
    q = shrunk / np.maximum(shrunk.sum(axis=1, keepdims=True), 1e-12)
    base = control / max(float(control.sum()), 1e-12)
    with np.errstate(divide='ignore', invalid='ignore'):
        lfc = np.log2(q / base)
    lfc[:, base == 0] = 0.0
    return np.nan_to_num(lfc, nan=0.0, posinf=0.0, neginf=0.0)


def realize(control_proportions, lfc):
    """Scored-space effect of multiplying a context's control proportions by 2**lfc."""
    p = np.asarray(control_proportions, dtype=np.float64)
    # Fix reduction order across C/F-layout inputs. An infinitesimal residue in
    # a mathematically zero row becomes an arbitrary direction under cosine.
    effects = np.ascontiguousarray(lfc, dtype=np.float64)
    q = p[None, :] * np.exp2(effects)
    q /= q.sum(axis=1, keepdims=True)
    delta = np.log1p(TS * q) - np.log1p(TS * p)[None, :]
    expressed = effects[:, p > 0]
    no_change = np.ptp(expressed, axis=1) == 0
    delta[no_change] = 0.0
    return delta
