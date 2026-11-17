"""Approximate mappings fitted to aggregate public leaderboard values.

These historical anchors are useful for rough comparisons, not exact scoring or
forecasts. The official scorer normalizes within contexts and clamps MSE before
aggregation; reconstructing that operation from aggregate raw values is not
possible in general. On the 2026-09-30 top 100, scaled errors reach .0053 for NMAE.
Use official local bundles and context-level results for experiment decisions.
A fixture's raw values also need not transfer to the hidden challenge contexts.
"""
from __future__ import annotations

import csv
from pathlib import Path

#: (baseline, replicate) per member, solved from the 2026-09-29 board.
ANCHORS = {
    'pds': (0.50161, 0.95062),
    'mse': (0.98807, 0.03729),
    'nmae': (1.00117, 0.39196),
    'fid': (0.51259, 0.80912),
    'reach': (0.07875, 0.96620),
    'jac': (0.03032, 0.40478),
}
RAWNAME = {
    'pds': 'pds_cosine',
    'mse': 'expr_mse_unbiased_capped_norm',
    'nmae': 'de_wilcoxon_lfc_nmae',
    'fid': 'de_wilcoxon_direction_fidelity_yield_raw',
    'reach': 'de_wilcoxon_direction_reach_raw',
    'jac': 'de_wilcoxon_sig_jaccard',
}


def read_raw(agg_csv: str | Path) -> dict[str, float]:
    """The six raw members from a cell-eval2 `agg_results.csv` mean row."""
    rows = {r['statistic']: r for r in csv.DictReader(open(agg_csv))}
    if 'mean' not in rows:
        raise ValueError(f'no mean row in {agg_csv}')
    out = {}
    for short, column in RAWNAME.items():
        value = rows['mean'].get(column, '')
        out[short] = float(value) if value not in ('', 'NaN', None) else float('nan')
    return out


def scale(raw: dict[str, float]) -> dict[str, float]:
    """Approximate board-scaled members plus their mean. Only `mse` clamps, and it clamps to [0, 1].

    The other five keep `clamp_high=None` and may go negative -- the field's fid is routinely
    below zero and that is a real score, not an artifact, so clamping them would flatter an arm
    exactly where over-calling is being punished.
    """
    out = {}
    for short, (b, r) in ANCHORS.items():
        value = raw.get(short, float('nan'))
        s = (value - b) / (r - b)
        out[short] = min(max(s, 0.0), 1.0) if short == 'mse' else s
    out['overall'] = sum(out[k] for k in ANCHORS) / len(ANCHORS)
    return out
