"""Score a local run on the COMPETITION's scale instead of a fixture's.

Every local decision this campaign made was scaled by its own fixture's anchors, and those
anchors are not the board's: H1 puts the mse baseline at b~0.960 where the board puts it at
0.98807, so an arm that clears the board's gate can read as worthless locally (measured: the
alpha=0.30 arm scores +0.0042 on H1's scale and +0.0337 on the board's, an 8x difference in
the member the campaign is trying to move).

The anchors below are SOLVED, not assumed. `GET /api/leaderboard` returns raw and scaled
values for all 1213 scored entries; regressing raw on scaled over the entries where a member
is strictly interior (clamped points carry no slope) recovers b and r to a maximum residual of
1.4e-2, and reproduces every entry's published per-member score.

This answers "what would the challenge pay for this raw value", which is the question a local
arm is being asked. It does NOT make a fixture's raw values equal to the challenge's -- the
panels differ -- so read these as a ranking over arms and a delta, never as a board forecast.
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
    """Board-scaled members plus the overall. Only `mse` clamps, and it clamps to [0, 1].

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
