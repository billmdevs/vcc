"""Describe unstable local reference scales; does not change official scoring."""
from pathlib import Path
import argparse
import json
import math
import pandas as pd
from vcc26.evalx.tierA import SIX, SHORT
from vcc26.provenance import atomic_json, file_identity


def inspect(bundle):
    bundle = Path(bundle)
    baseline = pd.read_csv(bundle / 'baseline_agg.csv').set_index('statistic')
    anchors = pd.read_parquet(bundle / 'anchor_agg.parquet').set_index('metric')
    rows = []
    for metric in SIX:
        b = float(baseline.loc['mean', metric])
        anchor = anchors.loc[metric]
        replicate = float(anchor['replicate'])
        sd = float(anchor['replicate_sd'])
        span = abs(replicate - b)
        ratio = sd / span if span else None
        count = baseline.loc['count', metric]
        rows.append({'metric': SHORT[metric], 'baseline': b, 'replicate': replicate,
                     'absolute_span': span, 'replicate_sd': sd,
                     'sd_over_span': ratio,
                     'baseline_n': int(count) if math.isfinite(count) else None,
                     'replicate_n_min': int(anchor['n_perturbations_min']) if math.isfinite(anchor['n_perturbations_min']) else None,
                     'replicate_n_max': int(anchor['n_perturbations_max']) if math.isfinite(anchor['n_perturbations_max']) else None,
                     'unstable_heuristic': span <= 2 * sd or not math.isfinite(span)})
    return {'bundle': file_identity(bundle / 'manifest.json'),
            'interpretation': 'Descriptive heuristic, not a hypothesis test or a competition rule. Replicate-split SD is not independent uncertainty. A flagged scale should not drive promotion alone.',
            'metrics': rows}


if __name__ == '__main__':
    p = argparse.ArgumentParser(); p.add_argument('bundle', type=Path); p.add_argument('--output', type=Path)
    args = p.parse_args(); result = inspect(args.bundle)
    if args.output: atomic_json(args.output, result)
    print(json.dumps(result, indent=2, allow_nan=False))
