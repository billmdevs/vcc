"""Leave-one-context-out transfer benchmark in scored space.

For each held-out screen, a challenge-like panel is chosen from that screen's own data
(non-essential targets with enough cells, ranked by noise-corrected response energy,
mirroring "a strong set of perturbations and responses"), plus a random panel of the
same eligibility. Predictors see only the other screens and the held-out screen's control
composition, which is what the challenge provides. Metrics are the exact pds and the
noise-corrected expression error, with the optimal global scale reported separately so
that direction and magnitude are not confounded.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import time

import numpy as np
import pandas as pd

from vcc26.atlas import CONTROL, Screen, profile, realize
from vcc26.bench import mse_ratio, optimal_scale, pds, pooled_cosine
from vcc26.provenance import atomic_json, file_identity
from vcc26.transfer import combine, neighbor_bins, neighbor_lfc, neighbor_pairs, noise_model, shrink_lfc, source_lfc, tss_table

DATA = DATA_ROOT
OUT = DATA / 'campaign/20260911/transfer_bench'
DEFAULT_SCREENS = {'K562': 'replogle_k562_gwps', 'HCT116': 'orion_hct116', 'HEK293T': 'orion_hek293t'}
SIGNATURES = {'K562': 'replogle_k562_gwps', 'HCT116': 'xatlas_hct116', 'HEK293T': 'xatlas_hek293t'}


def axis():
    return pd.read_csv(DATA / 'challenge2026/gene_names.csv').gene_name.astype(str).to_numpy()


def essential_library():
    names = set()
    for n in ['replogle_k562_essential', 'replogle_rpe1']:
        names |= set(pd.read_parquet(DATA / f'signatures/{n}.stats.pert.parquet').target)
    return names - {CONTROL}


def select_panels(held, genes, gene_names, sources, essential, n=300, min_cells=100, min_source_cells=50, seed=0):
    index = {g: i for i, g in enumerate(gene_names)}
    eligible = [t for t in held.targets.target if t != CONTROL and held.cells[t] >= min_cells and t not in essential
                and t in index and any(s.cells.get(t, 0) >= min_source_cells for s in sources.values())]
    energy = []
    for start in range(0, len(eligible), 500):
        chunk = eligible[start:start + 500]
        delta, var = held.effects(chunk, genes)
        own = np.array([index[t] for t in chunk])
        delta[np.arange(len(chunk)), own] = 0.0
        var[np.arange(len(chunk)), own] = 0.0
        energy.append((delta ** 2 - var).sum(axis=1))
    energy = np.concatenate(energy)
    strong = [eligible[i] for i in np.argsort(-energy)[:n]]
    random = sorted(np.random.default_rng(seed).choice(eligible, size=min(n, len(eligible)), replace=False).tolist())
    return {'strong': strong, 'random': random}, {'eligible': len(eligible), 'energy_quantiles': np.quantile(energy, [.5, .9, .99]).tolist()}


def evaluate(pred, real, var, own, exclude):
    alpha, best = optimal_scale(pred, real, var, own)
    return {'pds': pds(pred, real, exclude), 'mse_at_1': mse_ratio(pred, real, var, own),
            'alpha': alpha, 'mse_at_alpha': best, 'cosine': pooled_cosine(pred, real, var)}


def run(held_name, screens, n=300, priors=(5.0,)):
    names_all = axis()
    held = Screen.load(screens[held_name])
    sources = {c: Screen.load(s) for c, s in screens.items() if c != held_name}
    genes = np.flatnonzero(held.measured)
    gene_names = names_all[genes]
    index = {g: i for i, g in enumerate(gene_names)}
    panels, panel_stats = select_panels(held, genes, gene_names, sources, essential_library(), n=n)
    tss = tss_table()
    bins = neighbor_bins([SIGNATURES[c] for c in sources if c in SIGNATURES], tss)
    p_control = held.control_proportions(genes)
    models = {context: noise_model(screen, genes, prior_cells=priors[0]) for context, screen in sources.items()}
    report = {'held_out': held_name, 'sources': list(sources), 'genes': int(len(genes)), 'panel_stats': panel_stats,
              'neighbor_bins_lfc': bins.tolist(), 'results': {}}
    for kind, targets in panels.items():
        real, var = held.effects(targets, genes)
        own = np.array([index[t] for t in targets])
        exclude = np.zeros(len(genes), bool)
        exclude[own] = True
        halves, control = held.halves(targets, genes), held.control_halves(genes)
        results = {'replicate_halves': {'pds': pds(profile(halves[0]) - profile(control[0]), profile(halves[1]) - profile(control[1]), exclude)},
                   'zero': evaluate(np.zeros_like(real), real, var, own, exclude)}
        for prior in priors:
            lfcs, presents = [], []
            for context, screen in sources.items():
                lfc, present = source_lfc(screen, targets, genes, prior_cells=prior)
                lfcs.append(lfc)
                presents.append(present)
                results[f'src_{context}_p{prior:g}'] = evaluate(realize(p_control, lfc), real, var, own, exclude)
            mean, _ = combine(lfcs, presents)
            results[f'mean_p{prior:g}'] = evaluate(realize(p_control, mean), real, var, own, exclude)
            if len(sources) >= 2:
                agree, _ = combine(lfcs, presents, mode='agree')
                results[f'agree_p{prior:g}'] = evaluate(realize(p_control, agree), real, var, own, exclude)
            if prior == priors[0]:
                shrunk = [shrink_lfc(lfc, screen, targets, models[context]) for lfc, (context, screen) in zip(lfcs, sources.items())]
                for (context, _), lfc in zip(sources.items(), shrunk):
                    results[f'eb_src_{context}_p{prior:g}'] = evaluate(realize(p_control, lfc), real, var, own, exclude)
                eb_mean, _ = combine(shrunk, presents)
                results[f'eb_mean_p{prior:g}'] = evaluate(realize(p_control, eb_mean), real, var, own, exclude)
                if len(sources) >= 2:
                    eb_agree, _ = combine(shrunk, presents, mode='agree')
                    results[f'eb_agree_p{prior:g}'] = evaluate(realize(p_control, eb_agree), real, var, own, exclude)
                nb = neighbor_lfc(targets, gene_names, tss, bins)
                results['neighbor_only'] = evaluate(realize(p_control, nb), real, var, own, exclude)
                pairs = neighbor_pairs(targets, gene_names, tss, window=10000)
                without = mean.copy()
                without[pairs[:, 0], pairs[:, 1]] = 0.0
                results[f'mean_p{prior:g}_without_neighbors10kb'] = evaluate(realize(p_control, without), real, var, own, exclude)
        report['results'][kind] = results
    return report


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--held', default=None, help='one held-out context; default each in turn')
    p.add_argument('--screens', default=None, help='context=screen pairs, comma separated')
    p.add_argument('--priors', default='0.5,5,50')
    p.add_argument('--n', type=int, default=300)
    a = p.parse_args()
    screens = dict(pair.split('=') for pair in a.screens.split(',')) if a.screens else DEFAULT_SCREENS
    OUT.mkdir(parents=True, exist_ok=True)
    priors = tuple(float(x) for x in a.priors.split(','))
    for held in ([a.held] if a.held else list(screens)):
        started = time.time()
        report = run(held, screens, n=a.n, priors=priors)
        report.update(seconds=round(time.time() - started, 1), code=file_identity(__file__), screens=screens)
        atomic_json(OUT / f'loco_{held}.json', report)
        print(f'== held out {held} (sources {report["sources"]}), genes {report["genes"]}, eligible {report["panel_stats"]["eligible"]}, {report["seconds"]}s', flush=True)
        for kind, results in report['results'].items():
            print(f'-- {kind} panel')
            print(pd.DataFrame(results).T.round(4).to_string(), flush=True)
