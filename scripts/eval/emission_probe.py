"""Score emission designs against one fixture, holding the predicted effects fixed.

Every arm here sees the same per-target log2 effects, so the differences are
entirely in how those effects are turned into cells. That isolates a channel the
campaign so far has not used: the four Wilcoxon members read the rank position of
each gene's per-cell values, which the emitter sets independently of the profile.

Arms are `tag=key:value,...` specifications:
  mode    sampled (the production gamma-Poisson generator) or emit
  alpha   global multiplier on the predicted log2 effects
  calls   emit only -- size of the significant set, or `auto` for a
          magnitude-scaled budget, or 0 to call nothing
  push    emit only -- mean-preserving bulk tilt applied to the call set
  pool    which control cells the emitted cells are drawn from: `visible`, or
          `scoring` to draw from the pool the rank test ranks against

`pool:scoring` is an optimistic diagnostic that exposes the fixture's evaluation
controls to prediction. The platform appends held-out reference controls; the
upload contract alone does not establish that these are identical to the released
model inputs. Use `pool:visible` for promotion checks unless reference/input
identity has been independently established for the intended evaluation.
"""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import argparse
import gc
import json
import time

import anndata as ad
import numpy as np
import scipy.sparse as sp

from vcc26.emit import Emitter, stochastic_mean_cells
from vcc26.engine.gpu import GPUGenerator
from vcc26.engine.generate import assemble_prediction
from vcc26.evalx.campaign import bridge_controls, de_diagnostics
from vcc26.evalx.tierA import build_bundle, run_pred, scale_scores
from vcc26.provenance import atomic_json, cache_valid, complete, digest, file_identity, stable_seed

DATA = DATA_ROOT
MODES = {'sampled', 'emit', 'mean_sr', 'mean_sr_exact'}


def parse_arm(text):
    tag, _, rest = text.partition('=')
    arm = {'tag': tag, 'mode': 'emit', 'alpha': 1.0, 'calls': 0, 'push': 0.6, 'tail': 0.05,
           'depth': 20000.0, 'seed': 0, 'pool': 'visible', 'topk': 0, 'matchdepth': 0, 'grade': 0.0,
           'bulkalpha': -1.0, 'carriers': 0, 'nbbase': 0, 'cexempt': 0, 'cclamp': 0}
    for item in filter(None, rest.split(',')):
        key, _, value = item.partition(':')
        if key not in arm:
            raise ValueError(f'unknown arm key {key!r}')
        arm[key] = value if key in ('mode', 'pool') or value == 'auto' else float(value)
    if arm['mode'] not in MODES:
        raise ValueError(f'unknown mode {arm["mode"]!r}; choose from {sorted(MODES)}')
    return arm


def call_budget(lfc_row, spec, energy_reference):
    """How many genes to call for one target.

    Over-calling costs the fidelity member a diluted precision; under-calling
    costs it a coverage factor outright, so `auto` deliberately sits above the
    reference's median budget and scales with the target's predicted response.
    """
    if spec == 'auto':
        scale = np.linalg.norm(lfc_row) / max(energy_reference, 1e-9)
        return int(np.clip(round(150.0 * scale ** 2), 20, 3000))
    return int(spec)


def build_arm(arm, controls, targets, lfc_all, genes, tested, energy_reference,
              call_lfc_all=None, bulk_lfc_all=None):
    if arm['mode'] == 'sampled':
        engine = GPUGenerator(controls)
    else:
        # `matchdepth` gives each emitted cell the library size of the control cell it was drawn
        # from. Measured on context A, the real controls have library-size CV 0.459 while a
        # constant depth emits CV 0.030 -- 15x too uniform. Gene totals are unaffected, but
        # pseudobulk weights cells BY their totals and the rank test reads per-cell normalised
        # values, so the expression members may be reading a distorted profile.
        base = 'nb' if int(arm['nbbase']) else 'bootstrap'
        engine = Emitter.from_counts(controls, depth=arm['depth'], tail=arm['tail'],
                                     push=arm['push'], match_depth=bool(arm['matchdepth']),
                                     grade=float(arm['grade']),
                                     base=base)
    blocks, diagnostics = {}, []
    started = time.time()
    for i, target in enumerate(targets):
        lfc = lfc_all[i] * arm['alpha']
        call_lfc = lfc if call_lfc_all is None else call_lfc_all[i] * arm['alpha']
        rng = np.random.default_rng(stable_seed(int(arm['seed']), 'probe', target))
        if arm['mode'] == 'sampled':
            blocks[target] = engine.generate(lfc, rng=rng)
            n = 0
            carrier = {}
        elif arm['mode'] in {'mean_sr', 'mean_sr_exact'}:
            blocks[target] = stochastic_mean_cells(
                engine.proportions, lfc, n_cells=400, depth=arm['depth'], rng=rng,
                exact=arm['mode'] == 'mean_sr_exact')
            n = 0
            carrier = {}
        else:
            n = min(len(genes), call_budget(lfc_all[i] if call_lfc_all is None else call_lfc_all[i], arm['calls'], energy_reference))
            calls = None
            if n:
                ranked = np.where(tested, np.abs(call_lfc), 0.0)
                chosen = np.argpartition(-ranked, n - 1)[:n]
                chosen = chosen[ranked[chosen] > 0]
                calls = np.zeros(len(genes))
                # Carry the MAGNITUDE, not just the sign: `grade` reads |calls| to order the
                # emitted p-values, and sign() alone would throw that ordering away here.
                calls[chosen] = call_lfc[chosen]
            # `topk` sparsifies the PROFILE only. pds reads the emitted mean, and on held-out
            # contexts cosine discrimination sharpens sharply when the many near-zero, pure-noise
            # genes are dropped (hek293t<-hct116 0.6425 -> 0.7262 at k=100; k562<-hct116 0.7229 ->
            # 0.8245 at k=50; replicated cross-platform, with an interior optimum near 50-100).
            # The call vector is built ABOVE from the unsparsified ranking and is left at its full
            # budget, because `bulk_tilt` acts on sign(calls) after `match_mean` sets the profile:
            # a gene with lfc = 0 can still be tilted into significance (measured 148 of 150).
            # Sparsifying both together would collapse coverage of the reference set, and
            # `fid = k/max(n_pred, n_real)` punishes that catastrophically.
            profile_lfc = lfc
            k_keep = int(arm['topk'])
            if k_keep:
                profile_lfc = np.zeros_like(lfc)
                strong = np.argpartition(-np.abs(lfc), min(k_keep, lfc.size - 1))[:k_keep]
                profile_lfc[strong] = lfc[strong]
            if int(arm['carriers']) and arm['bulkalpha'] >= 0:
                # Dual-moment emission: the per-cell mean (Wilcoxon members) keeps `alpha`,
                # the group sum (pds, mse) is set separately at `bulkalpha` by carrier cells.
                requested_bulk = lfc_all[i] if bulk_lfc_all is None else bulk_lfc_all[i]
                blocks[target] = engine.generate(profile_lfc, calls, rng=rng,
                                                 bulk_lfc=requested_bulk * arm['bulkalpha'],
                                                 carriers=int(arm['carriers']),
                                                 carrier_exempt=int(arm['cexempt']),
                                                 carrier_clamp=bool(int(arm['cclamp'])))
                carrier = dict(engine.last_carrier)
            else:
                blocks[target] = engine.generate(profile_lfc, calls, rng=rng)
                carrier = {}
        diagnostics.append({'target': target, 'calls': int(n), 'entries': int(blocks[target].nnz), **carrier})
        if (i + 1) % 25 == 0:
            print(f'  [{arm["tag"]}] {i + 1}/{len(targets)} targets, {time.time() - started:.0f}s', flush=True)
    return blocks, diagnostics


def run(arm, fixture, work, effects, scorer=None):
    fixture, work = Path(fixture), Path(work)
    scorer = Path(scorer) if scorer else work / 'scorer'
    manifest = json.loads((fixture / 'manifest.json').read_text())
    targets = manifest['targets']
    identity = {'arm': arm, 'fixture': file_identity(fixture / 'complete.json'),
                'effects': file_identity(effects),
                'code': {p: file_identity(Path(__file__).resolve().parents[2] / p)['sha256']
                         for p in ['src/vcc26/emit.py', 'scripts/eval/emission_probe.py']}}
    out = work / 'arms' / f'{arm["tag"]}-{digest(identity)[:12]}'
    out.mkdir(parents=True, exist_ok=True)
    if cache_valid(out / 'complete.json', identity):
        record = json.loads((out / 'result.json').read_text())
        print(f'CACHED {arm["tag"]} overall {record["overall"]:+.5f}', flush=True)
        return record
    started = time.time()
    with np.load(effects) as f:
        if list(f['targets'].astype(str)) != list(targets):
            raise ValueError('Effects targets differ from the fixture panel')
        genes, lfc_all = f['genes'].astype(str), f['lfc'].astype(np.float64)
        call_lfc_all = f['call_lfc'].astype(np.float64) if 'call_lfc' in f else None
        bulk_lfc_all = f['bulk_lfc'].astype(np.float64) if 'bulk_lfc' in f else None
        if call_lfc_all is not None and (call_lfc_all.shape != lfc_all.shape or not np.isfinite(call_lfc_all).all()):
            raise ValueError('Invalid independently supplied call effects')
        if bulk_lfc_all is not None and (bulk_lfc_all.shape != lfc_all.shape or not np.isfinite(bulk_lfc_all).all()):
            raise ValueError('Invalid independently supplied bulk effects')
    visible = ad.read_h5ad(fixture / 'visible.h5ad')
    if list(visible.var_names) != list(genes):
        raise ValueError('Effects gene axis differs from the fixture axis')
    if arm['pool'] == 'scoring':
        reference = ad.read_h5ad(fixture / 'evaluation.h5ad', backed='r')
        mask = reference.obs.target_gene.astype(str).to_numpy() == 'non-targeting'
        controls = sp.csr_matrix(reference[mask].to_memory().X, dtype=np.int32)
        reference.file.close()
    else:
        controls = sp.csr_matrix(visible.X, dtype=np.int32)
    totals = np.asarray(controls.sum(axis=1)).ravel().astype(np.float64)
    tested = np.asarray(controls.multiply(1e6 / totals[:, None]).mean(axis=0)).ravel() > 5.0
    energy_reference = float(np.median(np.linalg.norm(lfc_all if call_lfc_all is None else call_lfc_all, axis=1)))
    del visible
    gc.collect()
    blocks, diagnostics = build_arm(arm, controls, targets, lfc_all, genes, tested,
                                    energy_reference, call_lfc_all=call_lfc_all,
                                    bulk_lfc_all=bulk_lfc_all)
    prediction = assemble_prediction(blocks, genes, context=manifest['context'])
    prediction.obs_names = [f'probe_{arm["tag"]}_{i}' for i in range(len(prediction))]
    prediction.write_h5ad(out / 'prediction.h5ad')
    del blocks, prediction, controls
    gc.collect()
    bundle = build_bundle(fixture / 'evaluation.h5ad', scorer, cache_real=scorer / 'real_cache')
    bridge_controls(out / 'prediction.h5ad', fixture / 'evaluation.h5ad', out / 'scoring.h5ad')
    run_dir = run_pred(out / 'scoring.h5ad', fixture / 'evaluation.h5ad', out / 'score',
                       cache_real=scorer / 'real_cache', write_degenes=True)
    record = {'arm': arm, **scale_scores(run_dir, bundle, out / 'scaled.csv'), **de_diagnostics(run_dir),
              'median_calls': float(np.median([d['calls'] for d in diagnostics])),
              'median_entries': float(np.median([d['entries'] for d in diagnostics])),
              'carrier_max_bulk_l1': float(max([d.get('bulk_l1', 0.0) for d in diagnostics])),
              'carrier_median_fraction': float(np.median([d.get('carrier_fraction', 0.0) for d in diagnostics])),
              'seconds': round(time.time() - started, 1)}
    atomic_json(out / 'result.json', record)
    (out / 'scoring.h5ad').unlink(missing_ok=True)
    complete(out / 'complete.json', identity, [out / 'result.json', out / 'scaled.csv'])
    print('RESULT ' + json.dumps({k: (round(v, 5) if isinstance(v, float) else v)
                                  for k, v in record.items() if k != 'arm'}), flush=True)
    return record


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('arms', nargs='+')
    p.add_argument('--fixture', default=str(DATA / 'campaign/20260909/fixtures/H1-8b792aeda4504351'))
    p.add_argument('--effects', default=str(DATA / 'campaign/20260911/confirmation/H1/confident_cpu-6994b709decc/effects.npz'))
    p.add_argument('--work', default=str(DATA / 'campaign/20260912/emission_probe'))
    p.add_argument('--scorer', default=str(DATA / 'campaign/20260909/evaluation/H1-8b792aeda4504351-ab4712ba919c'))
    a = p.parse_args()
    records = []
    for text in a.arms:
        records.append(run(parse_arm(text), a.fixture, a.work, a.effects, a.scorer))
        atomic_json(Path(a.work) / 'summary.json', records)
    print()
    header = f'{"arm":24s} {"overall":>8s} {"pds":>7s} {"mse":>7s} {"nmae":>7s} {"fid":>7s} {"reach":>7s} {"jac":>7s} {"n_pred":>7s} {"n_real":>7s}'
    print(header)
    for r in records:
        print(f'{r["arm"]["tag"]:24s} {r["overall"]:+8.4f} {r["pds"]:+7.4f} {r["mse"]:+7.4f} {r["nmae"]:+7.4f} '
              f'{r["fid"]:+7.4f} {r["reach"]:+7.4f} {r["jac"]:+7.4f} {r["median_pred_n_sig"]:7.0f} {r["median_real_n_sig"]:7.0f}')
