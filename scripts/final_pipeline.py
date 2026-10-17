"""One-command build of a full entry from a released bundle (the 10-22 final phase, or a dry run).

    VCC_CHALLENGE_DIR=<bundle> python scripts/final_pipeline.py --run-dir <dir> --spread 0.31

Steps, each a subprocess so every stage leaves its own artifacts and can be rerun alone:
  1. identify each context's cell line (`identify_contexts.py`): DepMap ModelIDs for the essentiality
     amplitude, and a matched atlas screen (if the control profile correlates above --match-r) for a 2x
     source boost;
  2. production hybrid effects (`export_effects.py`, the reviewed cap3 config);
  3. per-cell head: production LFC blended with expression-aware multi-source log2 count fusion, sources SE-shrunk
     (`cell_blend_effects.py`), then control-PCA smoothing and L1-optimal rank-neutral sizes (`percell_finish.py`);
     `--pie 1` restores S7's PIE-directed signs (they cost -0.049 on the board, so off by default);
  4. pooled moment: production direction blended with re-expressed, SE-shrunk, expression-aware multi-source pooled-space
     fusion, control-PCA smoothing, Replogle GWPS mixed into the weakest rows, neighbour boost, agreement x essentiality
     amplitude, weak-target sharpening, spread matched to the production direction at `--spread` (`blend_bulk_abc.py`);
  5. cells (`build_from_effects.py`, 16 carriers, exempt 20) with the per-context bulk alpha calibrated on our own
     cells to B / claim = --claim-target (`ctx_alpha.py`, `measure_claim.py`), and `vcc prep`.
Nothing is submitted. Every choice is written to <run-dir>/pipeline.json. The recipe is S8c's (journal 10-08).
"""
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]
DATA = Path.home() / 'vcc-data'
PROD_CONFIG = DATA / 'submissions/20260929_cap_grade/config.json'
# Cell-line identity comes from DepMap (bulk RNA-seq; A/B/C matched at r 0.84-0.89). Control-profile
# correlation against our atlas cannot identify a line across platforms: K562 on 10x 3' vs K562 on Flex
# correlates at 0.48, below K562 vs HCT116 on the same platform (0.66). So a matched source is chosen by
# the DepMap line name; a stem-cell context (absent from DepMap) is recognised by its correlation with the
# VCC 2025 H1 controls, which share Arc's lab and Flex chemistry.
# A matched line's own screen, at its weight in the fusion (default weights: K562 1 + VIPerturb 1, Orion 2, KOLF 0.5; the
# essential-gene screens and Whitehead H1 are not in the default set). Held out, a same-line source from another lab lifted C
# +26% (VIPerturb K562 <- GWPS) to +57% (H1 <- Whitehead H1 at 4x), journal 10-01 / 10-07.
DEPMAP_LINE_SOURCES = {'K562': {'replogle_k562_gwps': 2, 'viperturb_k562': 2}, 'HCT116': {'orion_hct116': 4},
                       'HEKTE': {'orion_hek293t': 4}, 'HEK293T': {'orion_hek293t': 4}, 'HEK293': {'orion_hek293t': 4},
                       'RPE1': {'replogle_rpe1': 2}, 'HTERTRPE1': {'replogle_rpe1': 2}, 'HEPG2': {'nadig_hepg2': 2},
                       'JURKAT': {'nadig_jurkat': 2}, 'TELOHAEC': {'telohaec_schnitzler': 2}}
STEM_SOURCES = {'kolf2026': 1, 'whitehead_h1': 4, 'vcc2025_h1_full': 4}
# hTERT-immortalised healthy-tissue lines are one of the three types Arc says the six cover, and
# A/B/C are all cancer, so D/E/F probably contains one. These are the two such screens we hold.
HTERT_SOURCES = {'replogle_rpe1': 2, 'telohaec_schnitzler': 2}
H1_MATCH_R = 0.90


def run(cmd, log):
    print('$ ' + ' '.join(str(c) for c in cmd), flush=True)
    with open(log, 'a') as f:
        f.write('$ ' + ' '.join(str(c) for c in cmd) + '\n')
        f.flush()
        out = subprocess.run([str(c) for c in cmd], stdout=f, stderr=subprocess.STDOUT, cwd=REPO, env=os.environ.copy())
    if out.returncode:
        raise SystemExit(f'step failed ({out.returncode}): {cmd[1] if len(cmd) > 1 else cmd[0]}; see {log}')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run-dir', type=Path, required=True)
    p.add_argument('--spread', type=float, default=0.31, help='production-direction pooled alpha whose spread is matched')
    # G2 (10-12) = E1 with only the per-cell fusion share raised 0.5 -> 0.75: +0.00081 overall (nmae +0.0036,
    # pds +0.0007). Every best entry since (G4, CLAIM097-100) is built on the mu 0.75 head.
    p.add_argument('--mu', type=float, default=0.75)
    p.add_argument('--cell-se-shrink', type=float, default=2.0)
    p.add_argument('--cell-cpca', default='100,0.5,0.2', help='per-cell control-PCA k,retain,fraction ("" = off)')
    p.add_argument('--l1opt', type=int, default=1, help='L1-optimal rank-neutral per-cell fold changes (S5)')
    p.add_argument('--pie', type=int, default=0,
                   help="per-cell directions from PIE's context-wide response (S7: -0.049 on the board, off by default)")
    p.add_argument('--generic-p', type=float, default=0.65)
    p.add_argument('--lam', type=float, default=0.5)
    p.add_argument('--cis-boost', type=float, default=8.0)
    p.add_argument('--ess-kappa', type=float, default=2.0)
    p.add_argument('--se-shrink', type=float, default=1.5)
    p.add_argument('--pooled-cpca', default='100,0.3,0.2', help='pooled control-PCA k,retain,fraction ("" = off)')
    p.add_argument('--weak', default='0.8,0.5,300,1.0', help='weak-target sharpening share,cons,topk,nbr ("" = off)')
    p.add_argument('--weak-source-blend', type=float, default=0.0,
                   help='Replogle GWPS direction mixed into the weakest 80%% of pooled rows at this weight (S8, 0 = off)')
    p.add_argument('--expr-gamma', type=float, default=0.0,
                   help='expression-aware source fusion in both heads (S8b/S8c, 0 = off)')
    p.add_argument('--alpha0', type=float, default=1.28, help='starting per-context bulk alpha before calibration')
    # Board dose-response on one lever, everything else fixed (10-13..10-17): B/claim 0.92 -> 0.97 -> 0.99 -> 1.00 read
    # mse 0.33568 -> 0.34500 -> 0.34885 -> 0.34944 scaled, other members flat to 4 dp; concave, saturated at 1.00.
    p.add_argument('--claim-target', type=float, default=1.00, help='B / claim per context after calibration')
    p.add_argument('--calibration-rounds', type=int, default=1)
    p.add_argument('--carrier-exempt', type=int, default=20)
    # E1 (board 0.24213, +0.0073 over S6a): carriers made unequal so our jackknife reaches the reference cap
    # (claim/cap 0.86 -> 1.00, mse +0.0270 scaled), and L1-optimal sizes x1.15 (nmae +0.0140 scaled).
    p.add_argument('--carrier-spread', type=float, default=0.3)
    p.add_argument('--kappa', type=float, default=1.15)
    # G4 (10-13) is G2 with only the call budget changed: 4,000 beat 12,000 by +0.00256 overall (fid +0.0155,
    # reach +0.0045, jac -0.0071), and 2,000 / 800 then lost -0.0036 / -0.0158: concave with its peak at 4,000.
    p.add_argument('--calls', type=int, default=4000,
                   help='significant-call budget per target (board optimum 4,000; 2,000 and 12,000 both lose)')
    p.add_argument('--depmap-min-r', type=float, default=0.80, help='DepMap correlation needed to trust a line ID')
    p.add_argument('--base', choices=['bootstrap', 'nb'], default='bootstrap',
                   help="non-carrier cells: 'nb' (model-generated, default for the final) or 'bootstrap'")
    # Breadth, not the A/B/C-tuned subset: on the held-out gate, every available screen at flat
    # weight beat the production 8-screen set on mse in 15/15 contexts and pds in 14/15. For D/E/F,
    # whose lineages we will not know and cannot validate against, breadth is the hedge; a screen
    # contributes only where it covers a target, so adding one is never worse than leaving it out.
    p.add_argument('--extra-sources',
                   default='whitehead_h1:1,vcc2025_h1_full:2,telohaec_schnitzler:1,'
                           'replogle_rpe1:1,replogle_k562_essential:1,nadig_jurkat:1,nadig_hepg2:1',
                   help='source weights added for every context (both heads); a matched context overrides them')
    p.add_argument('--skip-build', action='store_true')
    a = p.parse_args()
    from vcc26 import challenge
    run_dir = a.run_dir.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    log = run_dir / 'pipeline.log'
    py = sys.executable
    contexts = ''.join(challenge.contexts())
    record = {'bundle': str(challenge.CHALLENGE), 'contexts': contexts, 'args': {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(a).items()}}

    run([py, 'scripts/identify_contexts.py', *contexts, '--out', run_dir / 'identify'], log)
    report = json.loads((run_dir / 'identify/contexts.json').read_text())['report']
    depmap, boosts, lines = [], [], []
    for c in contexts:
        top = (report.get(c, {}).get('depmap') or [{}])[0]
        if top.get('r', 0) >= a.depmap_min_r:
            depmap.append(f"{c}:{top['model']}")
            lines.append(f"{c}:{top.get('line', '')}")
            line = str(top.get('line', '')).upper().replace('-', '').replace(' ', '')
            for name, w in DEPMAP_LINE_SOURCES.get(line, {}).items():
                boosts.append((c, f'{name}:{w}'))
        h1 = [x for x in (report.get(c, {}).get('atlas') or []) if x.get('name') == 'vcc2025_h1']
        if h1 and h1[0].get('r', 0) >= H1_MATCH_R:
            boosts.extend((c, f'{name}:{w}') for name, w in STEM_SOURCES.items())
    record['identify'] = {c: {'depmap_top': (report.get(c, {}).get('depmap') or [None])[0],
                              'atlas_top': (report.get(c, {}).get('atlas') or [None])[0]} for c in contexts}
    record['depmap_ids'] = ','.join(depmap)
    record['depmap_lines'] = ','.join(lines)
    # The pooled builder applies one boost list to every context it is given, so contexts with a match
    # are built separately below; record which context matched what.
    record['matches'] = {c: [b for cc, b in boosts if cc == c] for c in contexts}

    run([py, 'scripts/export_effects.py', '--config', PROD_CONFIG, '--out', run_dir / 'effects'], log)
    cell_cmd = [py, 'scripts/cell_blend_effects.py', '--incumbent-dir', run_dir / 'effects', '--out-dir', run_dir / 'cell_raw',
                '--mu', a.mu, '--se-shrink', a.cell_se_shrink, '--expr-gamma', a.expr_gamma]
    extra = [x for x in a.extra_sources.split(',') if x]
    weights_for = {c: ','.join(extra + record['matches'][c]) for c in contexts}
    groups = {}
    for c in contexts:                      # contexts with the same weights share one run
        groups.setdefault(weights_for[c], []).append(c)
    for spec, members in groups.items():
        run(cell_cmd + ['--contexts', ''.join(members)] + (['--source-weight', spec] if spec else []), log)
    finish = [py, 'scripts/percell_finish.py', run_dir / 'cell_raw', run_dir / 'cell']
    if a.cell_cpca:
        k, r, f = a.cell_cpca.split(',')
        finish += ['--cpca-k', k, '--cpca-retain', r, '--cpca-fraction', f]
    else:
        finish += ['--cpca-k', 0]
    if a.l1opt:
        finish += ['--l1opt', '--kappa', a.kappa]
        if a.pie:
            # PIE's context-wide response sets the per-cell directions outside our top decile (S7, journal 10-07)
            run([py, 'scripts/pie_generic.py', run_dir / 'pie', '--lines', record['depmap_lines']], log)
            finish += ['--generic', run_dir / 'pie/generic.npz', '--generic-p', a.generic_p, '--own-top', 0.9]
    run(finish, log)
    bulk_cmd = [py, 'scripts/blend_bulk_abc.py', '--incumbent-dir', run_dir / 'effects', '--out-dir', run_dir / 'bulk',
                '--lam', a.lam, '--cis-boost', a.cis_boost, '--amp-beta', 0.5, '--amp-gamma', 1.0,
                '--ess-kappa', a.ess_kappa, '--match-incumbent-alpha', a.spread, '--reexpress', 'sens',
                '--se-shrink', a.se_shrink, '--expr-gamma', a.expr_gamma]
    if a.weak_source_blend > 0:
        bulk_cmd += ['--weak-source-blend', a.weak_source_blend, '--weak-source', 'replogle_k562_gwps']
    if a.pooled_cpca:
        k, r, f = a.pooled_cpca.split(',')
        bulk_cmd += ['--ctrl-pca-k', k, '--ctrl-pca-retain', r, '--ctrl-pca-fraction', f]
    if a.weak:
        s, cf, tk, rel = a.weak.split(',')
        bulk_cmd += ['--weak-share', s, '--weak-cons-factor', cf, '--weak-topk', tk, '--weak-nbr-rel', rel]
    if record['depmap_ids']:
        bulk_cmd += ['--depmap-ids', record['depmap_ids']]
    for spec, members in groups.items():
        run(bulk_cmd + ['--contexts', ''.join(members)] + (['--source-weight', spec] if spec else []), log)
    (run_dir / 'pipeline.json').write_text(json.dumps(record, indent=1))
    if a.skip_build:
        print(f'effects ready in {run_dir}; build skipped', flush=True)
        return
    # Per-context pooled spread: build, measure B / claim on our own cells, rescale, rebuild (mse is linear in the
    # amplitude only while B <= claim; S4/S5 were calibrated to 0.92 this way).
    alpha = {c: a.alpha0 for c in contexts}
    record['alpha_rounds'] = []
    for rnd in range(a.calibration_rounds + 1):
        spec = ','.join(f'{c}:{alpha[c]:.4f}' for c in contexts)
        run([py, 'scripts/ctx_alpha.py', run_dir / 'bulk', run_dir / 'bulk_alpha', spec], log)
        pred = run_dir / 'prediction.h5ad'
        if pred.exists():
            pred.unlink()
        run([py, 'scripts/build_from_effects.py', run_dir / 'cell', pred, '--engine', 'emit',
             '--workers', 3, '--calls', a.calls, '--push', 0.6, '--grade', 0.9, '--carriers', 16,
             '--carrier-exempt', a.carrier_exempt, '--carrier-spread', a.carrier_spread,
             '--bulk-effects-dir', run_dir / 'bulk_alpha', '--bulk-alpha', 1.0,
             '--base', a.base], log)
        claim_json = run_dir / f'claim_round{rnd}.json'
        for parts in run_dir.glob('parts-*'):    # this round's per-context parts (~15 GB): the h5ad holds the cells
            for f in parts.iterdir():
                f.unlink()
            parts.rmdir()
        run([py, 'scripts/measure_claim.py', pred, claim_json, '--alpha', spec, '--target', a.claim_target], log)
        claim = json.loads(claim_json.read_text())
        record['alpha_rounds'].append({'alpha': dict(alpha), 'B_over_claim': {c: claim[c]['B_over_claim'] for c in contexts}})
        (run_dir / 'pipeline.json').write_text(json.dumps(record, indent=1))
        if rnd < a.calibration_rounds:
            alpha = {c: claim[c]['alpha_next'] for c in contexts}
    genes = run_dir / 'genes_headerless.csv'
    genes.write_text('\n'.join(challenge.axis()) + '\n')
    run(['vcc', 'prep', run_dir / 'prediction.h5ad', '-g', genes, '--perts', challenge.CHALLENGE / 'pert_counts.csv',
         '-o', run_dir / 'submission.vcc'], log)
    print(f'wrote {run_dir / "submission.vcc"}', flush=True)


if __name__ == '__main__':
    main()
