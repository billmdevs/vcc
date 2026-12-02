"""One-command build of a full entry from a released bundle (the 10-22 final phase, or a dry run).

    VCC_CHALLENGE_DIR=<bundle> python scripts/pipeline/final_pipeline.py --run-dir <dir> --spread 0.31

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
from vcc26.paths import DATA_ROOT
import sys as _sys, pathlib as _pl; _sys.path[:0] = [str(d) for d in _pl.Path(__file__).resolve().parents[1].iterdir() if d.is_dir()]  # every scripts/<group> importable
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys

REPO = Path(__file__).resolve().parents[2]
DATA = DATA_ROOT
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
# Shared response (DE head only): a context's own cell line's mean response when we hold a screen of that line
# (same-line other-lab estimates were the best non-oracle form: H1 +0.015..0.018, Nadig-Jurkat +0.015 held out), the
# epithelial mean for an unmatched carcinoma (held-out HepG2 +0.010..0.013; board B/C on 10-18/10-19), and nothing for
# an unmatched non-carcinoma -- a mismatched generic is what cost S7 0.049, so the blind default is none.
SR_LINE_GENERIC = {'JURKAT': 'nadig_jurkat', 'K562': 'family=K562', 'HCT116': 'family=HCT116',
                   'HEK293T': 'family=HEK293T', 'HEK293': 'family=HEK293T', 'HEKTE': 'family=HEK293T',
                   'RPE1': 'family=RPE1', 'HTERTRPE1': 'family=RPE1', 'HEPG2': 'family=HEPG2',
                   'TELOHAEC': 'family=TELOHAEC'}
DEPMAP_MODELS = DATA / 'raw/depmap/Model.csv'
# The 10-20 recipe (board-tested pieces marked in the journal): BREADTH sources + lever, v3 entry model into u and v5
# at the end (pooled); joint-evidence l1opt, lineage-matched shared response, calls by |call_lfc| x CPM^0.35 ordered
# by joint public evidence (DE head).
RECIPES = {'r20b': dict(weak_ctrl_deflate_k=30, entry_model_w=0.3, entry_model_v5=False, entry_model_end_w=0.3,
                        entry_model_end_v5=True, entry_model_end_v7=False, shared_response=1, jz_l1opt=1,
                        call_cpm_alpha=0.35, call_priority='joint-z')}
# 10-21: r21a = r20b with the END model v7 (v5 + DepMap co-dependency) in place of v5 -- board 0.28406, +0.00066
# (pds -0.0061, mse +0.0097; an explicit override of two failed screen bars, confirmed on the board).
RECIPES['r21a'] = dict(RECIPES['r20b'], entry_model_end_v5=False, entry_model_end_v7=True)
# Board recipes name their generator explicitly so they reproduce what was scored (all used bootstrap base cells).
RECIPES['r20b']['base'] = 'bootstrap'
RECIPES['r21a']['base'] = 'bootstrap'
# Generator NB ('nb': base cells drawn from a per-gene gamma-Poisson fitted to the controls, no released count copied) --
# the more defensible reading of "control cells are model inputs only", NOT organizer-confirmed. This was the final
# default 10-21 17:13-20:50 under the name 'final'; board-scored as r21b (0.28291, -0.00115 vs r21a).
RECIPES['final_nb'] = dict(RECIPES['r21a'], base='nb')
# FALLBACK (Bill 10-21): NB drawn at per-cell library sizes from a fitted log-normal, then each cell put on the common
# depth as bootstrap does. 'nb' draws every base cell at 20,000 counts, which gives too few zeros where the controls'
# depths vary (HepG2 fixture, median 12k, CV 0.59: ~2,500 spurious DE genes per zero-effect group). Validated: HepG2
# 0.190/0.182/0.184 vs NB 0.125/0.122/0.121, H1 0.193/0.193 vs 0.190/0.189, A/B/C B/claim identical to r21a;
# JOURNAL 10-21 19:20, `scripts/pipeline/nb_diagnosis.py`.
RECIPES['final_nblib'] = dict(RECIPES['r21a'], base='nb_lib')
# DC2 per-cell sizes: l1opt's sign confidence from a model trained leak-free on public screens' finished production
# heads, isotonic-calibrated (passed its pre-registered bar on H1/HepG2 fixtures, Jurkat agreeing; JOURNAL 10-21
# 19:47). Changes per-cell sizes only (signs, calls, order unchanged).
RECIPES['final_nb_dc2'] = dict(RECIPES['final_nb'], dc2=1)
# f22a, the first final entry (Bill, 10-21: "Make final_nblib_dc2 (r21a + nb_lib generator + DC2 sizes) the final
# default"; entry U5DtKdVoA8Hvaf9I0opT, 10-22 04:27 UTC). The default until 10-22, now the FALLBACK.
# There is deliberately no recipe called 'final' any more: a stale `--recipe final` fails instead of building NB.
RECIPES['final_nblib_dc2'] = dict(RECIPES['final_nblib'], dc2=1)
# 10-22: final_nblib_dc2 + the DH1 dead-head fallback (passed: H1 +0.0726, HepG2 +0.0700, Jurkat +0.0644 with 20% of
# targets simulated silent; on D/E/F it fills ANG and DPY30 only), + the LG1 lineage generic for unmatched lines
# (`--sr-unmatched`): blood families for D (passed: Jurkat-20 +0.0101, Jurkat-32 +0.0277, K562 check +0.0195), the
# epithelial generic for E/F (HepG2 +0.0447, RPE1 +0.0356, HEK293T -0.0582 -> failed its no-harm condition; the loss is
# an fid-anchor artifact of that view, board-span diagnostic +0.0108; Bill overrode it). JOURNAL 10-22 06:45 / 07:10.
RECIPES['final_dh'] = dict(RECIPES['final_nblib_dc2'], dead_fallback=1)
RECIPES['final_dh_lg'] = dict(RECIPES['final_dh'], sr_unmatched='both')
RECIPES['final_dh_lga'] = dict(RECIPES['final_dh'], sr_unmatched='adherent')
RECIPES['final_dh_lgb'] = dict(RECIPES['final_dh'], sr_unmatched='blood')
# 10-22 evening candidate (NOT the default): f22b + VM1, the v7 END model mixed into the DE head at 0.3 (fixtures:
# HepG2 +0.0203, Jurkat +0.0188, H1 -0.0008; JOURNAL 15:55); pending the VM1 x LG1 combination test.
RECIPES['final_dh_lg_vm'] = dict(RECIPES['final_dh_lg'], cell_model_w=0.3)
# The same with the model mix restricted to the head's support (VM1m; JOURNAL 10-22 17:37: helps the unmatched fixtures
# +0.003, costs H1 -0.004 -- failed its rule on H1; built at Bill's request to stand next to the unmasked candidate).
RECIPES['final_dh_lg_vmm'] = dict(RECIPES['final_dh_lg_vm'], cell_model_mask=1)
# f23b candidate (10-23, Bill): f23a with DC2 reverted to r20b's board-tested jz-l1opt sizes (the 10-23 board audit
# drops post-hoc GBDT / isotonic recalibration), l1opt's |c| decile edges taken over genes at control CPM >= 0.5:
# unmasked VM1 makes the head ~dense, which would lower the edges ~4x (+1.6 deciles, sizes +2% vs the masked twin;
# JOURNAL 10-23 14:32). DH1, LG1 and VM1 as f23a; pooled channel byte-identical.
RECIPES['final_dh_lg_vm_jz'] = dict(RECIPES['final_dh_lg_vm'], dc2=0, l1opt_edge_cpm=0.5)
# THE FINAL DEFAULT = f22b, the counted final entry (entry Yjp6E2FQY60W4HQJLgoh, published FINAL 10-22 14:40 UTC). Bill,
# 10-22: "make final_dh_lg the pipeline default, keeping final_nblib_dc2 as the fallback". f22b itself reused f22a's
# trained entry models (`--entry-model-dir/--entry-model-end-dir`); its exact rebuild is `scripts/pipeline/build_candidate.sh`
# (checkpoint data/checkpoints/20261022_final_dh_lg).
DEFAULT_RECIPE = 'final_dh_lg'
FALLBACK_RECIPE = 'final_nblib_dc2'


# LG1 (10-22): a lineage generic for an UNMATCHED line that is not a carcinoma -- the blood families' mean for a myeloid
# or lymphoid line, the epithelial (adherent families') mean otherwise -- at the epithelial strength. Off unless
# `--sr-unmatched` names it; each half only after its own held-out bar (JOURNAL 10-22 LG1).
BLOOD_LINEAGES = ('Myeloid', 'Lymphoid')
BLOOD_GENERIC = 'families=K562+TCELL+JURKAT'


def shared_response_plan(record, contexts, same_line, epithelial, unmatched=''):
    """ctx:generic:strength for `build_shared_response_head.py --plan`, from the identified lines."""
    import csv
    lineage, tissue_of, blood_of = {}, {}, {}
    if DEPMAP_MODELS.exists():
        with open(DEPMAP_MODELS) as f:
            for r in csv.DictReader(f):
                lineage[r['ModelID']] = r.get('OncotreePrimaryDisease') or ''
                tissue_of[r['ModelID']] = r.get('OncotreeLineage') or ''
                # blood by lineage, or by collection site where DepMap has no lineage (e.g. ABMT0009: none, endplate)
                blood_of[r['ModelID']] = (tissue_of[r['ModelID']] in BLOOD_LINEAGES
                                          or (r.get('SampleCollectionSite') or '') == 'haematopoietic_and_lymphoid_tissue')
    if unmatched not in ('', 'adherent', 'blood', 'both'):
        raise ValueError(f'unknown --sr-unmatched {unmatched!r}')
    plan, why = [], {}
    for c in contexts:
        top = record['identify'][c]['depmap_top'] or {}
        trusted = top.get('r', 0) >= record['args']['depmap_min_r']
        line = str(top.get('line', '')).upper().replace('-', '').replace(' ', '') if trusted else ''
        disease = lineage.get(top.get('model', ''), '') if trusted else ''
        tissue = tissue_of.get(top.get('model', ''), '') if trusted else ''
        blood = blood_of.get(top.get('model', ''), False) if trusted else False
        if line in SR_LINE_GENERIC:
            generic, strength, reason = SR_LINE_GENERIC[line], same_line, f'same line ({line})'
        elif record['matches'].get(c) and any(m.split(':')[0] in STEM_SOURCES for m in record['matches'][c]):
            generic, strength, reason = 'family=H1', same_line, 'stem (H1 controls)'
        elif 'carcinoma' in disease.lower():
            generic, strength, reason = 'epithelial', epithelial, f'carcinoma ({disease})'
        elif unmatched in ('blood', 'both') and blood:
            generic, strength, reason = BLOOD_GENERIC, epithelial, f'unmatched blood line ({tissue}: {disease}; LG1)'
        elif unmatched in ('adherent', 'both') and trusted and top.get('model') in lineage and not blood:
            generic, strength, reason = 'epithelial', epithelial, \
                f'unmatched non-blood line ({tissue or "no lineage"}: {disease}; LG1)'
        else:
            generic, strength, reason = 'none', 0.0, f'unmatched, not a carcinoma ({disease or "no DepMap ID"})'
        plan.append(f'{c}:{generic}:{strength}')
        why[c] = {'generic': generic, 'strength': strength, 'reason': reason}
    return ','.join(plan), why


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
    p.add_argument('--clean-kolf-axes', default='',
                   help='axes npz (key V) projected out of kolf2026 in the pooled head only ("" = off)')
    p.add_argument('--weak-ctrl-deflate-k', type=int, default=0,
                   help='push the weakest 80%% of pooled rows off the top-k control-cell PCs (0 = off)')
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
    p.add_argument('--base', choices=['bootstrap', 'nb', 'nb_lib'], default='bootstrap',
                   help="non-carrier cells: 'nb' (model-generated, default for the final) or 'bootstrap'")
    # Breadth, not the A/B/C-tuned subset: on the held-out gate, every available screen at flat
    # weight beat the production 8-screen set on mse in 15/15 contexts and pds in 14/15. For D/E/F,
    # whose lineages we will not know and cannot validate against, breadth is the hedge; a screen
    # contributes only where it covers a target, so adding one is never worse than leaving it out.
    p.add_argument('--extra-sources',
                   default='whitehead_h1:1,vcc2025_h1_full:2,telohaec_schnitzler:1,'
                           'replogle_rpe1:1,replogle_k562_essential:1,nadig_jurkat:1,nadig_hepg2:1',
                   help='source weights added for every context (both heads); a matched context overrides them')
    p.add_argument('--entry-model-w', type=float, default=0.0,
                   help='if > 0, mix the v3 entry model (`entry_model_abc.py`) into the pooled direction at this weight')
    p.add_argument('--entry-model-seeds', default='0,1,2')
    p.add_argument('--entry-model-v5', action='store_true', help='the v5 entry model (context- and noise-aware)')
    p.add_argument('--entry-model-end-w', type=float, default=0.0,
                   help='if > 0, mix the entry model into the FINAL pooled rows (after the weak transform), norms kept')
    p.add_argument('--entry-model-dir', type=Path, default=None,
                   help='use these precomputed `entry_model_abc.py` predictions instead of training (the u mix)')
    p.add_argument('--entry-model-end-dir', type=Path, default=None,
                   help='precomputed predictions for the END mix when they differ from the u mix (e.g. v3 into u, v5 at the end)')
    p.add_argument('--entry-model-end-v5', action='store_true',
                   help='the END mix uses the v5 model (trained here unless --entry-model-end-dir) while u uses v3')
    p.add_argument('--entry-model-end-v7', action='store_true',
                   help='the END mix uses v7 = v5 + DepMap co-dependency (trained here unless --entry-model-end-dir); '
                        'board 10-21 (r21a): +0.00066 over v5')
    p.add_argument('--shared-response', type=int, default=0,
                   help='add each context\'s shared response to the DE head (lineage-matched; `shared_response_plan`)')
    p.add_argument('--sr-same-line', type=float, default=0.5, help='shared-response strength for a same-line generic')
    p.add_argument('--sr-epithelial', type=float, default=0.4, help='shared-response strength for the epithelial generic')
    p.add_argument('--sr-unmatched', choices=['', 'adherent', 'blood', 'both'], default='',
                   help='LG1 (10-22): lineage generic for unmatched non-carcinoma lines (blood families for a '
                        'myeloid/lymphoid line, epithelial otherwise) at --sr-epithelial; \'\' = shipped (none)')
    p.add_argument('--sr-plan', default='',
                   help='10-31: explicit build_shared_response_head --plan (fixture bundles); default: the identified plan')
    p.add_argument('--l1opt-edge-cpm', type=float, default=0.0,
                   help="l1opt's |c| decile edges over genes with control CPM >= this only (0 = every non-zero entry, as "
                        "every board-tested head); for the unmasked VM1 head without DC2 (journal 10-23 14:32)")
    p.add_argument('--jz-l1opt', type=int, default=0,
                   help='condition l1opt on joint public evidence (`abc_call_consensus.py --joint-z`, H1 nmae -0.0073)')
    p.add_argument('--model-cov-ramp-k', type=int, default=0,
                   help='CX2 (10-22): pooled entry-model mix weights scaled per target by clip((ncov - 1) / k, 0, 1) '
                        '(screen: k 3 passed); 0 = shipped')
    p.add_argument('--cell-model-mask', type=int, default=0,
                   help='DE-head model mix mask: 1 = VM1m (head support only), 2 = VM1c (support plus tested genes)')
    p.add_argument('--cell-fill-tested', type=int, default=0,
                   help='FB1 (10-22): the cell blend keeps the fused sources on tested genes where the incumbent is 0')
    p.add_argument('--dc3a-map', type=Path, default=None,
                   help="DC3a (10-22): isotonic map (`dc3_recalibrate.py fit-production`) applied to DC2's P before sizing")
    p.add_argument('--cell-model-w', type=float, default=0.0,
                   help='VM1 (10-22): mix the END entry model (v7) into the DE head at this weight (fixtures 0.3); '
                        '0 = shipped')
    p.add_argument('--dead-fallback', type=int, default=0,
                   help='1: cell blend gives incumbent-silent targets their fused direction (DH1, 10-22); 0 = shipped')
    p.add_argument('--dc2', type=int, default=0,
                   help='1: replace the per-cell sizes by DC2 (dc2_production_confidence.py final-sizes) after the '
                        'shared response; signs, calls and order unchanged')
    p.add_argument('--call-cpm-alpha', type=float, default=0.0,
                   help='choose and order DE calls by |call_lfc| x CPM^alpha (H1 0.35: +0.0048)')
    p.add_argument('--call-priority', choices=['', 'joint-z'], default='',
                   help='order each call set by joint public evidence for its sign first (H1 with CPM^0.35: +0.0094)')
    # Board 10-20: r20a (the pooled half) +0.01003, r20b (+ the DE half) +0.00299 more = 0.28340, both halves confirmed.
    # Board 10-21: r21a (v7 at the end in place of v5) +0.00066 = 0.28406.
    p.add_argument('--recipe', choices=['', *RECIPES], default=DEFAULT_RECIPE,
                   help="a bundle of the options above; it OVERRIDES them (pass --recipe '' to set them individually; "
                        "recorded in pipeline.json). Default 'final_dh_lg' = f22b, the counted final entry: "
                        "'final_nblib_dc2' + the dead-head fill + lineage shared responses for unmatched lines (Bill, "
                        "10-22); fallback 'final_nblib_dc2' (= f22a: r21a's model, board 0.28406, with the nb_lib "
                        "generator and DC2 per-cell sizes); also 'final_nblib'; scored baselines 'r21a' / 'r20b' "
                        "(bootstrap, reproduce the board entries) and 'final_nb' (= r21b)")
    p.add_argument('--skip-build', action='store_true')
    a = p.parse_args()
    for k, v in RECIPES.get(a.recipe, {}).items():
        setattr(a, k, v)
    from vcc26 import challenge
    # The atlas, the corpus and every source screen are stored on the A/B/C gene axis, and `load_source` only checks the
    # gene COUNT: a final bundle with the same genes in another order would pass and silently misalign every gene. Stop
    # loudly unless the bundle's gene_names.csv is the reference axis name for name.
    import csv
    with open(DATA / 'challenge2026/gene_names.csv') as fh:
        ref_axis = [row['gene_name'] for row in csv.DictReader(fh)]
    bundle_axis = [str(g) for g in challenge.axis()]
    if bundle_axis != ref_axis:
        shared = len(set(bundle_axis) & set(ref_axis))
        raise SystemExit(f'gene axis mismatch: bundle {challenge.CHALLENGE} has {len(bundle_axis)} genes, the reference '
                         f'axis {len(ref_axis)} ({shared} shared; same order: {bundle_axis == ref_axis}). The atlas and '
                         f'corpus are pinned to the reference axis -- remap before running.')
    run_dir = a.run_dir.resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    log = run_dir / 'pipeline.log'
    py = sys.executable
    contexts = ''.join(challenge.contexts())
    record = {'bundle': str(challenge.CHALLENGE), 'contexts': contexts, 'args': {k: (str(v) if isinstance(v, Path) else v) for k, v in vars(a).items()}}

    run([py, 'scripts/pipeline/identify_contexts.py', *contexts, '--out', run_dir / 'identify'], log)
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

    run([py, 'scripts/pipeline/export_effects.py', '--config', PROD_CONFIG, '--out', run_dir / 'effects'], log)
    em_cache = {}

    def entry_models():
        """(u-mix dir, END dir, END kind): trained once, used by the pooled builder and (VM1) the DE head."""
        if 'dirs' not in em_cache:
            def entry_model(kind, name):
                out = run_dir / name
                run([py, 'scripts/pipeline/entry_model_abc.py', '--incumbent-dir', run_dir / 'effects', '--out-dir', out,
                     '--seeds', a.entry_model_seeds] + {'v3': [], 'v5': ['--v5'], 'v7': ['--v7']}[kind], log)
                return out
            u_kind = 'v5' if a.entry_model_v5 else 'v3'
            end_kind = 'v7' if a.entry_model_end_v7 else ('v5' if a.entry_model_end_v5 else u_kind)
            model_dir = a.entry_model_dir
            if model_dir is None and a.entry_model_w > 0:
                model_dir = entry_model(u_kind, 'entry_model')
            end_dir = a.entry_model_end_dir
            if end_dir is None and (a.entry_model_end_w > 0 or a.cell_model_w > 0):
                if model_dir is not None and end_kind == u_kind:
                    end_dir = model_dir
                else:
                    end_dir = entry_model(end_kind, 'entry_model_end')
            em_cache['dirs'] = (model_dir, end_dir, end_kind)
        return em_cache['dirs']

    cell_cmd = [py, 'scripts/pipeline/cell_blend_effects.py', '--incumbent-dir', run_dir / 'effects', '--out-dir', run_dir / 'cell_raw',
                '--mu', a.mu, '--se-shrink', a.cell_se_shrink, '--expr-gamma', a.expr_gamma,
                '--dead-fallback', a.dead_fallback]
    if a.cell_model_w > 0:                  # VM1: the END model mixed into the DE head (entry models trained first)
        _, end_dir_vm, _ = entry_models()
        cell_cmd += ['--model-dir', end_dir_vm, '--model-w', a.cell_model_w]
        if a.cell_model_mask:
            cell_cmd += ['--model-mask-support', int(a.cell_model_mask)]
        record['cell_model'] = {'dir': str(end_dir_vm), 'w': a.cell_model_w, 'mask_support': int(a.cell_model_mask)}
    if a.cell_fill_tested:
        cell_cmd += ['--fill-tested', 1]
    extra = [x for x in a.extra_sources.split(',') if x]
    weights_for = {c: ','.join(extra + record['matches'][c]) for c in contexts}
    groups = {}
    for c in contexts:                      # contexts with the same weights share one run
        groups.setdefault(weights_for[c], []).append(c)
    for spec, members in groups.items():
        run(cell_cmd + ['--contexts', ''.join(members)] + (['--source-weight', spec] if spec else []), log)
    finish = [py, 'scripts/pipeline/percell_finish.py', run_dir / 'cell_raw', run_dir / 'cell']
    if a.jz_l1opt:
        run([py, 'scripts/pipeline/abc_call_consensus.py', '--joint-z', '--out-dir', run_dir / 'joint_z'], log)
        finish += ['--jz-file', run_dir / 'joint_z' / 'panel_zsum.npz']
    if a.cell_cpca:
        k, r, f = a.cell_cpca.split(',')
        finish += ['--cpca-k', k, '--cpca-retain', r, '--cpca-fraction', f]
    else:
        finish += ['--cpca-k', 0]
    if a.l1opt:
        finish += ['--l1opt', '--kappa', a.kappa]
        if a.l1opt_edge_cpm > 0:
            finish += ['--l1opt-edge-cpm', a.l1opt_edge_cpm]
        if a.pie:
            # PIE's context-wide response sets the per-cell directions outside our top decile (S7, journal 10-07)
            run([py, 'scripts/pipeline/pie_generic.py', run_dir / 'pie', '--lines', record['depmap_lines']], log)
            finish += ['--generic', run_dir / 'pie/generic.npz', '--generic-p', a.generic_p, '--own-top', 0.9]
    run(finish, log)
    cell_dir = run_dir / 'cell'
    if a.shared_response:
        plan, why = shared_response_plan(record, contexts, a.sr_same_line, a.sr_epithelial, a.sr_unmatched)
        if a.sr_plan:                       # 10-31: explicit plan for fixture bundles (default off: identified plan)
            why = {'override': a.sr_plan, 'identified_plan': plan, 'identified_why': why}
            plan = a.sr_plan
        record['shared_response'] = why
        run([py, 'scripts/pipeline/build_shared_response_head.py', '--base-cell', cell_dir, '--out', run_dir / 'shr',
             '--plan', plan], log)
        cell_dir = run_dir / 'shr' / 'cell'
    if a.dc2:
        run([py, 'scripts/pipeline/dc2_production_confidence.py', 'final-sizes', '--run-dir', run_dir, '--pre-cell-dir',
             run_dir / 'cell', '--cell-dir', cell_dir, '--kappa', a.kappa, '--ctx', ','.join(contexts)]
            + (['--recal', a.dc3a_map] if a.dc3a_map else []), log)
        cell_dir = run_dir / 'dc2' / 'cell'
    build_calls = ['--call-cpm-alpha', a.call_cpm_alpha] if a.call_cpm_alpha > 0 else []
    if a.call_priority == 'joint-z':
        run([py, 'scripts/pipeline/abc_call_consensus.py', '--joint-z', '--cell-dir', cell_dir, '--out-dir',
             run_dir / 'call_priority'], log)
        build_calls += ['--call-priority-dir', run_dir / 'call_priority']
    record['de_head'] = {'cell_dir': str(cell_dir), 'jz_l1opt': a.jz_l1opt, 'l1opt_edge_cpm': a.l1opt_edge_cpm,
                         'call_cpm_alpha': a.call_cpm_alpha,
                         'call_priority': a.call_priority, 'dc2': a.dc2}
    bulk_cmd = [py, 'scripts/pipeline/blend_bulk_abc.py', '--incumbent-dir', run_dir / 'effects', '--out-dir', run_dir / 'bulk',
                '--lam', a.lam, '--cis-boost', a.cis_boost, '--amp-beta', 0.5, '--amp-gamma', 1.0,
                '--ess-kappa', a.ess_kappa, '--match-incumbent-alpha', a.spread, '--reexpress', 'sens',
                '--se-shrink', a.se_shrink, '--expr-gamma', a.expr_gamma]
    if a.weak_source_blend > 0:
        bulk_cmd += ['--weak-source-blend', a.weak_source_blend, '--weak-source', 'replogle_k562_gwps']
    if a.pooled_cpca:
        k, r, f = a.pooled_cpca.split(',')
        bulk_cmd += ['--ctrl-pca-k', k, '--ctrl-pca-retain', r, '--ctrl-pca-fraction', f]
    if a.weak_ctrl_deflate_k > 0:
        bulk_cmd += ['--weak-ctrl-deflate-k', a.weak_ctrl_deflate_k]
    if a.clean_kolf_axes:
        bulk_cmd += ['--clean-source', f'kolf2026:{a.clean_kolf_axes}']
    if a.weak:
        s, cf, tk, rel = a.weak.split(',')
        bulk_cmd += ['--weak-share', s, '--weak-cons-factor', cf, '--weak-topk', tk, '--weak-nbr-rel', rel]
    if a.entry_model_w > 0 or a.entry_model_end_w > 0:
        model_dir, end_dir, end_kind = entry_models()
        record['entry_model'] = {'dir': str(model_dir) if model_dir else None, 'w': a.entry_model_w,
                                 'v5': a.entry_model_v5, 'end_dir': str(end_dir) if end_dir else None,
                                 'end_w': a.entry_model_end_w, 'end_v5': a.entry_model_end_v5,
                                 'end_v7': a.entry_model_end_v7, 'end_kind': end_kind}
        bulk_cmd += ['--model-dir', model_dir or end_dir, '--model-w', a.entry_model_w,
                     '--model-end-w', a.entry_model_end_w]
        if a.model_cov_ramp_k > 0:
            bulk_cmd += ['--model-cov-ramp-k', a.model_cov_ramp_k]
        if end_dir is not None:
            bulk_cmd += ['--model-end-dir', end_dir]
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
        run([py, 'scripts/pipeline/ctx_alpha.py', run_dir / 'bulk', run_dir / 'bulk_alpha', spec], log)
        pred = run_dir / 'prediction.h5ad'
        if pred.exists():
            pred.unlink()
        run([py, 'scripts/pipeline/build_from_effects.py', cell_dir, pred, '--engine', 'emit',
             '--workers', 3, '--calls', a.calls, '--push', 0.6, '--grade', 0.9, '--carriers', 16,
             '--carrier-exempt', a.carrier_exempt, '--carrier-spread', a.carrier_spread,
             '--bulk-effects-dir', run_dir / 'bulk_alpha', '--bulk-alpha', 1.0,
             '--base', a.base] + build_calls, log)
        claim_json = run_dir / f'claim_round{rnd}.json'
        for parts in run_dir.glob('parts-*'):    # this round's per-context parts (~15 GB): the h5ad holds the cells
            for f in parts.iterdir():
                f.unlink()
            parts.rmdir()
        run([py, 'scripts/pipeline/measure_claim.py', pred, claim_json, '--alpha', spec, '--target', a.claim_target], log)
        claim = json.loads(claim_json.read_text())
        record['alpha_rounds'].append({'alpha': dict(alpha), 'B_over_claim': {c: claim[c]['B_over_claim'] for c in contexts}})
        (run_dir / 'pipeline.json').write_text(json.dumps(record, indent=1))
        if rnd < a.calibration_rounds:
            alpha = {c: claim[c]['alpha_next'] for c in contexts}
    genes = run_dir / 'genes_headerless.csv'
    genes.write_text('\n'.join(challenge.axis()) + '\n')
    # CLI >= 0.3.0 checks the phase's contexts (A,B,C validation; D,E,F final) and records them in the package; pass
    # them explicitly rather than relying on the bundle's manifest.json sitting next to pert_counts.csv
    run(['vcc', 'prep', run_dir / 'prediction.h5ad', '-g', genes, '--perts', challenge.CHALLENGE / 'pert_counts.csv',
         '--contexts', ','.join(contexts), '-o', run_dir / 'submission.vcc'], log)
    print(f'wrote {run_dir / "submission.vcc"}', flush=True)


if __name__ == '__main__':
    main()
