# Final-phase runbook (contexts D/E/F, released 2026-10-22)

Claude, 2026-10-02. This is the procedure that produces a final entry without score feedback. Every rule below can be
computed from a context's released control cells alone, so none of it needs a board measurement on D/E/F.

## What the pipeline is, as of 10-02

| channel | what sets it | where | evidence |
|---|---|---|---|
| per-cell moment (the four Wilcoxon members) | production hybrid LFC blended 35/65 with multi-source count fusion in log2 space, unit directions, production per-target norm | `scripts/cell_blend_effects.py --mu 0.65` | H1 official scorer: 0.1262 -> 0.1353; board C: +0.0085 over B2 |
| call set | top 12,000 genes by \|LFC\| of that per-cell head, push 0.6, grade 0.9 | `scripts/build_from_effects.py --calls 12000 --push 0.6 --grade 0.9` | board, 09-29 |
| pooled moment (pds, mse) | production direction blended 65/35 with centred multi-source pooled-space fusion; cis x8 on predicted decreases within 10 kb of the target TSS; amplitude = fused_norm^0.5 x source agreement x (1 + 2 x DepMap essentiality) | `scripts/blend_bulk_abc.py --lam 0.35 --cis-boost 8 --amp-beta 0.5 --amp-gamma 1 --ess-kappa 2` | 4 held-out screens, H1 official scorer, board B2 (+0.016); x8 improves both held-out C and pds over x4 |
| pooled spread | each context's across-perturbation spread matches the production direction at pooled alpha 0.31 | `--match-incumbent-alpha 0.31` | board E: alpha 0.31 = 0.20358; alpha 0.378 crossed the mse cliff (raw 1.0099) |
| decoder | 16 carrier cells per group (`Emitter.generate(bulk_lfc=, carriers=)`) | `--carriers 16 --bulk-effects-dir` | board, 10-02 |

Fusion weights (`WEIGHTS` in both builders): K562 GWPS 1, VIPerturb K562 1, Orion HCT116 2, Orion HEK293T 2, KOLF2.1J 0.5,
CD4 T rest / stim8 / stim48 1 each. Chosen by leave-one-cell-line-out on four held-out screens.

## Day-of procedure

1. Download the D/E/F control bundle with `vcc datasets`; check `pert_counts.csv` — **the final panel may differ from the
   validation 300**, and may differ per context. Hash `gene_names.csv` and compare its order to every cached public atlas. If the
   hash/order differs, stop and explicitly remap/rebuild those atlases; never silently reuse arrays pinned to the A/B/C axis.
2. Identify each context's cell line: `scripts/identify_contexts.py`. **Use the DepMap match (bulk RNA-seq), not the atlas
   control correlation**: control profiles cluster by platform, not by line (K562 on 10x 3' vs K562 on Flex r = 0.48, below K562
   vs HCT116 on the same platform, 0.66). `final_pipeline.py` boosts a matched source 2x when the DepMap top line is K562, HCT116 or
   HEK, and boosts KOLF when the context correlates >= 0.90 with Arc's own Flex H1 controls (a stem-cell context, which DepMap
   lacks). Measured: a matched source at 2x the others is optimal (+26% C on K562, +34% on H1 via KOLF); matched-only is worse.
   Train on same-line data only through this fusion; never paste it as the prediction (rules, "Machine Learning Predictions Only").
3. Production effects for D/E/F (`scripts/export_effects.py`), then the per-cell blend, then the pooled blend, then
   `build_from_effects.py`, `vcc prep`, audit (pooled L1 to intent ~3e-4; max depth < 1e6).

## One command (done and dry-run 10-03)

```
VCC_CHALLENGE_DIR=<final bundle dir> .venv/bin/python scripts/final_pipeline.py --run-dir <run dir> --spread <chosen alpha-eq>
```

runs identification -> production effects -> per-cell blend (mu 0.65) -> pooled blend (cis x8, agreement x essentiality, DepMap
IDs from identification, 2x boost for an unambiguous matched atlas screen) -> 16-carrier build -> `vcc prep`, and writes every
choice to `pipeline.json`. Dry run on the validation bundle (`campaign/20261003/final_dryrun`, `--skip-build`): identified A/B/C
as JURKAT 0.893 / HELA 0.852 / CAL33 0.842 with their DepMap IDs, no atlas match (all < 0.70), and reproduced the production
effects bit-for-bit and the hand-built per-cell and pooled inputs exactly. `--spread` is set from the 10-04 board result.

## Bundle switch (done 10-03)

`vcc26.challenge` reads `VCC_CHALLENGE_DIR` (default the validation bundle) and `challenge.contexts()` reads the bundle's
`manifest.json`. `export_effects.py`, `build_from_effects.py`, `blend_bulk_abc.py` and `cell_blend_effects.py` all follow it,
so on 10-22: download the final bundle into its own directory, `export VCC_CHALLENGE_DIR=<it>`, and run the chain unchanged.
`blend_bulk_abc.py --depmap-ids` must be given the D/E/F DepMap ModelIDs from step 2 (contexts without CRISPR data fall back to
the pan-line essentiality automatically).

## Must be fixed or checked before 10-22

- A per-context panel, if the final `pert_counts.csv` differs per context (the validation manifest has one shared list).
- **Pooled spread is settled at alpha-equivalent 0.31 for this direction.** E scored 0.20358 there; 0.378 crossed the mse cliff
  and scored 0.17322. Do not extrapolate wider on D/E/F without a new direction and a validated budget model.
- **Scorer rule risk.** cell-eval2 0.18.0 stages a signal-fraction floor for mse (`rule_version` 4). If it ships, recheck the
  spread rule under it before the final.
- **Compliance review** with Bill: carrier entries trip the scorer's "worth a look" log (budget/claim < 0.7). The copied-control
  concern now has a fix: `Emitter(base='nb')` (model-generated base cells), score-neutral on H1 (0.1334 vs 0.1320); confirm once on
  the board, then build the final with it (needs a `--base nb` pass-through in `build_from_effects.py`).
