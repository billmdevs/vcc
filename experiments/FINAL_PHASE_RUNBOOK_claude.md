# Final-phase runbook (contexts D/E/F, released 2026-10-22)

Claude, 2026-10-02. This is the procedure that produces a final entry without score feedback. Every rule below can be
computed from a context's released control cells alone, so none of it needs a board measurement on D/E/F.

## What the pipeline is, as of 10-02

| channel | what sets it | where | evidence |
|---|---|---|---|
| per-cell moment (the four Wilcoxon members) | production hybrid LFC blended 50/50 with multi-source count fusion in log2 space, unit directions, production per-target norm | `scripts/cell_blend_effects.py` | H1 official scorer: 0.1262 -> 0.1337, all four DE members up |
| call set | top 12,000 genes by \|LFC\| of that per-cell head, push 0.6, grade 0.9 | `scripts/build_from_effects.py --calls 12000 --push 0.6 --grade 0.9` | board, 09-29 |
| pooled moment (pds, mse) | production direction blended 65/35 with uncentred multi-source pooled-space fusion; cis x4 on predicted decreases within 10 kb of the target TSS; amplitude = fused_norm^0.5 x source agreement | `scripts/blend_bulk_abc.py --lam 0.35 --cis-boost 4 --amp-beta 0.5 --amp-gamma 1` | 4 held-out screens + H1 official scorer |
| pooled spread | each context's across-perturbation spread set equal to the production direction's spread at pooled alpha 0.25 on that context | `--match-incumbent-alpha 0.25` | board: alpha 0.25 = 0.17177 (best); see the open question below |
| decoder | 16 carrier cells per group (`Emitter.generate(bulk_lfc=, carriers=)`) | `--carriers 16 --bulk-effects-dir` | board, 10-02 |

Fusion weights (`WEIGHTS` in both builders): K562 GWPS 1, VIPerturb K562 1, Orion HCT116 2, Orion HEK293T 2, KOLF2.1J 0.5,
CD4 T rest / stim8 / stim48 1 each. Chosen by leave-one-cell-line-out on four held-out screens.

## Day-of procedure

1. Download the D/E/F control bundle with `vcc datasets`; check `pert_counts.csv` — **the final panel may differ from the
   validation 300**, and may differ per context.
2. Identify each context's cell line: `scripts/identify_contexts.py` (DepMap + atlas control profiles). If a context matches a line
   we hold a genome-wide screen for (K562, HCT116, HEK293T, iPSC/KOLF, H1, T cells), pass `--source-boost <source>:2` to the pooled
   builder. Measured: a matched source at 2x the others is optimal (+26% C on K562, +34% on H1 via KOLF); matched-only is worse.
   Train on same-line data only through this fusion; never paste it as the prediction (rules, "Machine Learning Predictions Only").
3. Production effects for D/E/F (`scripts/export_effects.py`), then the per-cell blend, then the pooled blend, then
   `build_from_effects.py`, `vcc prep`, audit (pooled L1 to intent ~3e-4; max depth < 1e6).

## Must be fixed before 10-22

- `export_effects.py` and `build_from_effects.py` hard-code contexts `ABC` and one global panel (`challenge.panel()`); both
  need a contexts argument and per-context panels.
- **Pooled spread rule is not settled.** Three fits of the three board points disagree (cubic with the alpha-0 anchor 0.16,
  quadratic 0.22, piecewise budget model 0.38). A board point at 0.378 decides it.
- **Scorer rule risk.** cell-eval2 0.18.0 stages a signal-fraction floor for mse (`rule_version` 4). If it ships, recheck the
  spread rule under it before the final.
- **Compliance review** with Bill: the emitter bootstraps released control cells; carrier entries trip the scorer's
  "worth a look" log (budget/claim < 0.7). A model-sampled base population would remove the first concern.
