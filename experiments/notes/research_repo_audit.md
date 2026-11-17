# Repository audit of the 2026-10-02 Claude round

Audited 2026-10-02 on branch `exp/vcc-3090`, commit
`5f1f576925a7e826d625ccc17cdf48a34c943436`. This report is an audit only: no submission was
made, no running process was stopped, and no model or emitter code was changed by the audit.

## Bottom line

Claude's implementation and campaign artifacts are present. The carrier emitter does set the
pseudobulk profile independently to high accuracy, and the completed H1 sweep contains a small
new local best: `dual055` scores **0.126245**, versus **0.124156** for the production emitter on
the identical H1 fixture and effects. This is a gain of 0.002090 overall, but it is one fixture,
one seed, and not yet promotion evidence.

The most important correction to Claude's handoff is that the H1 MSE did improve in raw metric
space. The scaled leaderboard member stayed at its floor of 0, but
`expr_mse_unbiased_capped_norm` fell from **3.0467** for production to **0.9911** at pooled alpha
0.25. Therefore "mse stayed at 0" is true only of the clipped/scaled member and hides a large
raw movement.

The carrier mechanism is approximately, not exactly, orthogonal. It controls the group sum very
well, but the four Wilcoxon members read the complete distribution of normalized cell values, not
only an unweighted per-cell mean. Replacing 16 of 400 cells with carriers and regenerating the
other 384 cells changes that distribution. The H1 scores and significant-gene counts confirm the
coupling.

## Exact worktree state

Claude left four uncommitted paths:

- modified `experiments/JOURNAL.md`: a 32-line 2026-10-02 entry;
- modified `scripts/emission_probe.py`: `bulkalpha`/`carriers` arms and carrier diagnostics;
- modified `src/vcc26/emit.py`: 90 lines implementing carrier emission;
- untracked `scripts/board_mse_budget.py`: the A/B/C budget heuristic.

There is no commit for this work. `git diff --check` and Python byte-compilation of all three
Python files pass. The existing emitter suite passes (**12/12**), but none of those tests calls
`generate(..., bulk_lfc=..., carriers=...)`; the new submission-path branch has no committed unit
test.

## What actually ran

The first H1 command completed the production arm and then failed on the first carrier arm with
`ValueError: Carrier exceeds the count limit; add carriers`. Claude changed the carrier-total
headroom calculation and restarted the full command. The second run completed all four arms:

```text
prod     calls=12000 grade=.9
dual040  calls=12000 grade=.9 carriers=16 bulkalpha=.40
dual025  calls=12000 grade=.9 carriers=16 bulkalpha=.25
dual055  calls=12000 grade=.9 carriers=16 bulkalpha=.55
effects: ~/vcc-data/campaign/20261001/corpus3/incumbent.npz
work:    ~/vcc-data/campaign/20261002/dual_h1
```

All four final arms have `complete.json`, `result.json`, `scaled.csv`, the full `prediction.h5ad`,
and scorer outputs. The completion records hash the arm, fixture, effects, emitter, probe script,
result, and scaled scores. The production arm exists twice because the first attempt finished it
before the carrier failure and the restart reran it after the emitter patch; both copies score
identically. Prediction files are retained but are not listed in `complete.json`'s output hashes.

No emission or scoring process is still running. The only Claude process left from this campaign
is a stale `tail -f .../run2.log | grep ...` watcher. It was not stopped during this audit.

No VCC submit invocation appears in Claude's recorded tool calls. This supports the claim that no
submission was made during the round.

Claude launched five research agents. All five later stopped at the Claude session limit; none is
still running. Two final notes were persisted:

- `scratchpad/research_illumina.md` (10,173 bytes)
- `scratchpad/research_discord_x.md` (22,147 bytes)

The scratchpad is under the Claude session directory in `/tmp`, not in the repository, so it is
ephemeral. Three agents left partial downloaded/repository artifacts but no `research_*.md` final
note. The public AtlasShift repository does exist at
`~/vcc-data/external/Virtual-Cell-Challenge-2026`. The cited leaderboard snapshot also exists in
the Claude scratchpad as `board_20261002.json`.

## Completed H1 results

All values in the first six metric columns below are the scaled members used for `overall`. The
last column is the unscaled `expr_mse_unbiased_capped_norm`, where lower is better and 1 is the
control-prediction reference point.

| arm | overall | pds | mse scaled | nmae | fid | reach | jac | raw MSE norm |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| prod | 0.124156 | 0.794733 | 0 | -0.030652 | -0.106708 | 0.088913 | -0.001350 | 3.046721 |
| dual025 | 0.120940 | 0.764826 | 0 | -0.030364 | -0.098114 | 0.089123 | 0.000167 | **0.991097** |
| dual040 | 0.123067 | 0.790096 | 0 | -0.030525 | -0.097968 | 0.076502 | 0.000298 | 1.128934 |
| dual055 | **0.126245** | **0.796587** | 0 | **-0.030468** | **-0.097985** | **0.088953** | **0.000384** | 1.410900 |

Relative to production, `dual055` gains 0.001855 pds, 0.008724 fidelity, 0.001734 Jaccard,
0.000184 nmae, and 0.000041 reach. Its median predicted significant-gene count rises from 5,320
to 5,453 while the real median is 120. The emitter channels therefore did not remain identical
on the DE side.

Carrier diagnostics from the complete sweep:

- maximum bulk-profile L1 error: 0.000596 across carrier arms;
- median carrier fraction of all counts: 58.5% at alpha 0.25, 50.9% at 0.40, and 41.9% at 0.55;
- all persisted real H1 examples inspected remained under the one-million-count cell limit.

The H1 result selects 0.55 among only the three tested pooled scales. It does not establish a
smooth optimum, and selection on the same one-seed fixture makes 0.126245 descriptive rather than
an independent validation result.

## Carrier-emitter correctness

The feasible-regime algebra in `_generate_with_carriers` is sound. With `n` cells, `m` carriers,
base depth `d`, desired unweighted profile `q`, desired pseudobulk profile `qb`, and carrier total
`Tc`, the implemented solution makes the base and carrier column sums satisfy both linear moment
constraints before rounding.

Observed behavior supports the pseudobulk half of the claim. On three persisted H1 perturbations
(`ACAT2`, `MED13L`, `ZNF714`) from `dual055`, the L1 error between the emitted group-sum profile
and the requested 0.55-alpha profile was 0.000391 to 0.000484. The carrier cell maximum depths
for those examples were 489,481, 364,990, and 231,029 counts.

The per-cell half needs more precise language. On the same three perturbations, the L1 error of
the mean row-normalized profile against the alpha-1 target was 0.00136 to 0.00217 and the
effect-delta correlation was 0.9988 to 0.99984. This is good approximation. It is not exact
preservation of the rank distributions consumed by Wilcoxon. Claude's own synthetic check also
reported correlation about 0.9993 while its per-cell-mean L1 error was 0.0215; correlation alone
overstates fidelity when the unchanged baseline expression dominates the vector.

Concrete implementation risks before promotion:

1. There is no carrier-path unit test. Required invariants should cover output shape, integer and
   nonnegative counts, the one-million limit, requested pseudobulk error, requested per-cell
   profile error, deterministic output, and extreme infeasible effects.
2. If the required carrier total exceeds the cap, negative carrier coordinates are clipped and
   `Tc` is recomputed, but the equations are not solved again at the new `Tc`. The diagnostic
   reports the resulting bulk L1 error, but there is no rejection threshold. Current errors are
   small; extreme effects could silently be worse.
3. Only the carrier matrix is explicitly checked against the one-million-count limit in this
   branch. The final stacked matrix, including base cells, should be checked.
4. The limit check is hard-coded to one million rather than the `carrier_depth` argument. This is
   harmless at the default challenge setting but violates the method parameter's apparent
   contract.
5. The algorithm controls an unweighted mean profile only approximately and cannot make the
   whole empirical CPM/rank distribution independent of the pseudobulk. Treat DE scores as a
   coupled response that must be measured, not as guaranteed fixed.

## MSE-budget analysis and reproducibility

`scripts/board_mse_budget.py` did run successfully with this recovered command:

```text
uv run python scripts/board_mse_budget.py \
  ~/vcc-data/submissions/20260929_cap_grade/effects \
  --groups 40 \
  --out ~/vcc-data/campaign/20261002/budget_prod.json
```

Its saved estimates are:

| context | estimated claim | budget at alpha 1 | ratio | crossing alpha |
|---|---:|---:|---:|---:|
| A | 0.23416 | 1.26264 | 5.392 | 0.4221 |
| B | 0.23882 | 1.20346 | 5.039 | 0.4367 |
| C | 0.26934 | 1.26421 | 4.694 | 0.4527 |

The budget is computed with the scorer's actual `_across_pert_budget`, but the claim is a proxy:
40 random 400-cell groups sampled from released controls are used to estimate hidden real
jackknife corrections, and the script assumes carriers saturate `min(C_pred, C_real)`. The
crossing is therefore a useful scale heuristic, not a proof of the MSE optimum. It also ignores
the truth-alignment/cosine term in the numerator except for the stated "cosine is small"
assumption.

The budget JSON contains no input path, input hashes, script hash, scorer version, seed, group
count, or timestamp. Its exact command was recoverable only from Claude's session log. Before it
guides a submission, the script should emit the same provenance standard used by the campaign
runner and should compute the *actual emitted* whole-panel budget and prediction jackknife claim,
not only the ideal `qb` budget.

## Recommended next experiment

Do one paired, fully instrumented local sweep before spending a board slot:

1. Add carrier-path tests and record per-target `bulk_l1`, per-cell-profile L1, maximum final row
   depth, clipped deficit, actual `C_pred`, actual whole-panel budget, estimated claim, and their
   ratio.
2. On the identical H1 fixture and effects, run at least two fixed seeds for pooled alphas
   **0.45, 0.50, 0.55, 0.60, and 0.65**, with production included in each seed. This brackets the
   observed overall best rather than assuming the board-budget crossing transfers to H1.
3. Choose by paired overall score while retaining the raw MSE member. Require the gain to survive
   both seeds and reject any arm that breaches the count limit or materially degrades the
   per-cell/rank channel.
4. Separately build the intended A/B/C submission offline and verify its *realized* pseudobulk,
   jackknife correction, budget/claim ratio, and upload contract. If those checks pass, the first
   board probe should isolate pooled alpha with the predictor and DE channel held fixed. Do not
   combine a new source ensemble with the first carrier probe; otherwise the deterministic board
   result cannot identify which change helped.

This is the shortest path from the promising result to an interpretable board measurement. The
current evidence supports continuing the carrier direction, but not submitting the untested
0.42--0.45 heuristic blindly or claiming exact separation of pooled and per-cell channels.
