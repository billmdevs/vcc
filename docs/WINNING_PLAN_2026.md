> September 11 execution update: the donor-adjusted T-cell blend is published at 0.1396112391 (rank 126). Bill explicitly authorized two entries for this sequence; one is published and the second is subject to official daily allowance. See [the September 11 report](../experiments/reviews/SEQUENCE_2026-09-11.md). This does not authorize unlimited future entries.

# VCC 2026: campaign for first place

> September 10 update: use [the executed campaign report](../experiments/reviews/SEQUENCE_2026-09-10.md) for current status. The mean-response comparator now explicitly emits identical cells (`--emit tile`); older local scaled scores are superseded by the anchor audit. Published overall is 0.123278; the 0.2762 leader is Bill's latest supplied snapshot. HEK extraction and Feng non-fitness ingestion are complete. Several source-only learned transfer models have now been tested without improvement. The report records independent-context limitations and the next promotion sequence.

Research, workspace audit, and Claude handoff reconciliation: September 8, 2026. This revised execution plan incorporates the existing campaign, current official rules, live submission results, and both follow-up summaries supplied by Bill. It supersedes the strategic assumptions in the September 4 plan while preserving completed work and experiment history.

## 1. Objective, resources, and current position

The objective is first place on the final test set. A substantial lead is the stretch objective. Neither can be promised: the final contexts and targets are unknown, and competitors will improve. Optimize for repeatable gains on unseen contexts and for the rate at which experiments produce reliable decisions.

Bill's supplied handoff confirms these decisions: solo participation, the RTX 3090 available continuously, approximately US$500 for cloud bursts, daily check-ins, and Bill approving each competition submission. Keep this resource envelope unless Bill changes it. The previous questions about budget and availability are resolved by that handoff; larger resources are not a dependency.

Verified workstation: RTX 3090 with 24 GB VRAM, approximately 62 GiB RAM, and 1.2 TiB free disk. Existing assets include challenge controls, Replogle signatures, Jiang cross-context summaries, H1 validation fixtures, downloaded Orion data, HCT116 signatures, and an authenticated VCC CLI. Continue from these assets.

### Completed handoff items and evidence boundaries

| Item | Reconciled status |
|---|---|
| VCC authentication and validation controls | Completed; the scored entries and the earlier authenticated status check establish that the submission workflow worked |
| First two submissions | Completed: control bootstrap −0.3046, GWPS v0 −0.1996; preserve both artifacts and results |
| W&B key revocation | Completed according to Claude's later supplied summary, which reports the API no longer recognized the key; not independently retested here |
| Old state submodule removal | Verified in git: commit `d529e4e`, no tracked `state` gitlink, and no remaining `.git/modules/state` directory |
| Contradictory website banners | Reported resolved as a site mistake in the handoff; not a campaign blocker |
| Orion | Download and HCT116 extraction completed; HEK293T extraction remains a next data task |
| Pisces | Announced resource, not downloaded training data; keep off the critical path |
| v2 | Proposed work, not an implemented or scored improvement |

Use the later attachment to supersede the earlier outstanding-key/authentication messages. Preserve historical journal entries, but consult the new reconciliation entry before treating an old action list as current. No new login, key verification, submodule cleanup, or duplicate corpus download is required to begin the next experiment.

Live September 8 snapshot:

| Scaled metric | Current leader, cqawesome | Our latest entry |
|---|---:|---:|
| Overall | 0.2419 | −0.1996 |
| Perturbation discrimination, pds | 0.8497 | 0.1572 |
| Expression accuracy, mse | 0.2742 | 0.0000 |
| Fold-change accuracy, nmae | 0.1540 | 0.0344 |
| Direction fidelity, fid | −0.0517 | −1.4156 |
| Direction reach, reach | 0.2269 | 0.0309 |
| Significant-set agreement, jac | −0.0019 | −0.0043 |

Sources: [public leaderboard](https://virtualcellchallenge.org/leaderboard), its public JSON response, and authenticated `vcc status` for entry `bXtuUQKqK6wqBmHsp5Bq`. The entry was published, with rank 632 at the check. These are time-specific measurements, not projections.

Fidelity is the largest immediate loss, but correcting it to zero alone raises our overall score only to approximately 0.0364. Raising fidelity to +0.5 with all other metrics unchanged gives approximately 0.1197. The handoff's 0.25–0.30 scenario requires substantial additional improvements in the other metrics; it is not the arithmetic consequence of a fidelity fix. We also need much better perturbation discrimination and expression accuracy. The leaders' weak significant-set scores suggest an opportunity; they do not establish that we can exploit it successfully.

An illustrative development target is scaled pds/mse/nmae/fid/reach/jac of 0.85/0.30/0.25/0.25/0.35/0.20, averaging 0.3667. Treat this as a balanced research target, not a forecast or a winning threshold. Track an absolute validation lead over the strongest other team, aiming for +0.05 and then +0.10. Do not report these reference-scaled scores as percentages.

## 2. Competition contract

The final test releases October 22. Final entries close November 5 at 23:59 UTC, which is 18:59 Toronto time. Validation and final each involve three contexts; the final contexts and perturbation panel differ. There is no challenge-specific training set. Final scores are hidden until results are announced. [Arc's 2026 announcement](https://arcinstitute.org/news/virtual-cell-challenge-2026)

Each round requires one prediction file covering 300 targets × 400 cells × three contexts: 360,000 cells. Use the supplied 18,533-gene axis in its exact order, raw finite nonnegative integer-valued counts, original context labels, and no control-labelled rows. Use sparse storage without explicit zeros; enforce the published 4.75-billion stored-entry limit and one-million-count cell limit. Derive the final inputs from their manifest rather than assuming the validation gene axis or filenames remain unchanged. [Evaluation instructions](https://virtualcellchallenge.org/evaluation)

There are at most two scored entries per team per UTC day and one submission in flight. Only the last final entry counts. Predictions must come from models; public or proprietary experimental data may train or fine-tune them when permitted. Do not paste experimental outcomes into entries or manually replace model predictions with literature results. Maintain a methods description and data provenance throughout; finalists must provide a public description. The rules permit review of methods and reserve discretion over manipulation of scoring. [Competition rules](https://virtualcellchallenge.org/rules)

The overall score averages six reference-scaled metrics equally across three contexts. PDS measures discrimination, MSE expression error, NMAE effect-size error, fidelity correct directions with coverage, reach confidence ordering, and Jaccard responding-gene overlap. Four metrics depend on differential expression. The scorer uses held-out real controls; its zero anchor is a mean perturbation response, not an unperturbed-control prediction. Therefore, a control bootstrap need not score zero. The perturbed gene is excluded from direct scoring, and PDS excludes every target gene in the panel. [Official metric specification](https://github.com/ArcInstitute/cell-eval2/blob/main/docs/vcc2026_metrics/vcc2026-metrics.md)

Installed scorer: `cell-eval2 0.16.0`; inspected source commit `5e64833518a6603a0301cbe28185d49c30f4a986`. Current submission status reports `vcc2026-valA-r4+vcc2026-valB-r4+vcc2026-valC-r4`. Record package version, competition digest, configuration, and bundle identity separately. The local changelog explains that the 0.16.0 package bump required rebuilding older bundles; the different revision labels alone do not prove a scoring change. [Scorer changelog](https://github.com/ArcInstitute/cell-eval2/blob/main/CHANGELOG.md)

## 3. Repair the experiment system first: September 8–11

These repairs are prerequisites for trusting subsequent comparisons.

1. **Separate visible controls from scoring controls.** The current H1 rehearsal generates cells from the same control pool used by its scorer. Build distinct input and evaluation pools. Split by experimental replicate or batch where available; otherwise use disjoint cells and state that this does not reproduce batch shift. Keep evaluation-control identifiers inaccessible to prediction code. Append evaluation controls only inside the scoring adapter when the official scorer requires control rows.
2. **Make caches depend on content.** Current rehearsal filenames such as `pred_v0.h5ad` can be reused after changing corpora or shrinkage. Key predictions, signatures, and evaluation bundles by input hashes, configuration, code version, split, gene axis, and seed. Reject a mismatch; never silently reuse a directory because it exists.
3. **Make seeds stable.** Replace `hash(ctx)` in submission generation with SHA-256-derived seeds over master seed, context identifier, target identifier, and draw number. Give each target its own stream so ordering and resumed runs cannot change another target's cells.
4. **Test the count generator's statistical behavior.** The current upshift changes only stored nonzero entries, so it cannot generate a positive count from a sampled zero. A tiny audit reproduced this. Upshifting one gene also changes every gene's relative expression through the library-size denominator. Measure resulting normalized effect sizes instead of assuming injected count multipliers equal scored fold changes.
5. **Remove source significance as a prerequisite for prediction.** Preserve measured effects and uncertainty even when source adjusted p-values exceed 0.05. Shallow-screen nonsignificance is not evidence of no effect. Distinguish unmeasured genes from measured zeros.
6. **Re-establish baselines.** Evaluate the official mean-response anchor, unperturbed-control bootstrap, current v0, and a compact learned residual baseline on the corrected fixtures. The first is a scoring diagnostic using fixture truth and is never an inference model. Retain the old fixture only for debugging and label its results accordingly.

Acceptance: repeat runs reproduce logical prediction content; cache changes invalidate correctly; visible and evaluation controls never overlap; scored output includes all six metrics; the wrapper and direct official CLI agree to within 1e-6 on the same deterministic fixture and backend. This is local software parity, not a claim to reproduce hidden leaderboard scores.

Do not treat near-floor fidelity as proof that directions are correct. The existing 40-target diagnostic establishes too few local calls; the hidden response counts and directional correctness remain unobserved. Test coverage and direction separately on held-out public data.

The reported 75% cross-line direction agreement was measured on K562-essential/RPE1 perturbations, while Claude measured zero overlap between those source target lists and the 300-target validation panel; GWPS covers 269/300. This is a transferability hypothesis with a selection mismatch, not a demonstrated 75% accuracy for challenge targets. Build a new calibration cohort from genome-wide targets, stratified by essentiality, source depth, and context similarity. Do not describe H1's locally scaled Jaccard as beating leaderboard teams: those scores use different data, panels, and reference anchors.

Preserve the existing working tree, which contains substantial uncommitted changes. Do not reset or rebuild the project. Record a reproducible source snapshot for each promoted experiment, including relevant uncommitted code.

## 4. Validation that predicts final performance

Use three evaluation levels, with expensive scoring reserved for candidates that survive cheaper checks.

| Level | Purpose | Initial operating target |
|---|---|---|
| Fast screening | Coverage, pseudobulk error/direction, response-size and sign calibration | Hundreds of cached signature-level trials |
| Exact development | Official scorer on held-out contexts and fixed target panels | 2–4 candidates/day if measured runtime permits |
| Promotion audit | Full eligible panels, independent controls, three generation seeds, untouched holdouts | 1–2 finalists per week |

Measure runtime and memory during the first two days; set throughput from those measurements. A subset-panel PDS is a screening statistic because its competitors differ. Do not compare its absolute value to a 300-target PDS or to the public board.

Create these validation regimes:

- **Unseen context:** remove all perturbation outcomes from a held-out cell line, including derivatives and duplicated screens across datasets. Allow its visible controls only. Cross-fitting must also exclude that context from learned feature transforms, calibrators, and ensemble fitting.
- **Unseen study or protocol:** hold out an entire experiment where feasible. This measures whether platform and control differences break transfer.
- **Unseen target:** hold out targets, with an additional pathway/module-held-out stress test. The final panel changes, so models need a measured fallback when a target lacks direct reference evidence.
- **Challenge-like response distribution:** construct fixed panels containing nonessential, weak-response, strong-response, poorly covered, and context-dependent targets. Match public challenge target annotations and observable control properties without using hidden outcomes.

Initial development contexts: H1, K562, RPE1, HCT116, and HEK293T as usable data are processed. Treat multiple K562 screens as one biological context, not independent validations. Add Feng donor holdouts for within-iPSC transfer and use separate KOLF/study holdouts to assess study shift. Reserve at least two study/context blocks from hyperparameter search; open these only for weekly promotion checks, logging every access. Within-iPSC donor variation is useful but does not substitute for cross-tissue evaluation.

Match 400 reference cells and approximate 20k UMI depth only when real data support it. Thin deeper libraries; do not upsample sparse experiments into apparently independent 400-cell ground truth. Use shallow contexts for summary calibration or explicitly labelled low-depth diagnostics. Track gene-axis coverage as well as target coverage; 8k-gene source matrices cannot establish complete 18.5k-gene performance.

For each candidate report six metric values per context, raw values as diagnostics, overall score, weakest-context change, coverage strata, predicted-versus-real responding-gene counts, sign reliability, and runtime. Compute paired uncertainty by resampling targets and recomputing panel-level quantities; the panel MSE is not an average of independent per-target MSE values. Report variation across contexts separately because a few contexts cannot support precise population-level confidence.

Default promotion gate: +0.01 mean exact-score improvement, positive change in at least two thirds of development contexts, no individual context loss greater than 0.02, and a positive paired 95% interval on the development panels. Then require a positive mean on untouched holdouts, no holdout loss greater than 0.02, and consistent improvement across three generation seeds. These are campaign decision rules, not guaranteed statistical coverage after repeated model selection. Keep a complementary model for ensembling only if its cross-fitted blend independently passes the gate.

Fast proxies may rank candidates only after achieving Spearman correlation at least 0.90 against exact scores across 20 diverse configurations, without systematic error for weak responses. Recheck after changing data or the generator. Otherwise reduce proxy scope and use exact evaluation. Never substitute a proxy for final model selection.

## 5. Data advantage: breadth, depth, and useful context coverage

The unit of curation is a perturbation in a context and experiment, not a download. Rank sources by challenge-target coverage, full gene coverage, effective cells, knockdown evidence, protocol similarity, context diversity, and integration cost. Audit representative samples and metadata before large downloads.

| Priority | Resource | Concrete next use |
|---|---|---|
| P0 | Existing Replogle and Orion | Finish HEK293T signatures; fuse with HCT116 and GWPS; preserve nonsignificant effects and uncertainty |
| P0 | Feng iPSC counts and summaries | Import non-fitness and genome-wide effects first; learn donor/context transfer and response-size calibration |
| P1 | KOLF2.1J genome-wide atlas | Add another broad perturbation source and a held-out study for generalization |
| P1 | Full-gene Replogle data | Compare against current filtered matrices; recover downstream gene coverage when it improves held-out results |
| P1 | Jiang and existing essential-gene screens | Learn conditional response programs and auxiliary calibration; distinguish stimulation and essentiality regimes |
| P2 | Additional small, relevant CRISPRi screens | Fill measured target/context gaps; require a pilot before full integration |

Feng's published resource includes 7,226 targeted genes across 34 iPSC lines. The count archive is approximately 7.93 GB compressed including metadata and guide counts. Separately, the per-line targeted LFC summary is approximately 1.92 GB and the genome-wide gene LFC summary 0.795 GB. These are downloadable resources, replacing the earlier plan's unverified 50–150 GB estimate. Do not assume all targets were assayed in every donor; audit the actual design. [Paper and data statement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12903452/), [count archive](https://doi.org/10.6084/m9.figshare.27989294), [summary archive](https://doi.org/10.6084/m9.figshare.26819743)

The July 2026 KOLF2.1J atlas reports 11,692 perturbed genes across more than 2.5 million cells. Its full filtered matrix is approximately 189.4 GB; a strong-perturbation subset is 46.7 GB. Pilot the smaller file for integration, but do not use its response-selected distribution as an unbiased validation cohort. Use the full filtered matrix when admitted to the main library. Sizes were checked from Figshare metadata without downloading counts. [Paper](https://www.nature.com/articles/s41587-026-03199-w), [data](https://doi.org/10.25452/figshare.plus.27261219)

Orion supplies HCT116 and HEK293T, not Jurkat. Pisces lists broader contexts but still says its data are coming soon. The public X-Cell repository currently contains a model card and illustration, not an inference checkpoint. Recheck these releases twice weekly; admit them only after actual files, usable inference, licenses, and provenance are verified. [Orion](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion), [Pisces files](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Pisces/tree/main), [X-Cell files](https://huggingface.co/Xaira-Therapeutics/X-Cell/tree/main)

Keep a versioned source manifest with accession, checksum, license, gene identifiers, perturbation modality, time point, guide and batch metadata, filtering, and any sample overlap. Harmonize to stable gene identifiers; resolve documented aliases, aggregate duplicate raw-count columns only when biologically identical, and retain mapping failures. Cache count summaries and normalized effects separately.

Use context similarity continuously: basal expression, pathway activities, expression of the target, and learned response compatibility. Current A≈Jurkat, B≈HeLa, and C≈squamous-line matches are hypotheses from local correlation, not confirmed identities. Marginalize over plausible matches; compare against an anonymous-context model. Do not hard-code guessed cell-line names into the final pipeline.

## 6. Model portfolio and exact order of experiments

The recommended main model is a learned transfer ensemble: source perturbation summaries supply evidence, a context-conditioned model predicts response effects and uncertainty, and a count model realizes those predictions. Start with compact statistical and residual models. A larger neural model must earn its compute allocation.

Last year's top entries support this portfolio: the winner combined learned representations with statistical features, the runner-up used a compact pseudobulk residual network, and third place used summary-level cross-context transfer. Their 2025 score-specific output tricks do not establish effectiveness under the changed 2026 evaluation. [Arc's winners review](https://arcinstitute.org/news/virtual-cell-challenge-2025-wrap-up)

| Experiment | Change from the controlled baseline | Question answered |
|---|---|---|
| E00 | Corrected controls, hashes, caches; rerun old models | What is our trustworthy baseline? |
| E01 | Remove source significance gating; uncertainty shrinkage | Does shallow-screen censoring explain lost signal? |
| E02 | Add HCT116 and HEK293T with measured evidence weights | Does reference diversity improve unseen contexts? |
| E03 | Replace zero-locked generator; calibrate composition | Are count-generation errors blocking usable effects? |
| E04 | Cross-fitted context-conditioned effect model | Can learned transfer outperform uniform averaging? |
| E05 | Add Feng non-fitness/genome-wide evidence | Does it help the target regime and missing coverage? |
| E06 | Add full-gene sources and KOLF pilot | Is downstream coverage the bottleneck? |
| E07 | Joint response-size, sign, and magnitude calibration | Can we improve all DE metrics without harming geometry? |
| E08 | Compact residual network with target embeddings | Can it handle targets lacking source signatures? |
| E09 | STATE adapter or compact retrained transition model | Does a neural expert add complementary information? |
| E10 | Cross-fitted blend and uncertainty-aware fallback | Can complementary errors improve robust generalization? |

E01–E03 each start as separate ablations; evaluate their interaction only after individual results are understood. Avoid an unidentifiable submission that changes all three simultaneously.

**Transfer expert.** Fit a regularized low-rank/ridge residual model and a LightGBM calibration model to cross-context pairs. Predict both a pseudobulk effect representation and per-gene log fold changes. Inputs include source effects, source depth and uncertainty, cross-source agreement, target-context expression, module similarity, and protocol annotations. Calibrate weights on held-out contexts. Keep separate representations because pseudobulk-normalized effects and means of cell-normalized expression are not interchangeable.

**Response calibration.** Predict responding-gene probabilities, probability of positive versus negative direction, effect magnitude with uncertainty, and a distribution over response-set size at the challenge sampling regime. Train these on downsampled public perturbations and controls, including real weak/null responses. Use proper probability calibration and a depth-aware count model. Choose operating points using the complete six-metric score. Never set every perturbation to a fixed top-N response or assume the unseen challenge calls hundreds of genes for every target.

**Missing-target expert.** Fit a compact MLP/ridge head over target embeddings, pathway/complex membership, and context features. Learn embeddings or reductions only within allowed training folds. Use this model where direct signatures are absent; if uncertainty is high, shrink toward a learned generic response appropriate to the context. Test this explicitly on held-out targets. Do not silently return a zero vector as the only fallback.

**Neural expert.** Audit usable STATE weights, feature axes, training provenance, license, and inference interface first. Start with frozen features plus a small residual adapter, then limited fine-tuning if the pilot helps. Use bf16 where supported, batched/sharded inputs, and profiling to remove data stalls. Measure examples per second and actual memory rather than assuming a utilization target guarantees training time. Give the first neural pilot at most 48 local GPU-hours. Scale only if it passes the promotion gate or a cross-fitted blend does. [STATE repository](https://github.com/ArcInstitute/state)

**Ensemble.** Blend latent effects and calibrated uncertainty before generating cells. Fit nonnegative weights summing to one using out-of-fold predictions, regularized toward global weights. Permit context-dependent weights only through features available from controls and reference evidence, with held-out benefit. Re-score the generated blend: Jaccard, BH significance, and ranking make output scores nonlinear. Never assume averaged component scores predict the ensemble score.

## 7. Generate faithful cells and measure what was emitted

Replace the current generator with a baseline-conditioned count model that predicts means, dispersion, and cell-state mixture where evidence supports them. Start with an empirical-Bayes negative-binomial model conditioned on sampled cell-state/depth features; allow positive means for technical zeros. Preserve covariance through baseline cell-state factors or latent residuals rather than independently drawing every gene from one global mean.

Predict target relative expression from baseline rates and learned effects, enforce normalization coherently, and sample library sizes from a calibrated depth distribution. Recompute both scorer-relevant transforms from the emitted cells. Use independent reproducible draws per target. Include a biologically reasonable on-target response learned from source data: even when that gene is excluded from a metric, its counts can affect normalization of other genes.

Compare the learned generator with the original bootstrap on identical effect predictions. The model should explain changes in zero rates and dispersion from public training data. Do not reduce variance purely to force p-values across a threshold, or emit duplicated deterministic cells to manufacture statistical confidence.

A maximum two-step generation/calibration loop may correct discrepancies between predicted and realized normalized means, response probabilities, and distributional properties. Its tuning controls are disjoint from evaluation controls. Parameters must remain within ranges learned from public data and pass held-out evaluation; the loop must not force an arbitrary intended significant set to appear.

Acceptance checks: positive and negative effects, zero-heavy genes, weak/null perturbations, extreme library sizes, target exclusion, and induced expression; measured mean/variance and normalized effects match the specified model within Monte Carlo tolerances; output shape and labels are exact. Estimate tolerances from repeated model draws rather than demanding an unattainable fixed Jaccard of 0.90 between desired and noisy observed DE sets.

## 8. Implement an experiment factory

Extend the existing package without another restructure. Supply a real CLI entry point: the current project declares `vcc26.cli:app`, but that module is absent in the inspected tree. Use configuration-driven stages:

`ingest → summarize → fit → predict-effects → generate → evaluate → package`

Minimum shared interfaces:

- A dataset manifest records source checksums, axes, context/study groups, and training/visible-control/evaluation-control splits.
- An effect artifact records target/context identifiers, gene axis, pseudobulk effects, LFC, uncertainty, response probabilities, coverage masks, and producing model/config hashes.
- A run record stores parent/hypothesis, code and data identities, split, seed, model settings, timings, peak memory, metric matrices, and keep/kill/next decision.
- A packaged entry manifest binds the prediction content, CLI validation output, model artifact, official panel/axis checksums, and eventually its submission ID and score response.

Keep existing CSV/journal history; add richer Parquet or JSON artifacts alongside it. Cache summaries and out-of-fold predictions so shrinkage, reference weighting, and blend trials avoid rebuilding raw-cell data. Stream generation to disk in target/context blocks. Fail early on missing mappings or controls, resume only completed matching blocks, and retain a recoverable champion artifact.

Daily operating loop:

1. Review overnight results, jobs, storage, and public announcements.
2. Write three to five ranked hypotheses with expected gain, decisive test, runtime, and stop condition.
3. Run CPU summary screens while the GPU runs one memory-heavy job.
4. Promote the best survivors to exact scoring; record failures as results.
5. Prepare a concrete submission candidate only when it tests a meaningful hypothesis or improves the champion.
6. Give Bill a short daily report: champion, six-metric changes, completed experiments, next jobs, budget used, and any prepared entry needing approval.

Aim initially for 500–1,500 cheap configuration evaluations and 40–100 exact candidate evaluations over the remaining campaign, subject to measured runtime and data quality. These are capacity targets, not obligations. An evaluation can cover multiple contexts and take longer than one run. Count decisions and held-out improvement alongside run counts.

Allocate normal GPU time approximately 60% to evaluation/generation and core transfer work, 25% to neural experiments, and 15% to rehearsal and recovery. Temporarily prioritize validation repairs during week one. Keep one high-memory job active, target less than 48 GiB process RAM, and preserve at least 200 GB free disk. Schedule pruning of reproducible intermediates only after verifying their replacements; preserve source manifests and promoted models.

Split the US$500 cloud envelope into at most $100 for a timed pilot, $300 for a demonstrated winning workload, and $100 for final recovery. These are budget allocations, not provider price quotes. Before rental, calculate full cost from current GPU, storage, transfer, and idle charges. Require a checkpointed local pilot with an estimated score improvement per dollar; enable automatic job shutdown and spend limits. Larger budgets should add independent data/model experiments and confirmations before simply increasing model size.

Stop a direction after three adequately powered, informative failures unless a specific new diagnosis changes the hypothesis. A complex model that cannot beat the compact baseline after its pilot returns to the backlog. If same-study gains disappear on held-out studies, redirect effort to batch robustness. If broad transfer remains weak by September 24, spend the next week on context conditioning and missing-target coverage rather than more generator tuning.

## 9. Leaderboard use and final-entry runbook

Assuming today's two slots are used, September 9 through October 21 offers up to 86 further validation submissions under the current rule. Unused quota does not bank. Use one slot for the best supported improvement and the other for a high-information ablation when ready. Do not submit noise merely to exhaust the allowance.

For each entry, freeze a candidate manifest, complete local packaging checks, obtain Bill's existing per-entry approval, submit through the production CLI, and record the terminal response. No experiment bypasses team limits. Store both the latest uploaded entry and the independently selected champion: the public board shows a team's latest validation entry, so an exploratory upload can lower the displayed rank.

Compare leaderboard changes with local changes by metric and hypothesis; estimate their relationship only after enough paired experiments. Absolute scores across different contexts are not parity targets. If board and local results disagree repeatedly, inspect source coverage, response-regime mismatch, controls, and generator behavior before selecting new hyperparameters from the board alone. Keep snapshots for planning, but do not infer competitors' architectures from model names.

Final sequence:

- **By October 15:** reproduce a full three-context, 360,000-cell submission from pinned inputs; measure total generation, packaging, upload, and scoring time. The initial goal is under 12 hours for local generation and packaging; revise only from measured evidence.
- **By October 21:** freeze the model-selection protocol, ensemble recipe, fallback behavior, environment, and supported adaptation steps. Complete methods and provenance drafts.
- **October 22–23:** acquire D/E/F and the final target panel, validate manifests, recompute allowed control features and source coverage, and generate a valid conservative entry. Submit with Bill's approval within 24 hours if the measured pipeline and release time permit.
- **October 24–November 1:** use only the prevalidated adaptation procedure. Any model revision still needs external held-out evidence; hidden final outcomes cannot guide tuning. Re-run sensitivity and independent-seed checks on final controls without inventing ground truth.
- **November 2–3:** choose the single champion from the frozen selection process; regenerate and verify the complete artifact and fallback.
- **November 4:** submit the intended final champion, confirm receipt and terminal acceptance/status, and record its checksum and entry ID. Preserve it as the last accepted final entry.
- **November 5:** recovery buffer for a documented defect or failed upload, not speculative experimentation. Monitor completion before 23:59 UTC. A last-minute weaker replacement would supersede the champion.

## 10. Calendar and decision gates

| Dates | Required result | Decision gate |
|---|---|---|
| Sep 8–11 | Control separation, deterministic runs, cache correctness, baseline audit | No major training before validation is trustworthy |
| Sep 12–17 | Orion fusion, Feng import, full-effect transfer, generator comparison | First gains survive multiple unseen contexts |
| Sep 18–24 | Learned context transfer, response calibration, missing-target baseline | Positive robust overall performance; diagnose any continuing zero MSE |
| Sep 25–Oct 1 | KOLF/full-gene data pilot, compact neural expert | Admit data/models only for independent gain or useful ensemble contribution |
| Oct 2–8 | Ensembles, three-seed checks, study-shift audit | Beat the strongest single model on untouched holdouts |
| Oct 9–15 | Hardening, ablations, full dress rehearsal | Full entry rebuild and recovery complete |
| Oct 16–21 | Final method selection and documentation | Freeze adaptation and selection before test release |
| Oct 22–Nov 5 | Execute final runbook | Accepted champion remains the last final entry |

This calendar prioritizes deliverables rather than promising rank on a specific date. Once competitive, continue attacking the weakest supported metric and the largest uncovered target/context stratum. Increase effort where marginal held-out gains remain positive; preserve room for a qualitatively different model when refinements plateau.

## 11. Tests and completion criteria

Meaningful regression tests are required for the parts that can invalidate an entire campaign:

- Gene-axis and target mapping: reordered, duplicated, absent, and aliased genes; full output-axis checks.
- Control isolation: no prediction access to evaluation controls or held-out perturbation outcomes; duplicated studies grouped correctly.
- Reproducibility: different Python processes, target order, interrupted/resumed generation, and cache invalidation produce expected identical or changed content.
- Count fidelity: activation from technical zeros, up/down changes, normalization effects, integer/finite/nonnegative counts, sparse-entry and depth limits.
- Scoring: direct CLI parity, all six metrics present, correct reference-scale column, version/digest mismatch rejection, and no accidental averaging across an incomplete metric set.
- Model generalization: missing source targets, weak/null responses, dissimilar contexts, varying depth, incomplete gene coverage, and uncertain context identity.
- Submission recovery: `vcc prep --dry-run`, packaging/checksum verification, resumable upload procedure, one-entry-in-flight guard, and correct final-entry designation.

Operational completion means a validated final champion is accepted before the deadline, its complete provenance and method description are ready, and no later entry accidentally replaces it. Scientific success during development means improvement survives unseen contexts and studies. Competitive success is first place when Arc publishes final results; until then, no local or validation result establishes victory.

## 12. First implementation session

The first 48 hours are an ordered continuation of Claude's campaign:

1. **E00, first day:** record source/config hashes; repair stable seeds and cache identity; split H1 controls; rerun the control bootstrap and unchanged v0 through the official scorer. Keep software correctness separate from whether the new baseline improves or decreases numerically. Inventory already-downloaded HEK293T files while light CPU work runs.
2. **E01, first day into second:** hold the generator and GWPS source fixed; compare significance-gated and full-effect transfer at shrinkage 0.5, 0.7, and 0.9. These six configurations isolate the censoring hypothesis. Rank with the existing fast diagnostics, then score the baseline and strongest candidates exactly on the corrected fixture. Save coverage, effect magnitudes, call counts, and all six metrics; more calls alone do not establish improvement.
3. **E02, second day as runtime permits:** add available HCT116 evidence to the strongest E01 settings, then test on additional held-out contexts. Exclude every held-out context and its related screens from reference inputs. Process HEK293T in the heavy-job queue, without overlapping a memory-intensive evaluation.
4. **Generator experiment, next controlled comparison:** test the corrected count model using fixed predicted effects. Separate evidence-model gains from generation gains before combining them. Add a compact learned baseline and the larger response-calibration model after this comparison is reproducible.
5. **Submission decision:** package the strongest supported candidate only after independent-context checks. Prepare a second entry only when it addresses a distinct unresolved hypothesis. Bill approves each concrete entry; do not promise positive scores for an untested v2 or reserve the next day's quota for variants that are not ready.

If a step exceeds the estimated day, finish its acceptance checks and shift subsequent work. During this interval, newly located external datasets are metadata/pilot tasks rather than prerequisites for learning from existing data.

The next daily report should contain the corrected baseline matrix, control-disjointness proof, source target/gene coverage, measured runtimes, and the highest-value next experiment. That is the foundation for iterating quickly enough to have a credible shot at first place.
