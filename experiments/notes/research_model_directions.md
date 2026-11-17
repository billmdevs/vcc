# VCC 2026: ranked model directions after the 2026-10-02 audit

## Executive decision

The next move should **not** be another unconstrained biological model or a blind source average. The highest-value experiment is a **distributed dual-moment count decoder**: independently specify the group-summed profile used by PDS/MSE and the per-cell marginal signal used by the four DE metrics, while preserving realistic observed library depths across all 400 cells. Follow it with a clean multi-source factorial in which the two decoded moments are held fixed.

This recommendation comes from three facts:

1. The official scorer has two fundamentally different observation paths: PDS and corrected MSE consume group-summed counts, while direction fidelity, direction reach, Jaccard and LFC NMAE consume a per-cell Wilcoxon DE table. It does not directly reward realistic multivariate covariance. [Official metric specification](https://github.com/ArcInstitute/cell-eval2/blob/main/docs/vcc2026_metrics/vcc2026-metrics.md)
2. Our public-board MSE ratio is about 5.11, versus 0.35 for the leader and roughly 0.56--0.58 for ranks 2--3 in the saved 2026-10-01 public leaderboard snapshot. Our other metric members are materially closer. The immediate deficit is therefore group-summed calibration, not only DE-gene discovery.
3. The current carrier implementation separates the two targets in principle, but puts roughly 42--58% of total mass into only 16 extreme-depth cells in the H1 checks. This is an unnecessarily sharp and composition-distorting solution. A public MIT implementation, AtlasShift, demonstrates an iterative proportional-fitting-style decoder that distributes the two constraints over realistic depths instead. [AtlasShift repository](https://github.com/kaipengm2/Virtual-Cell-Challenge-2026)

No public evidence establishes what the current top three teams actually do: their method-description fields are empty in our saved snapshot. Claims below are about the best **described** entries and public repositories, not reverse-engineered claims about the leaders.

## What the scorer actually rewards

For each target/context, the submission contains exactly 400 raw-integer cells over 18,533 genes. PDS and MSE operate on pooled/group-summed profiles. Four remaining components are derived from univariate per-gene Wilcoxon statistics and log-fold changes. The target gene is excluded, and panel genes are additionally excluded from PDS. The official data were collected with a common Flex protocol, 400 cells per perturbation, about 20k median UMI, and targets selected for strong on-target reduction. [Challenge launch](https://arcinstitute.org/news/virtual-cell-challenge-2026) and [data-quality description](https://arcinstitute.org/news/behind-the-data-virtual-cell-challenge-2026)

The implication is important: a full covariance model, diffusion model, or adversarially realistic cell generator has little direct scoring value unless it improves one of these exact sufficient statistics. Cross-gene dependence matters only indirectly through depth, normalization, compositional coupling, and the induced univariate rank tests. A small constrained decoder that matches the two scored moments is more promising than a costly generic distribution model.

## Evidence from this repository and the public board

Current production is a hybrid of K562 GWPS, X-Atlas HCT116 and donor-adjusted T-cell effects, with confidence weighting, scale 0.9, trans cap 3, push 0.6, tail 0.05 and grade 0.9. Its public score is 0.16396. The saved board members are approximately PDS 0.792, MSE 5.109, NMAE 0.920, fidelity 0.512 and reach 0.262. The leading score in that snapshot is 0.42895, with PDS 0.897 and MSE 0.349.

Claude's uncommitted carrier decoder in `src/vcc26/emit.py` is a useful structural advance, but the H1 results do not yet justify a submission:

| decoder | local overall | PDS | MSE member |
|---|---:|---:|---:|
| production | 0.12416 | 0.7947 | 0 |
| carrier, bulk alpha 0.25 | 0.12094 | 0.7648 | 0 |
| carrier, bulk alpha 0.40 | 0.12307 | 0.7901 | 0 |
| carrier, bulk alpha 0.55 | 0.12625 | 0.7966 | 0 |

The +0.0021 at 0.55 is weak and the extreme carrier mass is a confounder. It does not refute moment separation; it says the decoder should be improved before the hypothesis is judged.

The strongest described board entry in the saved snapshot is `transfer-protocol-v18a` at about 0.242. Its note reports multi-source effects, dispersed emission columns, and separate rank-class DE-amplitude calibration in which the pooled moment remains unchanged. Other described entries mention source common-mode removal, control-tilted pseudobulk, target-expression/GO gates and dual-moment emission. These descriptions are hypotheses to reproduce under controlled local evaluation, not proof of causality.

Past repository experiments also prevent us from repeating dead ends:

- Naive target-neighbour pooling collapsed between-target retrieval/PDS.
- Global shrinkage, top-k sparsification, generic covariance transport, ESM-only residuals, direct factor models, simple cross-screen linear translation and several direct KOLF/VIPerturb/LINCS/PerturbAtlas augmentations failed locally.
- Source centering was tried, but inside a wrapper that also changed calls and used a broad nonsignificant-effect set. It was not a clean test of study-wise common-response subtraction.
- Some extra sources were rejected while the old emitter's MSE member remained clamped at zero. They deserve one controlled re-test only after the moment decoder is fixed.

## Ranked experiment program

### 1. Replace extreme carriers with a distributed dual-moment decoder

**Priority:** immediate. **Cost:** about 0.5--1 engineering day plus the existing local evaluation runtime. **Expected value:** highest.

Implement an optional `dual_ipf` path in `src/vcc26/emit.py` (or a new `src/vcc26/moment_emit.py`) based on the MIT-licensed AtlasShift `dual_moment_counts` algorithm, retaining attribution. The decoder should accept:

- `cell_lfc`: the desired unweighted per-cell CPM/log-ratio moment;
- `bulk_lfc`: the desired depth-weighted group-sum moment;
- 400 realistic template depths sampled deterministically from the context controls;
- the existing panel, calls, push/tail and count constraints.

Use alternating column rescaling and depth-dependent tilting to solve the two moment constraints over all cells; project an infeasible bulk target to the nearest feasible bound; then use exact largest-remainder rounding/repair to preserve each row depth and group gene totals. Do not manufacture 1e6-depth outliers.

Factorial:

| factor | levels |
|---|---|
| decoder | production; current carrier; distributed IPF |
| pooled alpha | 0.40; 0.55; 0.70 |
| per-cell amplitude | production; rank-class transform |
| depth templates | observed controls; stratified depth quantiles |

The rank-class transform should begin with the public described setting as a hypothesis, not a copied optimum: shrink the largest absolute cell-LFC ranks, mildly expand the low/middle ranks, and leave `bulk_lfc` unchanged. Search a small regular grid rather than one magic pair.

Hard checks before metric evaluation:

- exactly 400 cells, nonnegative integer counts, row sum at most 1e6;
- no emitted depth above the observed-control high tail unless explicitly justified;
- relative error below 1e-3 for feasible pooled and unweighted moments;
- target/call sparsity unchanged from the selected predictor;
- between-target cosine/retrieval does not collapse.

Evaluate on at least H1 and the strongest available held-out source/context bundle, with two deterministic depth assignments. Promotion gate: mean local overall improvement at least 0.005, no PDS reduction greater than 0.005, and no gain that exists only in one seed/context. H1's zero MSE member means it is insufficient by itself.

Implementation path: extend `scripts/emission_probe.py` for `--decoder dual_ipf`, add a small `scripts/dual_moment_campaign.py`, and serialize achieved-versus-requested moment diagnostics alongside scores.

### 2. Re-run source expansion under fixed decoded moments

**Priority:** second. **Cost:** 1--2 days using existing matrices. **Expected value:** high if the decoder exposes previously hidden pooled gains.

Freeze the winning decoder and both requested moment magnitudes. Then run a source-family factorial instead of adding everything at once:

1. K562 + HCT116 + donor-adjusted T cells (current core).
2. Core + HEK293T.
3. Core + H1/KOLF/iPSC-family data.
4. Core + HEK293T + iPSC family.
5. Only if locally available and license-compatible, add HipSci-like sources as their own family.

Weight **families**, not files, equally so that duplicated studies do not dominate. Within a family, use empirical-Bayes shrinkage from guide/batch replication and matched-control variance. Preserve the same RMS for `bulk_lfc` and `cell_lfc` across every arm, otherwise “more sources” is confounded with effect size.

Add a clean common-response factor with lambda in `{0, 0.5, 1}`. For each study, estimate the shared response from many non-panel perturbations, robustly remove that component from target effects, and restore target-specific RMS. Exclude cis effects and challenge-panel targets from shared-component fitting. AtlasShift uses study-wise common-response subtraction, making this an implementable public reference rather than a vague idea. Do not reuse the old broad `CenteredLibrary` experiment as evidence for or against this narrower design.

Decision diagnostics: held-out-source relative error, target retrieval/PDS, sign agreement, source-pair residual correlation, and whether each added family provides complementary rather than redundant error. Drop a family if it improves only the training-source mean.

### 3. Learn a bounded response-program adapter, not a full-vector predictor

**Priority:** third. **Cost:** 3--5 days on the available GPU after experiments 1--2. **Expected value:** medium-high but higher variance.

Keep the exact-target multi-source prediction `E0` as the anchor. Decompose source effects into target-specific residuals plus a small set of response programs. Learn only a bounded, context-conditioned adjustment in program space:

`E(context,target) = E0(target) + U * delta(context,target)`

where `U` is learned from non-challenge perturbations and `||U delta||` is capped relative to `||E0||`. Context features come from control expression/program activities. Target features should be genuinely multi-view:

- GenePT/text embedding;
- STRING and GO/Reactome connectivity;
- PROGENy/CollecTRI pathway and regulator scores;
- DepMap dependency/cell-line interactions where license-compatible;
- target expression and observed cross-source agreement/reliability.

This is materially different from the failed ESM-only residual and direct masked factor attempts: it anchors to measured exact-target effects, uses multiple complementary priors, and constrains the learned residual to response-program space.

Use leave-one-context-family-out and leave-one-study-out validation. The loss should combine replicate-normalized error, sign/DE calibration and an in-batch target-retrieval contrastive term, because PDS rewards discriminability as well as closeness. Checkpoint selection must exclude challenge-target performance in the held-out challenge-like context.

The biological rationale is supported by public primary work, but those results are not directly transferable claims. TxPert found that a basal-state encoder plus perturbation knowledge graph improved leave-one-cell-line-out prediction on K562, RPE1, HepG2 and Jurkat, with STRING among the strongest public graph choices. [TxPert paper](https://www.nature.com/articles/s41587-026-03113-4) and [code](https://github.com/valence-labs/TxPert). Scouter shows a lightweight control-profile plus GenePT target embedding can be competitive for unseen perturbations, supporting GenePT as one feature block rather than as the whole solution. [Scouter paper](https://www.nature.com/articles/s43588-025-00912-8) and [code](https://github.com/PancakeZoy/scouter).

Important license gate: the public TxPert code is under a Recursion non-commercial EULA. Do not import it into a prize submission without a license review. The model idea can be implemented independently from the paper.

### 4. Replace ad hoc confidence weights with hierarchical source reliability

**Priority:** fourth, and can be folded into experiment 3. **Cost:** 1--2 days. **Expected value:** medium.

Fit a small errors-in-variables/meta-analysis model with study-family and context-family random effects. Estimate reliability per `(source family, target, response program)` from guide replication, batch variation and cross-study agreement. Use reliability only as convex source weights, with a prior that pulls weak estimates toward equal family weighting.

This is not the previously failed p-adjusted-value weighting: p-values combine cell count and effect size and need not measure transferability. The validation target is out-of-study prediction. Replogle/VIP-style repeated perturbations and K562/HCT/HEK overlaps provide natural calibration sets. Promote only if reliability predicts held-out error and improves nested leave-family-out scores.

### 5. Prepare a selective matched-context ingestion path; do not wait for unreleased models

**Priority:** opportunistic/watch. **Current implementation cost:** low monitoring; potentially 1--2 days after release.

X-Atlas Pisces is unusually relevant: its paper reports 25.6 million cells over seven screens and 16 contexts, including HCT116, HEK293T, HepG2, iPSC and resting/activated Jurkat. X-Cell combines GenePT, ESM2, STRING, DepMap, JUMP and scGPT priors. [X-Cell preprint](https://www.biorxiv.org/content/10.64898/2026.03.18.712807v1), [model card](https://github.com/Xaira-Therapeutics/X-Cell/blob/main/MODEL_CARD.md), and [Pisces dataset page](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Pisces/tree/main).

However, as of this audit the Hugging Face dataset repository exposes only small metadata/readme material, the model card says weights/inference are coming soon, and public `predict`/`from_pretrained` paths are stubs. There is nothing actionable to download at scale today. When data appear, ingest only sufficient statistics for panel and non-panel calibration rather than the entire corpus; validate the CC BY-NC-SA terms for this competition; and test a matched Jurkat arm only for the context it improves. Do not hard-code the private test identities: our A/B/C identity mapping remains an inference from controls, not an organizer-confirmed label.

### 6. Stack only complementary errors, separately for bulk and cell channels

**Priority:** after multiple locally valid candidates exist. **Cost:** about 1 day. **Expected value:** medium.

Do not average model names. Save target-level residuals from every nested held-out fold, cluster candidates by residual correlation, and retain only complementary families. Learn nonnegative stacking weights in nested leave-context-family-out validation. Fit separate weights for `bulk_lfc` and `cell_lfc`, then decode once with experiment 1's solver. Re-normalize both channel RMS values after blending and require stable target retrieval.

This lets a conservative multi-source mean drive pooled calibration while a sharper rank-calibrated predictor drives the DE metrics, without conflating the two.

## What not to spend the next GPU week on

- A generic flow/diffusion/covariance generator without evidence that it improves the scorer's two moments and per-gene ranks.
- Another ESM-only target embedding or unconstrained full-vector foundation-model fine-tune.
- Naive target-similarity pooling, global shrinkage, or source-count expansion without fixed moment budgets.
- Hard-coded context identities or private-account scraping.
- X-Cell/Pisces downloads before actual data or weights are released.
- A leaderboard submission of the current carrier decoder based only on the +0.0021 H1 result.

Arc's open Stack foundation model may eventually be useful as a response-program or context-feature encoder, but its claimed zero-shot gains do not override scorer-aligned validation. Treat it as one optional feature source in experiment 3, not a replacement for the measured exact-target anchor. [Stack announcement](https://arcinstitute.org/news/foundation-model-stack)

## Recommended execution order and stopping rules

1. Implement and verify distributed dual-moment decoding.
2. Run the small decoder/rank-calibration grid on at least two held-out bundles.
3. With the winning decoder frozen, run the source-family/common-response factorial.
4. Build the bounded multi-view response-program adapter only if the first two stages plateau.
5. Fit channel-specific stacking only after complementary held-out residuals exist.

Every campaign should record requested and achieved moments, depth distribution, number of DE calls, between-target retrieval, all six official members, seed/context variance and source licenses. A direction is promoted only on repeated held-out improvement, not on one aggregate number. This program can materially improve the odds, but no honest local experiment can guarantee matching the current leader without public test labels.

## Sources audited

- [Official VCC 2026 launch and task description](https://arcinstitute.org/news/virtual-cell-challenge-2026)
- [Official cell-eval2 metric specification](https://github.com/ArcInstitute/cell-eval2/blob/main/docs/vcc2026_metrics/vcc2026-metrics.md)
- [Official VCC 2026 data-quality description](https://arcinstitute.org/news/behind-the-data-virtual-cell-challenge-2026)
- [AtlasShift public MIT implementation](https://github.com/kaipengm2/Virtual-Cell-Challenge-2026)
- [TxPert paper](https://www.nature.com/articles/s41587-026-03113-4) and [repository](https://github.com/valence-labs/TxPert)
- [Scouter paper](https://www.nature.com/articles/s43588-025-00912-8) and [repository](https://github.com/PancakeZoy/scouter)
- [X-Cell preprint](https://www.biorxiv.org/content/10.64898/2026.03.18.712807v1), [model card](https://github.com/Xaira-Therapeutics/X-Cell/blob/main/MODEL_CARD.md), and [Pisces dataset page](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Pisces/tree/main)
- Local public-board snapshot: `/home/billmdevs/vcc-data/campaign/20261001_blog_review/leaderboard_final.json`
- Local production config and scorer results: `/home/billmdevs/vcc-data/submissions/20260929_cap_grade/`

