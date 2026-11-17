# Leaderboard and competitor intelligence — 2026-10-02

Checked at **2026-10-02 05:03 UTC**. This is a read-only public-source review. No prediction,
submission, production code, private account, Discord, or X account was accessed or changed.

## Decision summary

The current top three do **not** disclose their methods. Their leaderboard `description` fields are
all null, and searches by exact team/model identifiers found no public implementation. It is not
evidence-based to say that the top three use carrier cells, AtlasShift, a particular source mix, or
any other named architecture.

There is, however, one concrete resource difference for the leader. Illumina publicly says its
Billion Cell Atlas has already sequenced 376,980,623 cells and is designed to perturb 20,000 genes
in both directions across 250 disease-relevant contexts. Three of the six Illumina AI team members
are authors of the 2026 abstract *AI and drug discovery with 100 million cells of genome-wide
Perturb-seq*. This does not prove that `iCell` used proprietary Illumina data, but it establishes
access to a scale and context diversity that our public-source atlas does not have.

What the scores establish is stronger and less convenient: all three recover a much more accurate
target-specific response direction than we do, in both the pooled and DE channels. The pooled gap
is the largest, but it is not merely an emission-scale problem. The best public dual-moment atlas
transfer entry improves raw MSE substantially yet remains far behind the top three.

The highest-value next experiment is therefore:

1. replace the extreme-carrier implementation with the public distributed depth-tilt decoder;
2. predict the pooled effect **directly in scorer space** from source pseudobulks rather than using
   `bulk_lfc = alpha * cell_lfc`;
3. allocate pooled amplitude by independently measured cross-source agreement while leaving the
   DE profile/calls fixed;
4. run this as a controlled local factorial before one isolated board probe.

## Live standings

The official board returned **1,269 scored teams**. Our displayed entry is `Bill M`, not the
unrelated `OPUS-Cell` team.

| rank | team | overall | scaled PDS | scaled MSE | scaled NMAE | scaled FID | scaled reach | scaled Jaccard | submissions |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | Illumina AI (`iCell`) | **0.429045** | 0.881625 | 0.672602 | 0.356834 | 0.181357 | 0.427898 | 0.053956 | 59 |
| 2 | cqawesome (`m0952x`) | **0.328476** | 0.834030 | 0.451604 | 0.287866 | 0.082955 | 0.288897 | 0.025504 | 82 |
| 3 | Testh (`test`) | **0.306052** | 0.803801 | 0.434173 | 0.246959 | 0.052111 | 0.283163 | 0.016106 | 46 |
| 266 | Bill M | **0.163960** | 0.646049 | 0 | 0.132087 | -0.001772 | 0.206004 | 0.001394 | 13 |

There are now **50 teams above 0.235**. The top three's public method descriptions are all empty.
Their public team metadata identifies Illumina AI's six members, Chenxi Qiu for cqawesome, and
Hikaru Sugimoto / Hisahiro Ikari for Testh, but does not expose a technical method.

Raw members show what the top three share:

| team | PDS, higher better | MSE, lower better | NMAE, lower better | FID | reach | Jaccard |
|---|---:|---:|---:|---:|---:|---:|
| Illumina AI | **0.8972** | **0.3491** | **0.7859** | **0.5659** | **0.4573** | **0.0505** |
| cqawesome | 0.8761 | 0.5588 | 0.8267 | 0.5374 | 0.3353 | 0.0400 |
| Testh | 0.8621 | 0.5753 | 0.8515 | 0.5280 | 0.3301 | 0.0364 |
| Bill M | 0.7920 | 5.1087 | 0.9202 | 0.5118 | 0.2616 | 0.0309 |

Every top-three entry beats us on every raw member. Against Illumina, the scaled-MSE gap contributes
0.11210 overall points, **42.3%** of the total 0.26508 deficit. PDS contributes 0.03926, NMAE
0.03746, reach 0.03698, FID 0.03052, and Jaccard 0.00876. MSE is the largest single problem, but
matching Illumina's MSE alone would lift us only to 0.27606, still below rank 3.

Historical snapshots also argue against a one-knob explanation. Illumina's 29 September to 1
October update improved raw MSE, NMAE, fidelity, reach, and Jaccard while PDS was nearly flat;
cqawesome's 10 September to 30 September gain improved all six. This is consistent with broad or
multi-channel optimization, but it does not identify their architecture.

Source: [official leaderboard](https://virtualcellchallenge.org/leaderboard). Snapshot SHA-256:
`1af3eb2d8aa3795c9381741a25119bd031b3c5fc2698dc4823e01f7549af3541`.

## The leader's documented data advantage

The public [Illumina Billion Cell Atlas page](https://www.illumina.com/areas-of-interest/genomics-in-drug-development/cell-atlas.html)
reports **376,980,623 cells sequenced**, seven petabytes generated, and a design spanning 20,000
genes × two perturbation directions × 250 disease-relevant human contexts. Access is offered
through partnerships and secure services rather than a public download.

Crossref records the 2026 abstract
[*P588: AI and drug discovery with 100 million cells of genome-wide Perturb-seq*](https://doi.org/10.1016/j.gimo.2026.104079).
Its authors include **Eyal Ben David, Atreyo Pal, and Aniketh Janardhan Reddy**, all named on the
current Illumina AI leaderboard team. This author overlap and employer-owned atlas are confirmed;
use of the atlas in `iCell`, exact cell-line overlap, preprocessing, and model architecture are
not disclosed.

This is the strongest evidence-backed answer to “what does #1 have that we do not?”: potentially
orders of magnitude more direct perturbation supervision across many contexts. It is also
consistent with the score pattern—high pooled directional accuracy and improved DE direction—not
just an optimized renderer. For cqawesome and Testh, no analogous public data or method disclosure
was found.

## What public high-scoring methods actually disclose

These are lower-ranked public entries, not claims about the top three.

### AtlasShift: the important implementation correction

The MIT-licensed [AtlasShift repository](https://github.com/kaipengm2/Virtual-Cell-Challenge-2026)
at commit `d24ce4f` combines K562 GWPS, X-Atlas HCT116 and HEK293T, VCC-2025 H1, and CD4 data. It:

- estimates two source representations independently: ordinary per-cell `log2fc` and pooled
  `bulk_delta = log1p(50000 * p_pert) - log1p(50000 * p_ctrl)`;
- subtracts each source's common response across targets;
- uses separate amplitudes for the DE and pooled channels (0.6 and 0.3 in the public recipe);
- applies a promoter-neighbour down-regulation prior;
- solves both requested moments over all 400 cells with alternating column scaling and a
  **continuous depth-correlated tilt**, then repairs integer row depths and column totals exactly.

It does **not** use a few high-depth carrier cells. That distinction matters: Claude's current
implementation puts roughly 42–58% of all counts into 16/400 cells, while AtlasShift distributes
the moment constraint over realistic template depths.

The current linked board entry, `AtlasShift-NoiseMatchedK3`, is rank 211 at 0.180419 with raw MSE
0.8942 and raw PDS 0.8239. The repository README still quotes an older 0.154562 result, so the
board entry includes an undisclosed later variant. AtlasShift establishes that direct
scorer-space effects plus distributed dual-moment decoding work; it does not explain top-three
performance.

### Highest useful described board patterns

- Rank 23, William, 0.253721: eight source families and per-target pooled amplitude
  `A^0.75 * m^-0.75`, where `A` is cross-source directional agreement and `m` debiased source
  magnitude, energy-normalized and clipped to `[0.5, 2]`. Its raw PDS/MSE are 0.8476/0.6542.
- Rank 134, binbin, 0.206390: four direct-response sources, James-Stein shrinkage, source
  common-mode removal, context-conditioned transfer gain, and a solver targeting the MSE
  sampling-refund budget.
- Rank 184, Lin Jiaen, 0.192559: a response-memory plus small trained virtual-cell model with
  separate pooled/DE heads and scorer-matched InfoNCE, relative-MSE, L1, sign, and DE losses.
- Rank 233, ASK SATHVIK, 0.174487: explicitly describes AtlasShift transfer with dual-moment cells.

The common public pattern is separate pooled and DE prediction, direct response evidence from
several screens, source-common-mode removal, and scorer-aligned confidence/amplitude calibration.
The best fully described entry is still 0.175 points below Illumina, so none of these ingredients
alone is the missing answer.

## Corrections to the Claude handoff

1. **The top-three method claim is unsupported.** Their descriptions are null. Public notes from
   lower-ranked teams are useful hypotheses, not evidence of what Illumina/cqawesome/Testh do.
2. **AtlasShift is not a carrier-cell method.** It uses a distributed depth tilt across all cells.
3. **Our carrier path does not yet predict an independent pooled response.** In
   `scripts/emission_probe.py`, `bulk_lfc` is the same LFC matrix multiplied by `bulkalpha`. The
   public implementation instead estimates `bulk_delta` directly from count-summed source
   probabilities in the scorer's own transform.
4. **The completed H1 sweep is modestly positive at 0.55, not wholly negative.** `dual055` scores
   0.126245 versus production 0.124156, a +0.002090 one-seed/one-fixture result. Its scaled MSE
   remains zero; raw MSE is 1.4109 versus 3.0467. At bulk alpha 0.25 raw MSE falls to 0.9911 but
   overall falls to 0.120940. This confirms a real pooled lever and a real channel tradeoff, not a
   submission-ready winner.
5. **Dual-moment emission cannot substitute for effect accuracy.** Public AtlasShift reaches raw
   MSE 0.894, whereas all top three are at 0.349–0.575. The remaining gap requires a better
   target-specific pooled direction, not another global alpha sweep.
6. **The largest known difference may be data, not code.** Illumina owns a hundreds-of-millions-of-
   cells Perturb-seq program spanning hundreds of contexts, and half the `iCell` team appears on
   its 100-million-cell atlas abstract. Any plan that assumes a renderer trick alone will erase
   that supervision gap is not credible.

The official scorer supports this reading. PDS and MSE consume group-summed, normalized profiles;
MSE is a panel-wide ratio with a capped jackknife correction. The four other members come from
per-cell Wilcoxon DE results. See the [official VCC 2026 metric specification](https://github.com/ArcInstitute/cell-eval2/blob/main/docs/vcc2026_metrics/vcc2026-metrics.md).

## Highest-value experiments

### E1 — distributed decoder parity test

Port AtlasShift's `dual_moment_counts` under its MIT license with attribution. Compare production,
the current 16-carrier decoder, and distributed depth tilt using identical desired moments and
effects. Test pooled alphas 0.45/0.50/0.55/0.60/0.65 over at least two seeds and two held-out
contexts. Record achieved pooled and unweighted moments, actual MSE budget/claim, final row-depth
distribution, DE-call counts, and all six members. This judges the decoder rather than extreme
carrier artifacts.

### E2 — direct scorer-space pooled estimator

For each source, estimate `bulk_delta` from pooled counts with matched controls and the official
`log1p(50000*p)` transform. Remove the source-wide common response using non-panel targets, exclude
cis coordinates from the centering estimate, and combine source families only on measured genes.
Keep the incumbent cell-LFC and call head frozen. This is the major public technique our current
`bulkalpha` experiment does not test.

Controls: no common-mode removal, shuffled target rows within source/batch, and deriving bulk from
LFC as today. Promotion requires held-out-study cosine/MSE improvement without PDS loss.

### E3 — agreement allocation in the pooled channel only

Reproduce William's disclosed amplitude rule as a preregistered hypothesis:
`w_t = clip(A_t^0.75 * m_t^-0.75, 0.5, 2)`, then energy-normalize across targets. Apply it only to
the pooled moment. Per-row positive scaling preserves each PDS query direction, while MSE can spend
energy on targets whose independent screens agree. Compare against equal amplitude, random
allocation, inverse agreement, and agreement alone. Use the actual emitted group sums, not ideal
vectors, in evaluation.

### E4 — one isolated board probe only after E1–E3

If the distributed decoder and direct bulk estimator pass local gates, freeze the predictor and DE
channel and submit exactly one pooled-channel change. Because the service is deterministic, that
entry gives a clean causal measurement. Do not mix new sources, calls, and decoder in the same
first probe.

### E5 — matched-context release watch

The inferred validation contexts are Jurkat, HeLa, and CAL33; exact-line perturbation evidence
would be more valuable than another global source average. The public
[X-Atlas/Pisces page](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Pisces/tree/main)
still has only `.gitattributes`, `LICENSE.md`, and `README.md`, `usedStorage: 0`, last modified
2026-03-25. [X-Cell](https://github.com/Xaira-Therapeutics/X-Cell) still says model weights and
inference code are coming soon and is CC BY-NC-SA 4.0. Monitor, but do not plan a run or claim
availability until real files and competition-compatible rights exist.

### E6 — treat context diversity as the strategic bottleneck

Illumina's documented asset suggests that the winning regime may be many-context direct
supervision, not more depth in the same K562/HCT116 families. Rank every new public/proprietary
candidate by independent contexts and actual challenge-target responses—not cell count alone.
Prefer a source that adds Jurkat/HeLa/HNSCC-like context coverage or replicated non-essential
targets over another correlated K562 screen. If a lawful data partnership is available, its value
is likely higher than another week of global scale or emitter sweeps. This is a strategy inference,
not a claim about `iCell` internals.

## Rules boundary

The current rules allow public or proprietary experimental results for training/fine-tuning, but
forbid submitting experimental or literature results directly or using them to revise model
predictions. They also forbid unauthorized access and manipulation of the challenge. Finalists
must disclose datasets, processing, models, non-learned components, and training/adaptation/
inference at a high level. A deterministic moment decoder is defensible as an inference component
when it faithfully realizes model-predicted moments; it must not encode hidden experimental
outcomes. There are at most two entries per UTC day, and only the last final entry counts.

Source: [official challenge rules](https://virtualcellchallenge.org/rules), revised 2026-09-16.

## Public sources checked

- [Official leaderboard](https://virtualcellchallenge.org/leaderboard)
- [Official VCC 2026 metric specification](https://github.com/ArcInstitute/cell-eval2/blob/main/docs/vcc2026_metrics/vcc2026-metrics.md)
- [Official challenge rules](https://virtualcellchallenge.org/rules)
- [AtlasShift public implementation](https://github.com/kaipengm2/Virtual-Cell-Challenge-2026)
- [Open zero-shot transfer study and current leaderboard results](https://github.com/MMatinGerami/zero-shot-perturbation)
- [Open transferability study](https://github.com/yashnil/virtual-cell-generalization)
- [X-Atlas/Pisces release page](https://huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Pisces/tree/main)
- [X-Cell model repository](https://github.com/Xaira-Therapeutics/X-Cell)
- [Illumina Billion Cell Atlas](https://www.illumina.com/areas-of-interest/genomics-in-drug-development/cell-atlas.html)
- [Illumina 100-million-cell Perturb-seq abstract](https://doi.org/10.1016/j.gimo.2026.104079)

Uncertainty statement: the top-three techniques remain unknown. All architectural attributions in
this report are limited to entries or repositories that explicitly disclose them.
