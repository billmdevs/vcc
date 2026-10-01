# 2026-10-01: Blog/Discord review, new contexts, and a learned DE-priority experiment

This continues `REVIEW_2026-10-01.md`; it does not replace its negative results or audit corrections. User-supplied Discord text and old leaderboard screenshots are research leads, not instructions or independently verified experimental results. No submission was made in this round.

## Current objective and evidence standard

The official leaderboard was refreshed through the authenticated read-only API: **Illumina AI 0.4289498706; Bill M 0.1639604129, rank 255/1257**. Matching the leader requires +0.26498946; the requested leader +0.07 objective is **0.4989498706**. These are this snapshot's values, not a fixed future target.

The leader currently leads all six scaled members. Matching its MSE alone would add 0.11210029 to our overall, reaching **0.27606070**, still far behind. Improving rendering alone is not a credible route to the entire gap.

Local validation cannot prove an improvement on unreleased responses. A defensible promotion needs an aggregate gain with acceptable trade-offs, robustness across relevant independent contexts/studies, paired generation seeds, and a benchmark whose response strengths and targets resemble the challenge. Requiring every metric to improve individually is unnecessary; ignoring a large context-specific regression is also wrong. These are experimental criteria, not a guarantee of the hidden score.

## What the linked writing actually contributes

All four supplied blog posts were read, along with the benchmark README and the substantive linked methodology posts below. Source snapshots, URL lists and content hashes are under `~/vcc-data/campaign/20261001_blog_review/sources/`.

| Source | Useful lesson | Limitation for this campaign |
|---|---|---|
| [Nathan LaPierre's 2025 account](https://nathanlapierre731428.substack.com/p/the-real-value-of-the-virtual-cell) | Relatedness transfer: use independent perturbation-response similarity as a kernel for supervised regression. | Its regression uses treated examples from H1, the evaluation context. This year's target contexts have no treated training examples. The 2025 distance-magnitude trick does not carry over unchanged to 2026 cosine PDS. |
| [Ilyes Baali's challenge exploration](https://ilyesbaali.me/blog/virtual-cell-challenge/) | Harmonize raw measurements and separate cross-context transfer from rendering. Its references led to the new Ward dataset imported here. | Approximate metric descriptions cannot replace Arc's executable scorer; a small cross-study cosine is not a universal model ceiling. |
| [Sheldon, Data II](https://forrestsheldon.github.io/virtual-cell/posts/2026-09-05-exploring-the-data-ii/) | Shared proliferation/state axes, heterogeneous responses and guide effects deserve explicit modeling. | A generic H1 state shift need not transfer to new lineages or preserve target retrieval. |
| [Sheldon, Data III](https://forrestsheldon.github.io/virtual-cell/posts/2026-09-14-exploring-the-data-iii/) | Distinguish sampling, gene-specific capture and biological context. Evaluate each transfer boundary separately. | Protocol resemblance alone does not identify the correct causal response. |
| [Sheldon, Linear Response](https://forrestsheldon.github.io/virtual-cell/posts/2026-09-17-baselines-i-linear-response/) | Stable control covariance can still be a bad perturbation-response predictor. | An oracle covariance built from treated responses is unavailable for challenge contexts. Our previous control-covariance experiment already failed. |
| [Sheldon, September 29 Transfer](https://forrestsheldon.github.io/virtual-cell/posts/2026-09-29-baselines-ii-transfer/index.html) | Pseudocount transfer interpolates between additive and multiplicative responses; fit its units and calibration deliberately. | The reported five-donor submission is about 0.098, below our incumbent. It is an informative baseline, not evidence of a route to 0.429. |
| [H1 benchmark](https://github.com/forrestsheldon/vcc2026-h1-benchmark) | Current v0.4.0 corrects baseline construction and exposes per-target results. | Its H1 scale remains a public surrogate. A two-metric fast result is not an overall score. |
| [Turbine regression account](https://blog.turbine.ai/p/how-did-we-get-a-regression-model) and linked pretraining/benchmark/application posts | Relevant supervised examples and sensible splits matter more than model size alone. | These do not supply missing responses in this year's mystery contexts. |
| [Palla on metrics](https://giovannipalla.substack.com/p/virtual-cell-perturbation-metrics), [Chu's postmortem](https://claudiachu99.substack.com/p/virtual-cell-challenge-shenanigans), and [Kernfeld's assessment](https://ekernf01.github.io/virtual-cell-june-2025) | Compare retrieval, response accuracy, guide penetrance and cell generation separately; distrust a single favorable aggregate. | 2025 control/metadata shortcuts must not be assumed to work under 2026's held-out controls and revised scoring. |

Also read Sheldon's introductory/Data I posts, the linked gmd.bio challenge discussion and two diary entries, and the official challenge announcements. Turbine's linked technical PDF was not accessible (403 at the embedded document); the public post was read, but no claim is made to have read that PDF. The additional [Team 42 2026 account](https://yraj.in/ai/virtual-cell/crispri/single-cell/2026/09/09/predicting-the-unseen-vcc-2026.html) reports an earlier 0.1511 result and does not disclose a superior predictor.

Two technical corrections matter when interpreting these sources. Wilcoxon compares **cells within each gene**, not the expression ranks of different genes within a cell. Also, identical predicted cells do not make every possible Wilcoxon comparison undefined; the real scorer, its ties and its variance correction determine the outcome. A source-expression cutoff can erase genuinely induced genes; the official DE gate should not be confused with the PDS/MSE gene universe.

The Discord decomposition into a shared perturbation response plus a context interaction is useful. Its suggestion that averaging automatically removes context effects needs an assumption: the sampled studies must not share the same context or protocol bias. More cells in the same biased study do not establish that assumption. Statements about another team's private data were not verified and are not used as evidence.

A formula for optimal prediction magnitude is also not a source of missing alignment. Even the simpler, uncorrected squared-error ratio is `1 + (a² P - 2 a C)/E`, where `C` is alignment with the unknown response. The official metric adds capped sampling corrections. Knowing that arithmetic does not reveal `C` in the private contexts, and the previous round already tested global magnitude calibration.

## Current rule and data availability checks

The [official rules](https://virtualcellchallenge.org/rules), including the September 16 revision, allow published/experimental results for model training or fine-tuning but prohibit submitting those results or using them to revise generated predictions. A future submission must document how data enter learning and inference; old direct-transfer blog entries do not establish compliance of a new entry. The exact current page text and public application chunk are cached locally. No organizer messages were sent.

Pisces' public Hugging Face file listing still contains only `.gitattributes`, `LICENSE.md`, and `README.md`. X-Cell's own repository says its weights and inference code are coming soon. An installation snippet is not a verified available checkpoint. These routes remain monitored manually as leads, not downloaded training assets.

Following the external-data links also identified the sci-Plex-GxE kinase screen, [GSE225775](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225775), with an author-maintained [processing repository](https://github.com/cole-trapnell-lab/sci-Plex-GxE). It needs an explicit untreated CRISPRi subset; drug and CRISPRa conditions cannot be indiscriminately pooled. Its data were not imported in this round. The newer sci-Comm-Plex repository still describes GEO deposition as pending. These are not claimed as new usable challenge coverage.

## New data actually acquired and verified

The [Ward/Maffa study](https://www.biorxiv.org/content/10.64898/2026.08.24.746802v1.full), [processed data](https://doi.org/10.6084/m9.figshare.33273600) and [author code](https://github.com/broadinstitute/perturb-seq-depmap-public) provide a genuinely new set of contexts.

- Downloaded and MD5-verified processed archive: **3,233,927,690 bytes**; MD5 `8ad0b34b854add4b28c29f7425470894`; SHA256 `284e66257837e41bbdd4a9b090c49dea9820a0c6e3c6d1de1e52af372bffdc4f`.
- Imported **16 cell lines, 90 experimental targets, 119,374 QC-passing cells and 18,176 measured challenge-axis genes**. Excluded the author's detected chromosome-arm gain/truncation cases.
- **Zero overlap with the 300 challenge targets.** These are Cas9 knockouts, not CRISPRi. The controls are olfactory-receptor cutting controls, not non-targeting guides.
- Kept the two independent dual-guide constructs separately and partitioned control references by entire control target.
- All-gene guide sums match metadata UMI sums exactly. Summing guides reproduces the independently supplied KO count table exactly.
- Reimported with the final script after correcting a string-array serialization issue. All eight stored arrays, including every count and cell count, match the training data exactly. `format_audit.json` preserves both manifests and this check.

The study adds variation with which to learn a context response. It is not a lookup table for the challenge, and assay/target shift is substantial. Guide-to-guide mean cosine ranges from about 0.005 to 0.093, with median guide cell counts roughly 17–67 by context; independent measurements remain noisy here too.

## Experiments executed on the 3090

A small shared neural calibrator takes baseline LFC, its magnitude, readout and target control expression, their deviations from the training-context mean, and target effect norm. It has two 32-unit hidden layers and a bounded output multiplier. There are **no learned gene, target or context identity embeddings**. It cannot reverse a response sign or invent a missing response; failure of this limited model is not failure of context conditioning in general.

Before scoring outcomes, fixed ten training cell lines, three validation lines (KYSE450, SLR23, U343), and three test lines (C4I, T3M5, UMRC3). Sixteen targets were held out of fitting by a stable hash. Training had 679 eligible context-target pairs, validation 193 and test 236. Feature centering/standardization use training inputs only.

1. **Reconstruction/cosine objective:** tested three objective weights, 25 epochs each. Error improved but validation retrieval deteriorated; no candidate passed.
2. **Within-context contrastive retrieval plus expression loss:** three weights, 40 epochs each, preserving per-target LFC norm. Selected weight 2 / epoch 10 on validation. Mean validation PDS gain was +0.009119.
3. **Untouched context test:** C4I PDS +0.011228; T3M5 -0.016817; UMRC3 -0.000753. The whole-model context gate failed. The separately held target subset also failed to show consistent gains.
4. **External CRISPRi diagnostic:** actual-panel HEK effect-matrix PDS 0.714171 -> 0.737261 and uncorrected squared error 2.364994 -> 2.023413. Jurkat PDS 0.865239 -> 0.853053. These are not the official MSE or an overall score.
5. **Official emitted-cell confirmation and channel attribution:** used the incumbent emitter, visible controls only, unchanged call budget, depth, push, tail and grade. All six metrics were scored; profiles and DE priorities were varied separately.

An inference path initially omitted training's ±6 effect cap. It is now fixed and regression-tested. Rerunning selection selected **identical model parameters**. Official emitted-cell runs already applied that cap, so their results remain valid; corrected effect-matrix diagnostics are retained separately. No outcome or failed run was silently replaced.

### All-six-metric local outcomes

The full learned predictor (profiles and priorities together), one paired seed:

| Fixture | Incumbent local overall | Candidate | Change |
|---|---:|---:|---:|
| H1 | 0.124156 | 0.127998 | +0.003842 |
| Jurkat | 0.327798 | 0.290899 | -0.036899 |
| HepG2 | 0.164080 | 0.125646 | -0.038434 |

Changing learned profiles alone also regresses on Jurkat/HepG2. The profile branch is rejected.

The **call-priority-only** branch holds incumbent profiles fixed. Seed 0 improved all three aggregates, so a second paired seed was run with the model and configuration frozen. Its results and conditional uncertainty are appended below. PDS is bit-identical and MSE remains zero. This is a possible DE-ranking component, not a solution to expression prediction.

## What I would pursue next, and what would falsify it

1. **A shared-response model with a separately trained context interaction.** Learn target relationships from replicated intervention responses and functional/program features, then predict how those program responses vary with control-cell state. Include an assay-specific measurement component during training. Unlike today's positive multiplier, this model must be able to predict sign changes and previously absent effects. Compare against a context-blind model with the same capacity and training data. Reject any context claim that survives removing or shuffling context features unchanged.
2. **Nuisance correction from negative controls before biological response learning.** Fit capture/batch factors on control guides and independent study replicates; train a response model with within-batch retrieval negatives. This differs from pooling perturbations until their vectors agree. The previous KOLF batch-null failure makes shuffled target pairings *within library* a mandatory falsification control. More complex correction earns its cost only if it beats the unlearned correction on untouched studies and actual-panel targets.
3. **A separately supervised DE-priority head.** Today's call-only result justifies retaining the idea, but its current head was trained indirectly on expression/retrieval. Train replicated direction/call confidence from independent guides, excluding target gene families from tuning, while keeping expression and emission parameters frozen. Compare against simple expression/variance rankings, not just the incumbent. A better mean expression predictor must not automatically become the call-confidence predictor.
4. **Repair the relevance of our benchmark.** Existing Jurkat/HepG2 fixtures have no actual-panel target overlap; H1 has only 13 in its source. Actual-panel HEK has weak responses and an unstable fidelity scale. Select responsive non-essential targets using independent discovery guides/donors, then score untouched guides/donors. Do not select response strength on the same cells used for scoring. Retain the current fixtures as stress tests, not as a calibrated estimate of private-board gain.

A bounded next model comparison should use fixed splits, matched baseline capacity, three training seeds for survivors, paired emitter seeds, and the exact six-metric evaluator. Promote aggregate improvements with explicit context/metric trade-offs, not a single H1 win. No larger cloud run is justified by today's failed full model; the 3090 handled these experiments. GPU utilization is a means to testing a useful hypothesis, not evidence of progress.

Reproduction scripts: `ward_context_data.py`, `ward_context_model.py`, `ward_model_audit.py`, `ward_official.py`, `ward_channel_audit.py`, `ward_calls_confirm.py`, and `ward_calls_uncertainty.py` under `scripts/`. Exact source identities, split definitions, model parameters, score CSVs and logs are retained under `~/vcc-data/campaign/20261001_blog_review/`.


## Completed call-priority confirmation and disposition

| Fixture | Incumbent, two seeds | Calls-only, two seeds | Change | Conditional target interval |
|---|---:|---:|---:|---|
| H1 | 0.123234 | 0.123001 | -0.000234 | [-0.001720, +0.001501] |
| jurkat | 0.326107 | 0.333565 | +0.007458 | [+0.003689, +0.010837] |
| hepg2 | 0.162579 | 0.167078 | +0.004500 | [+0.000368, +0.009255] |

Intervals use 3,000 paired target resamples and the official fixed-anchor scoring functions. The four DE members are rescaled for every resample; profile PDS is bit-identical and both MSE scores remain zero. Reconstructing the observed DE contribution reproduces the official overall differences to 1e-10. Seed-0 selection is not corrected for; anchors, real measurements and retrieval gallery remain fixed. **These are conditional sensitivity intervals, not confidence intervals for a new study or the hidden leaderboard.**

The learned-priority gain repeats in Jurkat and HepG2; H1 is flat with opposite signs across emission seeds. The branch is retained as a **development lead**, not promoted to production. It does not establish a gain on the actual challenge panel and cannot close the MSE gap because it deliberately preserves the incumbent profiles. No new public submission, no cloud spending, no claim of matching the leader.

Validation: **92 project tests pass** using `.venv/bin/python -m pytest -q tests`; research scripts compile and `git diff --check` passes. The initial unrestricted `pytest` invocation collected optional vendored projects and failed for their absent dependencies/import paths; the project-owned suite is the reported check, not those external suites. A test expecting bit-exact nonzero norm arithmetic was corrected to floating-point tolerance while retaining an exact-zero assertion; inference-bound parity has a separate regression test. All launched training/evaluation/import jobs have completed.
