# Competitor blog digest — 2026-10-01

Scope: every URL in the brief, read in full from raw HTML (not WebFetch summaries), plus substantive
links followed. Snapshots and extracted text under
`/tmp/claude-1000/-home-billmdevs-devs-opus-dei-R-D-ai4science-vicells-vcc/cd75e12b-0983-42ff-9d61-7427e27e11b3/scratchpad/blogs/`.

Sources read:

| # | Source | Date | Notes |
|---|---|---|---|
| 1 | nathanlapierre731428.substack.com/p/the-real-value-of-the-virtual-cell | 2025-12-11 | **About VCC 2025, not 2026** |
| 2 | ilyesbaali.me/blog/virtual-cell-challenge/ | 2026-09-01 | 2026; figure numbers extracted from SVG |
| 3 | forrestsheldon.github.io .../2026-09-05-exploring-the-data-ii/ | 2026-09-05 | |
| 4 | forrestsheldon.github.io .../2026-09-14-exploring-the-data-iii/ | 2026-09-14 | |
| 5 | forrestsheldon.github.io .../2026-09-17-baselines-i-linear-response/ | 2026-09-17 | |
| 6 | forrestsheldon.github.io .../2026-09-29-baselines-ii-transfer/ | 2026-09-29 | |
| 7 | github.com/forrestsheldon/vcc2026-h1-benchmark | pushed 2026-09-29 | README + scorer + calibration JSON |
| 8 | forrestsheldon.github.io/virtual-cell/ (index) | — | **No post newer than 2026-09-29.** Index lists exactly 6 posts |
| 9 | forrestsheldon.github.io .../2026-08-29-exploring-the-data-i/ | 2026-08-29 | not in brief; found via index |
| 10 | forrestsheldon.github.io .../2026-08-29-my-approach-to-the-virtual-cell/ | 2026-08-29 | not in brief; non-technical |
| 11 | **ArcInstitute/cell-eval2 @ `5e64833518a6603a0301cbe28185d49c30f4a986`** | 2026-08-19 | `configs/vcc2026.yaml`, `docs/vcc2026_metrics/vcc2026-metrics{,-brief}.md` — reached via the repo's version pin. **This is the authoritative metric spec and the single most valuable item found.** |

`forrestsheldon.github.io/threads/` is a taxonomy page with no content. `virtual-cell/index.xml` 404s.

---

## ★ HIGHEST PRIORITY: how the 400 cells per perturbation are generated

**There are two different contracts and they deliberately differ.** This is stated explicitly in
`cell-eval2` `docs/vcc2026_metrics/vcc2026-metrics.md` §7, and it dissolves an apparent contradiction
between the blogs:

| | upload (`vcc prep`) | scoring (`cell_eval2`) |
|---|---|---|
| non-targeting rows | **forbidden** | **required**, label must match the reference |
| cells per perturbation | **exactly 400** | **unconstrained** |
| perturbation column | `target_gene` | `pert_col`, whatever the run declares |

> "The platform bridges them. It reads the held-out real control cells out of the reference and
> concatenates them onto the prediction, and it stamps the scorer's perturbation column from
> `target_gene`." (`control_source: real`)

So: **400 is an upload-gate constraint, not a scorer constraint.** The number of emitted cells is
*not* a free knob for us — `vcc prep` rejects anything else — but the scorer would accept any count.
Do not spend time on "emit more cells for more Wilcoxon power"; it fails at upload.

**How the reference (truth) side is rendered — this is the part that governs the DE metrics:**

> "Per context the panel holds 300 target constructs, one per gene, and a pooled non-targeting
> control drawn from 46 constructs; **every perturbation is downsampled to exactly 400 cells and to a
> median depth of 20,000 UMI per cell**, on a common axis of 18,533 genes. **Cell count and sequencing
> depth move every metric in the suite**, so fixing them removes two sources of variation that belong
> to the experiment rather than to the prediction."

Consequences for the DE metrics:

1. The reference's own DE table is computed from **400 cells at median 20,000 UMI/cell vs the pooled
   control**. Sheldon (post 9) states the control supply is 46 NT guides × 400 cells × 3 contexts =
   **55,200** cells, i.e. **18,400 control cells per context**. The Wilcoxon is therefore ~400 vs
   ~18,400 — strongly asymmetric, and its power is pinned by the 400-cell side.
2. **Our emitted cells' depth distribution is a free calibration we may not be matching.** If our 400
   cells sit at a different median UMI than 20,000, our prediction-side Wilcoxon has different power
   than the reference's, which moves `n_pred` and therefore `direction_fidelity_yield` and
   `sig_jaccard` directly. Nothing in the blogs or in our memory notes says anyone matches it.
3. Other submission-shape facts from §7, worth checking against our emitter:
   - One file covers all three contexts; every cell carries a `context` label in `.obs`, reused
     exactly as in the supplied control files: **`A`/`B`/`C` in validation, `D`/`E`/`F` in the final
     phase.** Contexts are scored separately then averaged; a mislabelled cell is scored against the
     wrong reference.
   - `target_gene` holds **gene symbols** (`ADNP`), not construct ids (`ADNP-1`). A label that does
     not resolve leaves the perturbation's own transcript in the scored vector.
   - `.var` exactly 18,533 genes in `gene_names.csv` order; exactly the perturbations in
     `pert_counts.csv`; no NT rows; raw non-negative **integral** counts; no cell total above 1e6.
   - **Stored entries in `.X` ≤ 4,750,000,000.** At 360,000 cells that is **13,194 stored entries per
     cell**. A dense matrix is 6,671,880,000 entries = **1.40× the cap** and fails on its own. This is
     a hard budget on any trick that scatters nonzeros (see idea 2).

**What the competitors do to generate the 400 cells:**

- **Baali** — pipeline figure: six public screens → weighted average → `300 × 18,533` effect table;
  then `effect table × control cells from context A (given to us) → resample counts → 400 predicted
  cells per perturbation (integers, and noisy)`. He predicts only the *change* and applies it to real
  control cells drawn from the target context, explicitly so that "which genes are on, at what level,
  and with how much cell-to-cell variation" arrives free with the data.
- **Baali's measured failure mode:** "Predicting 400 identical cells carrying the correct average
  profile … scores dramatically worse, at approximately **−0.81**, far below predicting nothing."
  His stated cause is that the three DE components need cell-to-cell variation; with zero variance
  "the tests degenerate, and half the scoreboard collapses." The `cell-eval2` doc gives a second,
  independent cause for the *expression* metric: a submission emitting the **same** cells for every
  perturbation has identical group profiles, so `B = 0`, `ρ = 0`, it **forfeits the whole jackknife
  sampling correction and reads above 1** on `expr_mse_unbiased_capped_norm`. (Our local anchors
  already use `cell-eval2 baseline --emit tile`, so we know this; the −0.81 datapoint is new.)
- **Sheldon's exact rendering recipe** (post 6, "A submission"), the most mechanically complete
  description published by anyone:
  1. For each perturbation × gene, average the effect over the subset of the 5 donors that measured
     both, in `φ_20` space.
  2. Per context: `x̂_p = (x_0 + 20) · exp(d̄_p) − 20`, with `x_0` the context's **pooled control CPM**
     and `d̄_p` the average effect. Floor at zero, renormalize.
  3. Convert to a per-gene fold change `f_pg = x̂_pg / x_0g`.
  4. For each of the 400 sampled control cells with counts `z_cg`, set counts to `f_pg · z_cg` with
     **stochastic rounding**.
  5. Footnote: "a separate log fold change is applied to match the expression in the 400 cell panel to
     the overall control cells, then I apply the fold changes above. **Sparse genes that are mostly 0
     are slightly underpredicted by this because a fold change cannot move them to a nonzero value, so
     I scatter in some single counts across the gene column to make up for this.**"
  6. **Measured value of step 5 on the real leaderboard: `transfer, a = 1` → 0.083; `transfer, a = 1,
     scattered sparse rises` → 0.098. +0.015 overall.** (repo README, "On the 2026 validation panel,
     four submissions have scored")

---

## Authoritative scorer definitions (cell-eval2, `vcc2026` profile)

Config (`src/cell_eval2/configs/vcc2026.yaml`), verbatim values:

```
metrics: vcc2026        control: non-targeting      version: v2
control_source: real    input_type: counts          allow_fractional_counts: false
target_sum: 1000000.0   max_counts_per_cell: 1000000.0
bulk_target_sum: 50000.0                 # ← expression comparator per-GROUP target sum
filter: {filter_gene_min_cpm_cell: 5.0}
discrimination: {distance: cosine, rank_denominator: n-1, exclude_target_gene: true,
                 exclusion_scope: panel, tie_policy: midrank}
de: {p_adj_threshold: 0.05, min_abs_log2fc: 0.0, sort_by: abs_log2_fold_change,
     method: wilcoxon, nan_lfc_policy: mask, mean_calc: arithmetic, epsilon: 1.0e-09,
     fdr_scope: per_pert, auc_pval_floor: min_nonzero, auc_pval_floor_value: 1.0e-10}
```

`bulk_target_sum = 50000` confirms Sheldon's inference: one count in CP50K is 20 CPM, so the scorer's
`log1p` carries an **effective pseudocount of 20 CPM** for PDS and MSE.

### Score scale

`s = (u − b) / (r − b)`; context score = equal-weight mean of the six; **values above 1 and below 0
are both reported, never clipped** — "because the replicate is estimated from half-depth data". (This
is the fix for LaPierre's central 2025 complaint.)

- `b` = the context's **mean perturbation response**: equal-weight average, over constructs passing a
  cell-count and knockdown-efficiency filter, of the per-construct mean count vector, **assigned
  identically to every perturbation and scored as an ordinary submission.**
- `r` = reference vs itself: cells split into two disjoint halves **per perturbation and per control**,
  one half scored against the other, **5 splits averaged** (`n_splits`/`base_seed` = 5/0). Each half
  uses its own control cells.

**§8 Reference points, measured on the three official reference bundles (cell-eval2 0.15.0,
`rule_version` 3), ranges over contexts A/B/C:**

| member | `b` | `r` | span \|r−b\| | cohort |
|---|---|---|---|---|
| `pds_cosine` | 0.500 | 0.927 – 0.984 | 0.43 – 0.48 | 300 |
| `expr_mse_unbiased_capped_norm` | 0.986 – 0.992 | 0.028 – 0.045 | 0.95 – 0.96 | panel ratio |
| `de_wilcoxon_direction_fidelity_yield_raw` | 0.505 – 0.522 | 0.795 – 0.832 | 0.28 – 0.33 | **295 – 300** |
| `de_wilcoxon_direction_reach_raw` | 0.047 – 0.097 | 0.958 – 0.978 | 0.86 – 0.93 | **290 – 300** |
| `de_wilcoxon_sig_jaccard` | 0.021 – 0.037 | 0.375 – 0.423 | 0.34 – 0.39 | 300 |
| `de_wilcoxon_lfc_nmae` | 1.0009 – 1.0017 | 0.369 – 0.431 | 0.57 – 0.63 | **209 – 261** |

These match our regressed board anchors (`src/vcc26/evalx/board.py`: pds 0.50161/0.95062, mse
0.98807/0.03729, nmae 1.00117/0.39196, fid 0.51259/0.80912, reach 0.07875/0.96620, jac
0.03032/0.40478) to within the published ranges. **Our anchor regression is independently confirmed by
Arc's own document.** What is *new* here: the cohort sizes, the seed noise, and the perfect-score row.

**Scaled value of an exact reproduction of the reference:**

| member | scaled score | clamp |
|---|---|---|
| `pds_cosine` | 1.03 – 1.17 | none |
| `expr_mse_unbiased_capped_norm` | 1.000 | `[0,1]` |
| `de_wilcoxon_direction_fidelity_yield_raw` | **1.51 – 1.72** | none |
| `de_wilcoxon_direction_reach_raw` | 1.02 – 1.05 | none |
| `de_wilcoxon_sig_jaccard` | **2.48 – 2.85** | none |
| `de_wilcoxon_lfc_nmae` | 1.58 – 1.75 | floor −6 |

Mean of the midpoints ≈ **1.51**. A perfect prediction scores ~1.5, not 1, and **`sig_jaccard` carries
by far the most scaled headroom of any member** because its replicate anchor is only 0.375–0.423.

**Seed noise** — SD of `r` over the 5 splits, as a fraction of the span the score divides by; "the
scale on which a difference is too small for the metric to resolve, not a run-to-run error bar":

| pds | mse | fidelity | reach | jaccard | lfc_nmae |
|---|---|---|---|---|---|
| 0.5 – 1.3 % | 0.8 – 2.2 % | **1.5 – 4.8 %** | 0.2 – 0.9 % | 0.8 – 2.2 % | 0.7 – 2.7 % |

### The DE table (all four DE members read it)

Two-sided Wilcoxon rank-sum (Mann–Whitney U), p-value from the normal approximation to the rank sum,
computed **identically for submission and reference**, with the **measured control as the comparison
group on both sides**. Values ranked are counts normalized per cell to 1e6.
`lfc_pg = log2((m_pert + ε)/(m_ctrl + ε))`, `ε = 1e-9`, `m` = arithmetic mean of normalized values.
**Low-expression filter: a gene is tested only if its mean expression exceeds 5 CPM in the *reference's*
control cells** — "the gate reads the reference's control group alone, so it admits the same gene set
for every submission." BH correction applied **after** the filter, over surviving genes only, **within
each perturbation**. Significant iff `p_adj < 0.05`.
**Adjudicable** = the reference assigns the gene a defined, non-zero log2 fold change (non-null,
non-NaN, non-zero). An infinite fold change carries a direction.

### `de_wilcoxon_direction_fidelity_yield_raw`

```
F_p = k / max(n_pred, n_real)
    = (k / n_pred) · min(1, n_pred / n_real)
```
- `n_real` = number of genes the **reference** calls significant.
- call set = genes the **submission** calls significant **that are also adjudicable**; `n_pred` = its size.
- `k` = number of those whose **predicted and reference fold changes carry the same sign**.
- Both counts exclude the perturbation's own target gene.
- A gene called but left without a direction (null / NaN / exactly zero predicted lfc) **stays in
  `n_pred` and counts as a miss**.
- Calling nothing → `n_pred = 0` → `k = 0` → scores **0** whenever the reference found anything:
  "silence is not rewarded."
- Reference found nothing and submission called genes → coverage term inactive, value is the bare
  fraction correct. Reference found nothing and submission silent → `0/0`, perturbation **dropped**
  (hence cohort 295–300, not 300).
- Random directions score **0.5 in expectation once coverage reaches 1**, and less in proportion to
  coverage below that.

**On the number of calls, verbatim:** *"Calling more genes than the reference found buys nothing, since
the coverage term saturates; calling fewer costs proportionally."*

This settles the dispute in `docs/scoring_notes.md`. Our measured result (fid falls monotonically
+0.0051 at 12,000 calls → −0.2457 at 120) is exactly what the formula predicts, and the mechanism is
now explicit: while `n_pred ≤ n_real` the denominator is **pinned at `n_real`**, so an extra
wrong-sign call costs *nothing* and an extra right-sign call is a pure gain — additional calls are free
options. Only once `n_pred > n_real` does precision dilution begin, and even then extra calls at ~50 %
sign accuracy are roughly neutral while `F ≈ 0.5`. **The "must call ≈ n_real" rule is wrong and should
be deleted.**

**Under-appreciated subtlety:** `k` scores sign against the reference's **lfc**, not against the
reference's **significance**. A gene the reference did *not* call significant still earns `k` credit if
its reference lfc is non-zero and our sign matches. The credit pool for fidelity is therefore the whole
adjudicable gene set, not the reference's DE set.

### `de_wilcoxon_direction_reach_raw`

```
k* = max{ k : P(k) ≥ P_0 },  P_0 = 0.9  (REACH_PURITY_FLOOR)
R_p = k* / n_real
```
- The **pool is the genes the *reference* calls significant** for `p`, own target removed; `n_real` is
  its count. **Our call count does not change the pool** — only the ordering. (This is why Baali's grid
  rates reach only *weakly* sensitive to "how many genes called".)
- Pool genes are ordered **by the submission's confidence**: *its significant calls first, then
  ascending predicted adjusted p-value, then ascending predicted p-value, then descending `|lfc|`,
  then gene name.*
- Walking that order and **counting only adjudicable genes**, `P(k)` = fraction of the first `k` whose
  predicted sign matches the reference's. `k* = 0` if no prefix clears `P_0`.
- "Deepest" is **literal, not first**: purity is not monotone in `k`, so a prefix that dips below `P_0`
  and recovers **counts at its deeper crossing**.
- At `P_0 = 0.9` the shallowest depth tolerating one wrong call is **10** (a leading miss followed by
  nine matches gives `P(10) = 9/10`). A wrong call at position `j` leaves every shorter prefix clean, so
  `k* ≥ j−1`; **only a wrong call at the very first position can drive `k*` to zero**, and only if the
  ranking never recovers.

Our shipped `Emitter.grade = 0.9` (bulk-tilt magnitude graded by `|lfc|` rank so emitted p-values order
by confidence) is aimed at exactly the right object. Confirmed correct by the spec.

### `de_wilcoxon_sig_jaccard`

```
J_p = |R_p ∩ R̂_p| / |R_p ∪ R̂_p|
```
Reference significant set vs submission significant set, both under the §3 filter and threshold, both
with `p`'s own target gene removed, counting each (perturbation, gene) pair once. **Empty union is
defined as 1**, so a value is returned for every perturbation (cohort 300). **No chance correction.**
Mean over the context's 300 perturbations.

**Call-count sensitivity:** strictly penalizing in both directions — a missed gene and an invented one
are "charged alike". This is the member that opposes over-calling, and it is the only one that does.

### `de_wilcoxon_lfc_nmae`

```
NMAE_p = Σ_{g∈S_p} |lfc_hat − lfc| / Σ_{g∈S_p} |lfc|
```
Gate `S_p` = the **reference's** significant set, restricted to genes with a finite reference lfc, own
target removed. A gene in the gate the submission does not carry, or carries as null/non-finite, reads
as a predicted lfc of **zero**. **`min_gate_size = 10`: a perturbation is scored only if its gate holds
at least 10 genes** — hence the cohort of only **209–261 of 300**. All gate conditions read the
reference alone. Predicting zero everywhere makes numerator = denominator term by term → 1 = no skill.
Floored at −6 after scaling.
A separate **replicate estimator** applies: the anchor takes the gate and denominator from the *full*
reference table and only the two lfc vectors from the halves, "so its cohort matches the metric's"; a
mismatched pairing is refused rather than scored.

### `pds_cosine`

`b_pg = log(1 + TS · P_pg / Σ_g' P_pg')`, `TS = 5e4`, `P_pg` = sum of raw counts over the group's cells.
Effects against the reference control on both sides. `d_pq = 1 − cos(δ̂_p, δ_q)`.
**All 300 panel target genes are removed from every distance** (`exclusion_scope: panel`), with the
config comment: *"#343: every perturbation's target gene leaves the ranked feature space once, so a
submission cannot score by anti-correlating with the OTHER targets' knockdowns."*
`d_pq = 1` whenever either vector has zero norm.
`PDS_p = 1 − k_p/(n−1)`, `n = 300`, `k_p = #{q: d<d_pp} + ½(#{q: d=d_pp} − 1)` (midrank ties, comment
"#282: an all-tied row scores exactly 0.5 rather than the target's alphabetical index").
A prediction with no information, a single shared profile, and a zero effect each score **exactly 0.5**.

### `expr_mse_unbiased_capped_norm`

`MSE = Σ_p N_p / Σ_p D_p` (panel ratio, no per-perturbation value).
`N_p = (1/G_p)(‖b̂_p − b_p‖² − ρ·min(Ĉ_p, C_p) − C_p)`;
`D_p = (1/G_p)(‖b_p − b_ctrl‖² − C_p − C_ctrl)`.
`C_p` is a **delete-one-cell jackknife** in the same log/CP50K space:
`C_p = ((n−1)/n) Σ_g Σ_i (v_ig − v̄_g)²`, `v_ig = log(1 + TS·(P_pg − y_ig)/(S_p − ℓ_i))`; `C_p = 0` for
fewer than two cells.
`ρ = min(1, B / Σ_q (1/G_q)·min(Ĉ_q, C_q))` with
`B = Σ_g Σ_{p∈R_g} (1/G_p)(b̂_pg − weighted mean over R_g)²` — i.e. the correction a submission may
claim is **bounded by its own across-perturbation spread**. "A submission whose predictions genuinely
vary across perturbations — any submission with real signal — has `ρ = 1`." Deliberately sits ~0.33 %
below the true total at equal weights over 300 perturbations. `D_p` reads measured data only, so it is
identical for every submission. Clamped `[0,1]`. The jackknife is measured **0.32 % high** at TS=5e4,
so a control-emitting submission reads slightly above 1. On the reference contexts, submissions with
real signal vary across perturbations more than their own sampling noise **by a factor of about 3**.

### Baali's metric-sensitivity grid (reconstructed exactly from the SVG `<use>` elements)

●=strongly affected, ◐=weakly, ○=not at all.

| component | DIRECTION | MAGNITUDE | HOW MANY genes called | SPREAD (cell-to-cell) |
|---|---|---|---|---|
| discrimination | ● | ○ | ○ | ◐ |
| expression accuracy | ● | ● | ○ | ◐ |
| fold-change accuracy | ● | ● | ○ | ◐ |
| direction fidelity | ● | ◐ | **●** | ● |
| direction reach | ● | ◐ | ◐ | ● |
| significance overlap | ○ | ◐ | **●** | ● |

Note he marks significance overlap as **not** direction-sensitive — correct, Jaccard is set overlap
only. His grid is consistent with the formulas above on every cell.

---

## Post 1 — Nathan LaPierre, "The Real Value of the Virtual Cell Challenge" (2025-12-11)

**This is a retrospective on VCC 2025, with 2025's metrics (MAE / PDS / DE-overlap, scores clipped at
0). Its conclusions do not transfer to 2026 unchanged.** Flagged because the brief treats it as peer
material.

Quantitative claims:
- His pseudobulk kernel ridge regression placed **38th of over 1200 entries**, **10th** in the
  generalist rankings, **1st overall in Pearson correlation**.
- A very similar method got **15th overall**, **3rd** generalist.
- DE score ceiling: he built a technical replicate by **splitting the cells with each perturbation into
  two halves and testing one half-file against the other**, yielding a DE score of **about 39%**, and
  "the score could not go higher than about 40%".
- "The winning method … had an **MAE that was over 37 times higher** than that of AverageBaseline — and
  its MAE was the lowest among the top 10 methods."
- "**without clipping the MAE score at 0, all of the top 50 methods would have had a negative overall
  score.**"
- PDS: perfect = 1, random ≈ 0.5.

Mechanisms claimed:
- **"Relatedness transfer"** (his only feature that substantially helped): build a similarity kernel
  from the correlations of perturbation effects in external datasets (he names Replogle et al.), then
  use **kernel ridge regression with that kernel** to predict test-set perturbation effects from known
  training perturbation effects. Rationale: if two perturbations' effects correlate in external data,
  they will correlate in the VCC too, which is useful when one is in train and one in test.
- His PDS critique: because PDS is a rank over distances, over-estimating a large effect preserves the
  ordering while under-estimating it moves you toward competitors. "Methods are therefore incentivized
  to inflate medium-to-large effect size estimates."

**Claimed mechanism that is wrong:** he attributes spurious low-expression DE calls to rank instability
*across genes within a cell* — "a small random fluctuation … can cause a massive change in 'rank' … by
leapfrogging thousands of other very low expression genes." Wilcoxon ranks **cells within a gene**, not
genes within a cell. Our `BLOG_REVIEW_2026-10-01.md` already caught this. The real reason the 5 CPM gate
matters is given by Sheldon (post 3, footnote): "For a sparse gene, the normal approximation that the
Mann-Whitney U test uses badly underestimates the p-value."

What does not work, with evidence: "I tried developing a lot of fancy deep learning methods, but none
beat my simple kernel ridge" — GNNs and flow matching specifically, plus Arc's State model, all beaten
by pseudobulk kernel ridge on 2025 metrics. He explicitly disclaims this as a general statement.

External links of substance: VCC 2025 wrap-up `arcinstitute.org/news/virtual-cell-challenge-2025-wrap-up`;
`virtualcellchallenge.org/evaluation`; PDS preprint `arxiv.org/abs/2511.16954`; metric proposals
`arxiv.org/abs/2408.10609`, `arxiv.org/abs/2506.22641`, `nature.com/articles/s41587-025-02777-8`
(Systema), `biorxiv.org/content/10.1101/2025.10.20.683304v1`; Replogle `10.1038/s41586-022-04922-8`;
Turbine `blog.turbine.ai/p/how-did-we-get-a-regression-model`; other critiques
`gmdbioinformatics.substack.com/p/arc-virtual-cell-challenge-has-the`,
`giovannipalla.substack.com/p/virtual-cell-perturbation-metrics`,
`claudiachu99.substack.com/p/virtual-cell-challenge-shenanigans`.

---

## Post 2 — Ilyes Baali, "The Virtual Cell Challenge" (2026-09-01)

### Every number

Data / assay:
- ~**69%** of the counts matrix is zero.
- Dropout curve: gene detected in **2%** of cells at 1 CPM, **9%** at 5 CPM, **31%** at 20 CPM, **79%**
  at 100 CPM.
- **18,533** genes measured; median **5,939** genes detected per cell; ~**20,000** RNA molecules per cell.
- **47%** of genes sit below 5 CPM in any given context; **14%** not detected at all.
- Transcriptome mix per context (silent / barely on <5 CPM / moderate 5–100 / strong >100):
  A **13 / 34 / 37 / 16 %**, B **15 / 33 / 37 / 15 %**, C **13 / 33 / 39 / 15 %**.
- CRISPRi knocks a gene down "typically to **10 to 30%** of normal".

Contexts:
- **55,200** control cells total, all plotted in the PCA; three tight well-separated clouds.
- Control-expression correlation between context pairs: **A vs B r = 0.78** (1,688 genes differ >10×),
  **A vs C r = 0.75** (1,916 genes >10×), **B vs C r = 0.84** (1,204 genes >10×).

2025 edition facts: ~**300,000** H1 hESC, **300** perturbations; >**5,000** registered from **114**
countries; >**1,200** teams submitted; >**300** final submissions; **$100,000** grand prize.

Context identification (DepMap):
- DepMap publishes bulk RNA-seq for over **1,600** lines; **1,673** reference lines used; **24Q4** public
  release, matrix `OmicsExpressionProteinCodingGenesTPMLogp1`; top **3,000** most variable genes in the
  reference; each profile centred on the reference mean before correlating.
- `r_i = cos(q − R̄, R_i − R̄)`.
- **Context A = JURKAT 0.87** (then PF382 0.75, MOLT3 0.71, KE37 0.70, P12ICHIKAWA 0.69); **4.2 SD above
  the field**, **0.12 clear** of runner-up; all top five lymphoid.
- **Context B = HELA 0.70** (YD8 0.38, JHOM1 0.38, SIHA 0.37, RERFLCMS 0.36); **4.0 SD**, **0.32 clear**.
- **Context C = CAL33 0.76** (CAL27 0.64, SNU1066 0.62, PECAPJ15 0.60, HSC4 0.60); **3.3 SD**, **0.12
  clear**; all top five head-and-neck.

### External datasets and panel coverage (his Table, extracted from the SVG)

| Cell type | Tissue | Perturbations | **Panel genes covered** |
|---|---|---|---|
| K562 | blood (leukaemia) | 9,866 | **272/300** |
| HCT116 | colon | 18,293 | **300/300** |
| HEK293T | kidney | 18,311 | **300/300** |
| CD4 T, resting | immune | 12,633 | **297/300** |
| CD4 T, stimulated 8 h | immune | 12,665 | **297/300** |
| CD4 T, stimulated 48 h | immune | 12,660 | **296/300** |

"**269 of the 300 panel genes were perturbed in all six screens.**"
DOIs: Replogle K562 `10.1016/j.cell.2022.05.013`; X-Atlas/Orion HCT116+HEK293T
`10.1101/2025.06.11.659105`; Zhu CD4 T `10.1016/j.cell.2026.08.002`.
Noise floor: Ward, "Dissecting context-dependent cancer vulnerabilities using Perturb-seq",
**figshare `10.6084/m9.figshare.33273600`** — 16 cell lines, **two independent guide RNAs per gene in
the same line**; "they agree only modestly, not far above the agreement between different cell lines."
VCC 2026 paper: Adduri et al., `10.1016/j.cell.2026.08.004`. State: `10.1016/j.cell.2026.07.052`.
scPerturBench `10.1038/s41592-025-02980-0`; Ahlmann-Eltze et al. `10.1038/s41592-025-02772-6` ("none of
the five foundation models and two further deep-learning models it tested beat deliberately simple
linear baselines").

### Method (reimplementable)

1. Rebuild **every** screen from **raw counts through a single pipeline** rather than taking published
   fold changes — "different papers use different normalisations, pseudocounts and definitions of
   control, so mixing published effect sizes silently mixes estimators."
2. Effect per screen: `e_pg = log2((x̄^p_g + ε)/(x̄^ctrl_g + ε))`, arithmetic means over cells.
3. **Gate:** set to zero every gene whose expression in **that screen's** control cells falls below
   **5 CPM**. Result: **59% of the effect table is exactly zero**; **median non-zero change 0.10 log2
   (≈ 7% shift)**.
   *Caveat he does not state: the official gate reads the **reference's** (target context's) control
   cells, not the source screen's. Gating on source expression erases genes that are silent in the
   source but expressed and movable in the target. Our `BLOG_REVIEW` already flags this trap.*
4. Weighted average the six screens → `300 × 18,533` effect table. "The effect table is the model;
   everything else is bookkeeping."
5. Apply to the target's own control cells; resample counts to 400 cells per perturbation.

### Transfer agreement — his headline number

Exact per-pair cosines (extracted from the SVG; his prose says "0.016 to 0.037" but the figure lists):

| pair | agreement |
|---|---|
| CD4 8 h · CD4 48 h | **0.331** |
| CD4 rest · CD4 8 h | **0.303** |
| CD4 rest · CD4 48 h | **0.248** |
| HCT116 · HEK293T | **0.037** |
| K562 · HCT116 | **0.029** |
| K562 · CD4 48 h | **0.029** |
| K562 · CD4 rest | **0.027** |
| K562 · HEK293T | **0.026** |
| "and the remaining 7 pairs of different cell types, every one below 0.03" | |

Same cell type, different state: **0.25–0.33**; different cell types: **0.016–0.037**, "for every such
pair without exception" — a **tenfold collapse**. Sign agreement: **58%** of genes move the same way
within one cell type; **47%** across cell types, "which is chance".
Worked examples: DBF4B, CD4 T 8 h vs 48 h, agreement 0.33, both axes span ±0.32 log2; S100A11, K562 vs
HEK293T, agreement 0.02, both axes span ±0.40 log2.

### Results he reports

- Predicting one average response for everything: **0 by construction**.
- 400 identical cells with the correct average profile: **≈ −0.81**.
- One other cell line's measured effects applied to real control cells: "clears zero modestly", **rank 167**.
- All six screens + care over simulated-cell generation: **rank 167 → 58 → 45**. He declines to detail
  the better versions while the competition runs.

### What he says does not work

- Foundation models (scGPT, Geneformer) frequently fail to beat the trivial mean-response baseline
  (scPerturBench), attributed to inadequate representation of cellular context.
- Direct absolute-expression prediction: strictly worse than predicting only the change and applying it
  to real control cells.
- Zero-variance submissions (above).
- His own ceiling: "Effects transfer between cell types at a cosine of approximately 0.02. A method
  built on copying measured effects is therefore working through a channel that is almost closed."
- On the metric trade-off: "the operations available to me for sharpening direction, such as reweighting
  genes, recombining screens and decorrelating predictions, almost all disturb magnitude as a side
  effect, and fold-change accuracy charges for that immediately. **Several quite different ideas of mine
  landed on nearly the same overall score for this reason.**"

His stated next steps: establish the noise floor first; convert the control profile into a model rather
than a starting point; treat public data as one dataset; design for the population not the average.

---

## Post 3 — Sheldon, "Exploring the Data II: CRISPRi" (2026-09-05)

Experimental stack: dCas9-KRAB; **each lentivirus contains two guide RNAs targeting distinct sites for
the target gene**; low MOI so cells receive 0 or 1; antibiotic selection; **10x Flex paired probes
`(L_g, R_g)`**, multiple L,R pairs per panel gene.

2025 screen design: perturbed genes binned into three groups by number of DE genes (strong / subtle /
negligible), **sampled to 100 from each group** using **ContrastiveVI+** latents; the resulting **300**
genes split **150 train / 50 validation / 100 test**. UMAPs on **2,000 HVGs, top 30 PCs**.

DE methodology (Arc's `cell-eval2`): filter genes to **CPM > 5 in control cells (~18k → ~10k)** →
**Mann-Whitney U** → **Benjamini-Hochberg at FDR < 0.05 per perturbation**.

**Null calibration — held-out random null, DE calls per 10 replicates:**

| group size | 25 | 50 | 100 | 200 | 400 | 800 | 1600 | 3200 | 4800 |
|---|---|---|---|---|---|---|---|---|---|
| DE calls | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 |

"The FDR<0.05 would predict ~5 genes so the DE tests are **well calibrated**" — in fact conservative.
"The CPM>5 gate is important in making this work. It trims ~8k genes."

NT-guide check: of **31** NT guides, **15** show DE calls totalling **221** genes. With
`|log2FC| > 0.5`, only **8** NT guides survive, **average 3** DE genes (**max 6**). Largest NT effects
≈ **log2FC −2**; real target knockdowns ≈ **log2FC −4**.

Response spectrum: **126** perturbations with ≥400 cells. In a 10k-gene universe the strongest
perturbations (METTL3) move **~80% of all genes** and **nearly 20% with `|log2FC| > 0.5`**. Loose
thirds: 1–100, 100–1000, 1000+ DE genes. The effect-size threshold cuts gene counts "by around an order
of magnitude" in every group.

Responder/non-responder analysis (per-cell perturbation score, reimplementable):
1. Take the top **50** DE genes by `|log2FC|` per perturbation; **remove the target gene**.
2. Normalize to log1p CPM; weight `w_g = Δμ_g / (ν_g + λ)`, `Δμ_g` the mean difference perturbed −
   control, `ν_g` a pooled variance, `λ` a regularization proportional to the median-variance gene.
3. On held-out cells, `s_c = Σ_g w_g y_cg` — the projection along the **Fisher linear discriminant**.
4. Z-score by the control-cell score distribution.

Finding: strong perturbations separate cleanly; **ATP1B1, PTPN1 and CAST are bimodal** with one
population integrated with the controls → mixture `π P_resp + (1−π) P_non-resp`. He argues this mixes
experimental DOF (guide efficiency, capture, contamination) with biological DOF, suggests **Mixscape** as
a first guard, and argues for modelling them separately rather than training them away.

**Systematic variation** (Systema's statistic: mean cosine between each perturbation's shift from
control and the average effect of all perturbations):

| dataset | systematic variation |
|---|---|
| VCC 2025 H1 | **0.187** |
| Replogle K562 (Systema's lowest CRISPRi) | **0.32** |
| Norman | **0.50** |
| Adamson | **0.76** |
| Systema, mean over ten datasets | **0.41** |

He notes the comparison is unfair because Arc selected for diverse outcomes.

Shared responder signature (LASSO on pooled perturbation scores): **down** — ZFP42/REX1, L1TD1, DNMT3B
(core pluripotency); HMGCR, SCD, SLC38A5, EIF4A2, MCM5 (sterol/lipid, amino-acid transport, translation,
replication); **up** — LEFTY2, MDK (differentiation). Expanded to **200 genes this direction captures
40% of the variance** in the perturbation score on held-out cells.

**METTL3 vs METTL14 (obligate heterodimers) correlate at `0.971`, the highest of any perturbation pair,
with 100% sign agreement.** "This pattern of similarity amongst complexes holds more widely, though to
a lesser extent."

Local benchmark (126 H1 targets ≥400 cells vs **38,176** NT cells), pre-v0.4.0 scale:

| metric | unchanged control | control + global axis |
|---|---|---|
| PDS (discrimination) | −0.031 | −0.030 |
| expr MSE (capped, norm) | 0.000 | +0.005 |
| DE log2FC nMAE | −0.004 | +0.003 |
| DE direction fidelity | **−1.350** | **−1.019** |
| DE direction reach | −0.007 | +0.006 |
| DE significant-gene Jaccard | −0.424 | −0.412 |
| **avg_score** | **−0.303** | **−0.241** |

**2026 validation submission — controls shifted by the fixed H1 global axis:**

| metric | score |
|---|---|
| **overall** | **−0.088** |
| PDS | +0.002 |
| expression MSE | 0 |
| DE log2FC nMAE | **−0.606** |
| DE direction fidelity | −0.042 |
| DE direction reach | **+0.122** |
| DE significance Jaccard | −0.005 |

So a fixed cross-context global shift is net **negative** on the real board, and the loss is almost
entirely in `nmae` (−0.606) while `reach` gains (+0.122).

---

## Post 4 — Sheldon, "Exploring the Data III" (2026-09-14)

Measurement model (following Sarkar & Stephens `10.1038/s41588-021-00873-4`), derived step by step:
`U_cg ~ Binomial(M_cg, e_g) → Poisson(M_c e_g π_cg)`; amplification `A_cgu`; sequencing thinning
`R_cgu ~ Poisson((N/T) A_cgu)`; UMI collapse with `d_cgu = 1 − exp(−r A_cgu)` replaced by its mean
`d̄_cg`, giving
```
Y_cg ~ Poisson(φ_c γ_g e_g M_c π_cg) = Poisson(s_c f_g π_cg),  s_c = φ_c M_c,  f_g = γ_g e_g
```
Consequences he draws: cell-to-cell comparisons need depth correction (`s_c`); gene-to-gene comparisons
are confounded by `f_g`; **depth-corrected ratios between cells in the same gene cancel `f_g` and depend
on `π_cg` only**; cross-experiment comparison must contend with both. Equal cell state at matched depth
⇒ Poisson ⇒ variance = mean; overdispersion signals cell-state variation. Integration needs an
**anchor population assumed to have equal `π_cg`** to pin `f_g^(A)/f_g^(B)`; absent shared states there
is no principled way to do it. A full generating-function derivation of the UMI collapse is in his
appendix.

### His dataset table — far richer than Baali's

Table 1: single-gene CRISPRi perturbation coverage across public dataset-contexts.

| Study | Cell line | Tissue | Assay | Perturbations | **VCC-300 targets** | Perturbed cells | Median cells/pert |
|---|---|---|---|---|---|---|---|
| X-Atlas/Orion 2025 | HCT116 | colon (CRC) | 10x Perturb-seq (FiCS) | 18,293 | **300** | 3,243,392 | 150 |
| X-Atlas/Orion 2025 | HEK293T | embryonic kidney | 10x Perturb-seq (FiCS) | 18,311 | **300** | 4,315,461 | 200 |
| Zhu 2026 | primary CD4+ T | blood (T cell) | 10x Perturb-seq | 12,730 | **297** | 21,056,730 | **1,508** |
| Nourreddine 2024 | KOLF2.1J | iPSC | 10x Perturb-seq | 11,687 | **282** | 2,512,462 | 218 |
| Replogle 2022 | K562 | blood (CML) | 10x Perturb-seq | 9,870 | **272** | 1,960,878 | 182 |
| Replogle 2022 | RPE1 | retina | 10x Perturb-seq | 2,393 | 0 | 236,429 | 72 |
| Nadig 2025 | HepG2 | liver | 10x Perturb-seq | 2,393 | 0 | 140,497 | 45 |
| Nadig 2025 | Jurkat | blood (T-ALL) | 10x Perturb-seq | 2,393 | 0 | 250,943 | 83 |
| Jiang 2025 | A549 | lung | Parse Perturb-seq | 218 | 9 | 197,627 | 676 |
| Jiang 2025 | MCF7 | breast | Parse Perturb-seq | 218 | 9 | 249,726 | 859 |
| Jiang 2025 | HT29 | colon | Parse Perturb-seq | 218 | 9 | 340,940 | 1,148 |
| Jiang 2025 | HAP1 | bone marrow | Parse Perturb-seq | 218 | 9 | 261,477 | 884 |
| Jiang 2025 | BxPC3 | pancreas | Parse Perturb-seq | 218 | 9 | 296,666 | 989 |
| Jiang 2025 | K562 | blood (CML) | Parse Perturb-seq | 218 | 9 | 197,771 | 581 |
| McFaline 2024 | A172 | brain (GBM) | sci-Plex-GxE | 522 | 23 | 230,478 | 422 |
| McFaline 2024 | T98G | brain (GBM) | sci-Plex-GxE | 522 | 23 | 207,424 | 379 |
| McFaline 2024 | U87MG | brain (GBM) | sci-Plex-GxE | 522 | 23 | 232,326 | 428 |
| VCC 2025 | H1 | embryonic stem | 10x Flex | 150 | 13 | 183,097 | 1,045 |

DOIs: Replogle `10.1016/j.cell.2022.05.013`; Nadig `10.1038/s41588-025-02169-3`, **GEO GSE264667**;
Jiang `10.1038/s41556-025-01622-z`; McFaline-Figueroa `10.1016/j.xgen.2023.100487`; Orion
`10.1101/2025.06.11.659105`; **Nourreddine `10.1038/s41587-026-03199-w`**; Zhu
`10.64898/2025.12.23.696273`.

### Table 2 — the evaluation ladder

| Rung | Held fixed | Varies | Isolates | Example data |
|---|---|---|---|---|
| 1 — same experiment, split | cell line, method, batch | held-out perturbations | sampling / **metric ceiling** | a dense single context (Orion, Zhu CD4+ T, Replogle K562; H1) |
| 2 — same cell line, different sequencing | biology (π) | method (`f_g`) | **measurement batch effect** | **K562: Replogle (10x) × Jiang (Parse), 187 shared genes** |
| 3 — same sequencing, different cell line | method (`f_g`) | biology (π) | **biological transfer** | **Jiang's 6 lines**; McFaline's 3 GBM lines; Replogle K562↔RPE1; Nadig HepG2↔Jurkat; the 10x screens across their lines |
| 4 — different sequencing + different cell line | nothing | both | **the full problem (≈ VCC zero-shot task)** | Replogle K562 → Nadig / McFaline / Jiang non-K562; **Nourreddine KOLF2.1J → H1** (pluripotent → pluripotent, the closest analog) |

---

## Post 5 — Sheldon, "Baselines I: Linear Response" (2026-09-17)

Theory: `K ∝ C⁻¹`; pushing with force `h` gives `x ≈ a C h`, so perturbing gene `g` predicts a response
proportional to `C_{:g}`. Follows **CIPHER** (Kuznets-Speck et al. 2025, `10.1101/2025.06.27.661814`,
"Fluctuation structure predicts genome-wide perturbation outcomes").
Normalization `L_cg = log(1 + κ Y_cg / Σ_j Y_cj)`, **κ = 1e4**; `C_gh = E[L_g L_h] − E[L_g]E[L_h]`.
Appendix derives: high-count genes → `Cov(L) ≈ Cov(X)` (Poisson-lognormal); distinct low-count genes →
`Cov(L_g,L_h) ≈ κ² m_g m_h (e^{Σ_gh} − 1) ≈ κ² m_g m_h Σ_gh`, so the log1p covariance is **suppressed by
the product of mean rates** and thus less susceptible to low-count noise than the direct latent
estimator.

**Result — it fails.** Scale `a` selected by minimizing mean DE-LFC NMAE on one half of the H1
perturbations (restricted to perturbations with ≥10 significant downstream DE genes) and evaluated on
the other; unchanged prediction has NMAE 1:

| calibration half | selected `a` | held-out DE-LFC NMAE |
|---|---|---|
| Half 1 | **−7.16** | **1.0116** |
| Half 2 | **0** | **1.0000** |
| pooled cross-fitted | – | **1.0057** |

"We found **no nonzero global scale that transferred across perturbations**."

Diagnostics ruling out noise as the explanation: splitting cells in half and estimating the covariance
in each, the **median cosine similarity between columns is 0.93** — the estimate is reliable.
At fixed `a = −10` (≈ the median of `ΔL_tt / C_tt`), weak perturbations are "maybe slightly improved".

**Oracle linear response** — covariance built from a balanced sample of the *perturbation* data (one
global scale per covariance, selected to minimize mean NMAE over all significant DE genes; weak/strong
classes evaluated only afterwards). Optimized oracle scale for balanced all-state: **`a = −8.26`**:

| covariance | DE gene group | eligible perts | DE-LFC NMAE | DE direction agreement |
|---|---|---|---|---|
| Control only | all significant DE | 110 | 0.9998 | 0.5148 |
| Balanced all-state | all significant DE | 110 | **0.9834** | **0.5663** |
| Control only | sig DE, `|log2FC|<0.5` | 101 | 0.9989 | 0.5155 |
| Balanced all-state | sig DE, `|log2FC|<0.5` | 101 | 0.9823 | 0.5530 |
| Control only | sig DE, `|log2FC|≥0.5` | 78 | 1.0010 | **0.5000** |
| Balanced all-state | sig DE, `|log2FC|≥0.5` | 78 | 0.9814 | **0.6132** |

**Why it fails — signal dilution**, by the law of total covariance
`C = E_P[Cov(L|P)] + Cov_P(E[L|P])`. Target-excluded cosine with the true response in log1p-CP10K space:

| covariance component | mean cosine with true response |
|---|---|
| **Within-state** | **0.00** |
| **Between-state** | **0.24** |
| **Total** | **0.06** |

"The between-state term that carries the perturbation response contributes only **5.8%** of the total
target variance and so its contribution to the total covariance is diluted away."

His conclusion: "Whatever representation we try to learn needs to have some way of **separating relevant
cells from the irrelevant**, whether by conditioning on target expression or by using regression on
other perturbation datasets."

*Relevant to us: our control-covariance experiment already failed, and our "context conditioning by
target expression (E08)" is on the refuted list. Sheldon's 0.24 between-state cosine is a useful upper
bound on what any covariance-derived predictor could reach even with oracle access.*

---

## Post 6 — Sheldon, "Baselines II: Transfer" (2026-09-29) — newest post

His own summary: (a) matching the transfer space to the scoring space gives the best effect transfer,
and that is **log1p-CP50K**; (b) other screens all have weak effect transfer but contribute a large
amount of noise, and **averaging primarily drags down the noise**; (c) transferring the average effect
reaches **0.098 overall**.

Evaluation substrate: the 5 high-coverage contexts (K562, CD4+ T, HCT116, HEK293T, KOLF2.1J) cover
**110 perturbation targets and 7,446 shared genes** on H1 — "because the Replogle GWPS screen in K562
removes any genes with fewer than about 2 CPM. Removing it widened the gene universe to about 18k but
**did not change our results**."

### The pseudocount family — the cleanest new idea in these posts

`φ(x) = log(x + c)`, with the transfer equation `φ(x̂_p) = φ(x_0) + φ(y_p) − φ(y_0)` giving
```
x̂_p = (x_0 + c) · (y_p + c)/(y_0 + c) − c
```
`c → 0` is the pure ratio; `c = 1` is log1p; `c → ∞` is additive. Equivalently
`x̂_p − x_0 = w(c)(y_p − y_0)` with `w(c) = (x_0 + c)/(y_0 + c)`, so **`c` is the crossover expression
level** between multiplicative (genes ≫ c) and additive (genes ≪ c) transfer. Too low amplifies noisy
low-count genes; too high imports the donor's bias.

Donor-to-donor transfer over **20 ordered pairs** of the 5 screens, sweeping `c`: peak almost flat
between **10 and 30**. He then shows the optimum **tracks the scorer**:

| scoring space `c_eval` | 1 | 20 | 100 |
|---|---|---|---|
| best transfer `c`, donor to donor | **1** | **10** | **30** |

Reason: "PDS and MSE are both pseudobulk normalized to 50k counts before log1p. That means the scorers
use a pseudocount of **20** in their log1p normalisation." (Confirmed by `bulk_target_sum: 50000.0`.)
He fixes **`c = 20`**. K562 is the best-predicted response across the datasets.

### Direct transfer from each screen (c = 20, against H1)

| Source | Retrieval (raw PDS) | Cosine | MSE ratio |
|---|---|---|---|
| K562 GWPS | **0.852** | 0.078 | 3.87 |
| HCT116 | 0.779 | 0.053 | 4.45 |
| HEK293T | 0.760 | 0.041 | 3.47 |
| KOLF2.1J | 0.740 | 0.072 | 4.32 |
| CD4+ T | 0.701 | 0.054 | **2.06** |

"The retrieval scores are very good, despite the cosine similarity being close to orthogonal and the MSE
ratio being substantially greater than 1." **"Surprisingly, the other stem cell like type (KOLF) is not
the best transfer to H1."** The equal-screen average beats every single context on every metric
(bootstrap 95% CIs shown).

### Signal decomposition — the most useful table in the corpus

Writing `q = a t + ε`, `ε ⊥ t`, with `a = t·q/t²`, `q_∥² = a² t²`, `q_⊥² = q² − q_∥²`:
```
(q − t)²/t² = [ (1−a)² + extrinsic/t² ]  +  [ sampling/t² ]
                  context mismatch            measurement noise
```
Sampling noise is estimated by **resampling the effect pseudobulk at the same depth with the same mean
per gene, transferring those counts to the scoring space, and taking their variance**.

| Source | UMIs / target | `a` | `q_∥²/q²` | mismatch/t² | sampling/t² | MSE ratio |
|---|---|---|---|---|---|---|
| K562 GWPS | 1.3M | 0.17 | 0.0088 | 1.63 | 2.24 | 3.87 |
| HCT116 | 1.5M | 0.10 | 0.0029 | 1.89 | 2.55 | 4.45 |
| HEK293T | 2.4M | 0.06 | 0.0015 | 1.71 | 1.77 | 3.47 |
| **KOLF2.1J** | **0.8M** | **0.20** | **0.0104** | 1.67 | **2.65** | 4.32 |
| **CD4+ T** | **13.8M** | 0.11 | 0.0090 | 1.77 | **0.29** | **2.06** |
| **equal-screen average** | – | 0.13 | **0.0253** | **1.00** | **0.39** | **1.39** |

His three readings, verbatim in substance:
- "**The KOLF dataset actually has the largest overlap with the H1 screen, but its low depth means its
  error contribution is also larger, explaining the poor transfer.**"
- "The deepest sequenced donor (CD4+ T) has relatively poor effect transfer but its low noise makes the
  overall result still competitive."
- "**Averaging strongly cuts the sampling noise and dampens the contribution from context mismatch**"
  (he notes donor noise is folded into the mismatch term and cannot be isolated here).

Next steps he names: gene-specific regularisation, dimensionality reduction, and multimodal measurements
for context transfer. His next post is a noise analysis plus regularised regressions — **not yet
published as of 2026-10-01**.

### His submission

Rendering recipe and the `+0.015` sparse-scatter result: see the 400-cells section above.

| Metric | VCC 2026 validation | H1 harness v0.4.0 |
|---|---|---|
| **Overall** | **0.098** | **0.103** |
| Perturbation discrimination (PDS) | 0.607 | 0.701 |
| Expression accuracy (MSE) | 0.000 | 0.000 |
| DE log-fold-change accuracy | 0.147 | 0.100 |
| DE direction fidelity | **−0.366** | −0.123 |
| DE direction reach | 0.191 | 0.119 |
| DE significance overlap | 0.006 | −0.177 |

---

## Item 7 — `forrestsheldon/vcc2026-h1-benchmark` (MIT, pushed 2026-09-29)

126 H1 perturbations with ≥400 cells; one fixed 400-cell reference sample per perturbation; all
**38,176** NT cells. Scoring pinned to **`cell-eval2==0.16.0`**, commit
**`5e64833518a6603a0301cbe28185d49c30f4a986`**, CPU **`pdex==0.3.0`**. Source constants in `scorer.py`:
`CELLS_PER_TARGET=400`, `N_TARGETS=126`, `N_CONTROLS=38_176`, **`N_GENES=18_080`**, **`N_DE_GENES=10_780`**.
It calls `EvalConfig.from_preset("vcc2026")` and changes only `pert_col`, `device`, cache paths and the
DE backend, so it is a faithful wrapper rather than a reimplementation.

Prediction contract: integer counts in sparse `X`; exactly **50,400** cells (400 × 126); the exact
**18,080**-gene H1 axis in order; one obs column `target_gene`; no control cells; cell totals 1 to 1e6.
Setup downloads the **15.48 GB** H1 training object from
`storage.googleapis.com/arc-institute-virtual-cell-atlas/virtual-cell-challenge/2025/train/adata_Training.h5ad`
(sha256 `a09977…9c02b`) and extracts a 537 MB control-only H5AD. `score-fast` skips prediction-side
Wilcoxon and reports only PDS + the expression-MSE family.

**Score scale, v0.4.0 — the key README passage:**

> Since 0.4.0, `b` is built the way the VCC 2026 scorer builds it: the control-mean profile (an
> equal-weight average of each non-targeting guide's mean counts), emitted as identical fractional cells
> for every perturbation and scored as an ordinary prediction. **Identical cells have zero variance, so
> Wilcoxon calls most genes significant with signs that agree with the reference at chance, and DE
> direction fidelity's zero sits at about 0.5** (0.498 here; 0.506–0.523 on the 2026 validation
> contexts). Versions up to 0.3.0 used a generic-response baseline emitted by resampling real control
> cells, **whose fidelity zero was 0.067**; that scale has been removed.

| metric | `b` (H1, 0.4.0) | `b` (2026 validation, published) |
|---|---|---|
| PDS | 0.500 | 0.500 |
| expression MSE | 1.002 | 0.986–0.992 |
| DE log-FC NMAE | 1.003 | 1.0009–1.0017 |
| DE direction fidelity | 0.498 | 0.505–0.522 |
| DE direction reach | 0.034 | 0.047–0.097 |
| DE significance overlap | **0.128** | **0.021–0.037** |

> **The overlap zero is roughly each target's reference DE count over the genes tested, and H1 targets
> have many more DE genes (mean 1,519 of 10,780) than the 2026 targets, so overlap scores are harsher
> here.**

**Derived number (mine, not his):** apply his own estimator to the 2026 contexts. `b_jac = 0.021–0.037`
and `1519/10780 = 0.141 ≈ 0.128` validates the estimator on H1. If the 2026 DE-gate universe is of the
same order (~10–11k of 18,533), the 2026 contexts have roughly **220–410 reference DE genes per
perturbation**, versus H1's 1,519 — **a 4–7× smaller `n_real`**. Treat as an estimate; it is checkable
directly against any scored arm's `per_target.csv`.

Unchanged-control baseline `avg_score ≈ −0.302589039549783`.

**The four scored submissions — the most valuable table in the repo:**

| submission | leaderboard | H1, 0.4.0 | H1, `vcc2026-val-1` |
|---|---|---|---|
| control resampling | **−0.304** | −0.303 | −0.304 |
| **transfer, a = 1** | **0.083** | 0.091 | 0.108 |
| **transfer, a = 0.13** | **−0.183** | −0.157 | −0.160 |
| **transfer, a = 1, scattered sparse rises** | **0.098** | 0.103 | 0.122 |

Two measured results here matter:
1. **Shrinking the effect to the regression-optimal scale `a = 0.13` costs −0.266 on the real board**
   (0.083 → −0.183). Independent confirmation of our "magnitude rescaling for mse" refutation, now with
   a board-measured magnitude.
2. **Scattering single counts into sparse gene columns is worth +0.015 on the real board.**

`calibrations/vcc2026-val-1.json` carries the board's own raw scores for his control-resampling entry
(`Td8NrsH2aoBlrcqxbeDc`, "construct-balanced control resampling, 400 cells per target-context, seed 0"):
`pds_cosine −0.004951375760924769`, `expr_mse_unbiased_capped_norm 0.0`,
`de_wilcoxon_lfc_nmae −0.005313183600212712`,
**`de_wilcoxon_direction_fidelity_yield_raw −1.7214296946257555`**,
`de_wilcoxon_direction_reach_raw −0.007889270403560343`,
`de_wilcoxon_sig_jaccard −0.08257457904469546`.
His inferred 2026 panel baselines: pds 0.4877606610758203, nmae 1.0014971332893385,
**fid 0.5487806989793558**, reach 0.03464144398644871, jac 0.032670955946388476 (MSE keeps H1's
1.002195816835784 because a clamped control score cannot identify `b`).
His H1 split-half anchors: pds 0.9779936507936509, mse 0.004154934689019054, nmae 0.3337499715409945,
fid 0.8675529260414636, reach 0.9845991819667391, **jac 0.4283112183474883**.

Note: because the control-resampling entry has real cell-to-cell variance, its **raw** fidelity is ≈ 0
(back-solving `(u − b)/(r − b) = −1.7214` with his `b`/`r` gives `u ≈ 0.000`). A well-behaved,
realistically-dispersed submission calls almost nothing significant, scores `k/n_real ≈ 0`, and lands at
**−1.72**. That single member is why every naive baseline sits at −0.30 overall.

---

## Contradictions and disagreements between sources

1. **Cells per perturbation.** Baali presents 400 as a property of the submission ("A submission consists
   of simulated cells: 400 for every (context, perturbation) pair"); Sheldon's harness enforces exactly
   400. The `cell-eval2` scoring contract says **"the number of predicted cells per perturbation is
   unconstrained."** Not a true contradiction — §7 names two contracts — but Baali's framing conceals it,
   and only the upload gate forces 400.
2. **Replogle K562 perturbation count:** Baali **9,866**; Sheldon **9,870**. Both report **272/300**
   panel coverage.
3. **Zhu 2026:** Baali splits it into three screens (**12,633 / 12,665 / 12,660** perturbations, coverage
   **297 / 297 / 296**); Sheldon reports one row, **12,730** perturbations, **297** covered.
4. **Baali's cross-cell-type agreement range:** prose says "**0.016** to 0.037" but his own figure's
   lowest listed different-cell-type pair is **0.026**, with "the remaining 7 pairs … every one below
   0.03". The 0.016 does not appear in the figure.
5. **Fidelity baseline:** Arc's doc gives **0.505–0.522**; Sheldon's README repeats "0.506–0.523"; his
   inferred calibration value is **0.5488**. His inferred value is an estimate from one entry and should
   not be preferred to Arc's measured range (or to our regressed 0.51259).
6. **LaPierre vs. everyone on the DE ceiling** — these *agree* and are worth pairing: LaPierre measured a
   technical replicate at **~39%** DE overlap in 2025; Arc's 2026 `sig_jaccard` split-half replicate
   anchor is **0.375–0.423**. The same ceiling, independently measured, two years apart.
7. **LaPierre's Wilcoxon mechanism is wrong** (cross-gene rank leapfrogging); Sheldon gives the correct
   one (normal approximation fails for sparse genes). Our `BLOG_REVIEW` already caught this.
8. **Score clipping.** LaPierre's central 2025 complaint ("the biggest mistake was clipping negative
   scores to 0") **does not apply to 2026**: "Values above 1 occur and are reported rather than clipped …
   Negative values can also occur … and are likewise reported."
9. **Baali's source-expression gate vs the official gate.** He zeroes genes below 5 CPM in *the source
   screen's* controls; the scorer gates on *the reference context's* controls. These are different gene
   sets and his choice discards genes that are silent in the source but movable and scored in the target.
10. **"Closest lineage transfers best" is false.** Baali reasons that context A (Jurkat) is the only
    lineage-matched context and treats that as the favourable case; Sheldon measures that **KOLF2.1J, the
    closest line to H1, transfers worst of five** (retrieval 0.740) despite having the **highest effect
    alignment** (`a = 0.20`, `q_∥²/q² = 0.0104`) — because it is the shallowest (0.8M UMIs/target).
    Alignment and transferred score are decoupled by depth. Our refutation of lineage/DepMap-similarity
    corpus weights is consistent with Sheldon's measurement.
11. **Context identity is independently corroborated.** Sheldon (post 9, HPA, 1,206 lines, Spearman over
    3,000 HPA-variable genes) and Baali (DepMap 24Q4, 1,673 lines, cosine on 3,000 variable genes,
    reference-mean-centred) agree: **A = Jurkat E6.1, B = HeLa, C = CAL-33**. Two atlases, two statistics,
    same answer. (Of limited use: the final phase is contexts D/E/F.)

---

## Consolidated register of what does not work, with evidence

| Claim | Evidence | Source |
|---|---|---|
| Zero-variance / identical predicted cells | **≈ −0.81** overall; DE tests degenerate **and** MSE forfeits the jackknife correction (`B = 0`, `ρ = 0`), reading above 1 | Baali; cell-eval2 §2 |
| Control-covariance linear response (CIPHER-style) | no nonzero global scale transfers; held-out NMAE **1.0116 / 1.0000 / 1.0057** vs 1.0 for no change; covariance estimate is reliable (split-half column cosine **0.93**), so it is not a noise problem | Sheldon post 5 |
| Oracle covariance built from perturbed cells | still nearly useless: NMAE 0.9834, direction agreement 0.5663; between-state term is only **5.8%** of target variance; within-state cosine with the true response **0.00** | Sheldon post 5 |
| A single best-matched source screen | the equal-screen average beats **every** single context on **every** metric | Sheldon post 6 |
| Lineage matching as a source-selection rule | KOLF2.1J (closest to H1) has the **worst** retrieval of five | Sheldon post 6 |
| Shrinking magnitude to the regression-optimal scale | `a = 0.13` scores **−0.183** vs `a = 1`'s **+0.083** on the real board | Sheldon repo README |
| A fixed cross-context global perturbation axis | **−0.088** overall on the 2026 board; nmae **−0.606** | Sheldon post 3 |
| Foundation models vs the mean-response baseline | scPerturBench: scGPT/Geneformer frequently fail to beat it; Ahlmann-Eltze: none of 5 foundation + 2 DL models beat simple linear baselines | Baali, citing `10.1038/s41592-025-02980-0`, `10.1038/s41592-025-02772-6` |
| Deep learning over pseudobulk kernel ridge (2025 metrics) | GNNs, flow matching and State all beaten by kernel ridge; kernel ridge placed 38/1200, 1st in Pearson | LaPierre |
| Direction-sharpening operations in general | "almost all disturb magnitude as a side effect, and fold-change accuracy charges for that immediately. Several quite different ideas of mine landed on nearly the same overall score" | Baali |
| Calling fewer DE genes | "**Calling more genes than the reference found buys nothing, since the coverage term saturates; calling fewer costs proportionally.**" Matches our measured +0.0051 → −0.2457 sweep | cell-eval2 §4; our own log |

---

# IDEAS NOT YET IN OUR CAMPAIGN

Ranked by expected value. Each entry: what it is, the mechanism, and how to test it. I have excluded
everything already on our validated or refuted lists (`vcc-2026-technical-decisions`), and I flag where
an idea is adjacent to something refuted so it is not mistaken for a retry.

### 1. Correct `docs/scoring_notes.md` and re-derive the call-budget optimum from the formula

**Mechanism.** `F_p = k/max(n_pred, n_real)`. While `n_pred ≤ n_real` the denominator is *pinned at
`n_real`*, so a wrong-sign call costs exactly nothing and a right-sign call is pure gain: extra calls
below `n_real` are **free options**. Above `n_real` the denominator starts moving and extra calls cost
only `(current precision − their precision)`, which is ≈ 0 while `F ≈ 0.5` and the extra calls are at
chance. That is the *entire* explanation of our measured +0.0051 → −0.2457 sweep, and it says the
monotone trend must flatten rather than reverse — so there is no interior optimum to find on fidelity
alone. The only member that pushes back is `sig_jaccard` (union inflation), and per-raw-unit leverage is
`1/0.2965 = 3.37` for fid vs `1/0.3745 = 2.67` for jac, i.e. **fid is 26% more leveraged than jac**, which
is why cutting calls lost.
**Test.** No experiment needed for the correction itself. The one experiment worth running: at our
saturated 12,000-call setting, measure `n_pred` and `n_real` per target from `per_target.csv` and check
whether `n_pred > n_real`. Our note says the scorer finds 6,214 significant genes; if `n_real` on the
challenge panel is really ~220–410 (idea 3), then we are over-calling by **15–28×** and jac is being
crushed for nothing while fid has already saturated. That is a large, cheap, purely-reallocation gain.

### 2. Scatter single counts into near-zero gene columns ("scattered sparse rises")

**Mechanism.** A multiplicative fold change applied to a control cell cannot move a gene whose count is
0 — `f·0 = 0` — so every predicted *induction* of a sparse gene is silently dropped, and those genes are
exactly the ones the scorer can still test (the gate is 5 CPM in control, which at 20,000 UMI/cell is
~0.1 counts/cell, i.e. mostly-zero columns pass the gate). Injecting single counts into the column
restores a testable up-move, creating both a `n_pred` call and a correctly-signed `k` contribution.
**Measured value: +0.015 overall on the real 2026 validation board** (0.083 → 0.098), the only
board-measured rendering delta published by anyone.
**Why it may not be in our emitter.** Our `match_mean` moves means independently of the tilt and already
produces 560 significant calls at budget 120, so we may get some of this for free. But "scatter counts
into zero columns to make an *up*-move representable" is a distinct, directional operation.
**Test.** Our emitter is deterministic and our effects are sha256-pinned, so this is a clean single-arm
A/B: hold effects fixed, add the sparse-rise scatter, score on H1 and at least one independent context,
then price with the measured transfer ratios (jac 127%, fid 44%). **Constraint to respect:** the upload
cap is 4,750,000,000 stored entries = **13,194 nnz/cell** at 360,000 cells; a real 20,000-UMI cell has
~5,900 detected genes, so there is ~2.2× headroom but it is finite — budget the scatter, do not broadcast.

### 3. Measure `n_real` on the challenge panel and stop inferring it

**Mechanism.** Every DE member is defined relative to `n_real` (fid's denominator, reach's pool and
denominator, nmae's gate and its `min_gate_size = 10` cohort filter, jac's reference set). Arc's own
estimator — "the overlap zero is roughly each target's reference DE count over the genes tested" —
validates on H1 (1519/10780 = 0.141 vs `b_jac` 0.128) and implies the 2026 contexts carry only
**~220–410** reference DE genes per perturbation, **4–7× fewer than H1's 1,519**. If true, every
call-budget, ranking and gate decision we tuned on H1 is tuned on a panel with the wrong `n_real` scale,
which is a candidate explanation for our oddly-shaped transfer ratios (nmae 149%, jac 127%, fid 44%,
reach 26%).
**Test.** Read `n_real` per target directly out of a scored arm's per-target outputs on the challenge
panel (we already have scored board entries and the authenticated API). Then recompute the H1→board
transfer ratios *conditioned on* `n_real`, and rebuild the H1 validation panel by **subsetting to the 126
H1 targets whose `n_real` is in the challenge panel's range** rather than using all of them. That gives
us the "untouched holdout whose response strengths resemble the challenge" our own notes say we need.

### 4. Build the untouched cross-context holdout from Jiang 2025's six same-protocol lines

**Mechanism.** Our notes state the blocking problem plainly: "H1 and RPE1-128 are now tuned-on
development data. **Need an untouched study/context holdout before choosing the next architecture.**"
Sheldon's evaluation ladder supplies exactly the right instrument, and it is a dataset family we have no
scripts for. **Rung 3** — Jiang 2025, **6 cell lines (A549, MCF7, HT29, HAP1, BxPC3, K562), one Parse
protocol, 218 perturbations each, 581–1,148 median cells/pert** — holds the measurement operator `f_g`
fixed and varies only the biology, so it isolates *biological* transfer with no protocol confound. That
is the single cleanest measurement of the quantity our whole model is betting on. **Rung 2** — Replogle
K562 (10x) × Jiang K562 (Parse), **187 shared genes** — holds biology fixed and varies only the method,
isolating the pure measurement batch effect, which no experiment of ours currently separates.
**Caveat:** Jiang covers only **9 of the VCC-300**, so it is useless as a *source*; its value is entirely
as an **evaluator**.
**Test.** Fit our production effect model on 5 of Jiang's 6 lines, predict the 6th, score with our local
scorer on the 218-perturbation panel; repeat leave-one-line-out. Pre-register the bar before looking.
Then run the Replogle×Jiang K562 pair to get a numeric split of our error into "measurement" and
"biology", which tells us whether gene-specific capture correction is worth building at all.
DOI `10.1038/s41556-025-01622-z`; McFaline's 3 GBM lines (`10.1016/j.xgen.2023.100487`, 23 VCC targets)
and Nadig HepG2↔Jurkat (`10.1038/s41588-025-02169-3`, GEO **GSE264667**) are further rungs.

### 5. Re-express the transfer in `log(x + 20 CPM)` instead of a clipped log2 ratio

**Mechanism.** `x̂_p = (x_0 + c)(y_p + c)/(y_0 + c) − c` interpolates continuously between the pure ratio
(`c→0`) and the pure additive shift (`c→∞`), with `c` acting as the **crossover expression level**:
`x̂_p − x_0 = w(c)(y_p − y_0)`, `w(c) = (x_0+c)/(y_0+c)`. Our shipped `trans_cap 3.0` is a *flat* clip at
±3 log2 — it limits the damage from low-count ratio blow-up but does so uniformly, independent of the
gene's expression. The pseudocount form does the same job **expression-dependently**, which is what the
noise actually is. Sheldon's decisive evidence is not that `c ∈ [10,30]` wins in the abstract but that
**the optimal transfer `c` tracks the scorer's own `c`** (`c_eval` 1→1, 20→10, 100→30), and the scorer's
is pinned at 20 CPM by `bulk_target_sum: 50000`. Working in a different space than the scorer costs
alignment we are currently paying a flat clip to recover.
**Expected channel.** Profile channel (nmae/mse), which per our own measurement transfers at **149%/full**
from H1 — the best-transferring channel we have.
**Test.** Our `trans_cap` experiment is already instrumented, so this is a parameter swap, not new
machinery: sweep `c ∈ {0 (current), 1, 10, 20, 30, 100}` against a fixed effect set, confirm
`c = 0` reproduces the incumbent, and check whether the `c = 20` arm beats `trans_cap 3.0` on nmae without
moving between-target cosine. **Pre-check per our own rule:** verify between-target cosine stays near
**0.0125** before scoring — this reparameterization should not touch it, and if it does, stop.

### 6. Match the reference's rendering statistics: 400 cells at **median 20,000 UMI/cell**

**Mechanism.** The reference's DE table is computed from cells downsampled to a median depth of 20,000
UMI, and Arc states outright that "**cell count and sequencing depth move every metric in the suite**".
Wilcoxon power on the prediction side is set by our emitted depth distribution; if it differs from
20,000 median, our `n_pred` is systematically mis-scaled relative to `n_real` — and `n_pred` is the
driver of both `direction_fidelity_yield` and `sig_jaccard`, our two weakest members. This is a free
calibration with a principled target, not a tuned knob.
**Test.** Measure the median per-cell UMI total of our emitted cells per context; compare to 20,000.
If it differs, add depth matching to the emitter and A/B it. Because our emitter is mean-preserving by
design, the expected signature is pds/mse/nmae unchanged (verifiable bit-identical, as with
`Emitter.grade`) and movement confined to fid/jac/reach. Also worth checking: the DE comparison is
**400 perturbed vs ~18,400 pooled control cells** (46 NT guides × 400), a 46:1 asymmetry — confirm our
local harness reproduces that ratio rather than a balanced one.

### 7. Exploit the `nmae` cohort filter: only 209–261 of 300 perturbations are scored

**Mechanism.** `min_gate_size = 10` drops any perturbation whose reference significant set holds fewer
than 10 genes, so **13–30% of the panel contributes nothing to `de_wilcoxon_lfc_nmae`** while still
contributing fully to `sig_jaccard` (cohort 300), `pds_cosine` (300), and nearly fully to fidelity
(295–300) and reach (290–300). Magnitude accuracy on weak perturbations is therefore **unpriced**, which
means the magnitude policy can differ between strong and weak perturbations at no nmae cost — and weak
perturbations are precisely where aggressive magnitude is cheapest to get wrong.
**Test.** Partition the panel by reference `n_real` (from idea 3), then sweep magnitude scale separately
on the in-gate and out-of-gate partitions. Predicted signature: the out-of-gate partition's magnitude
moves mse and pds but leaves nmae bit-identical — which is itself a strong correctness check on the
implementation. Our refuted "magnitude rescaling for mse" was a *global* rescale; this is a
cohort-conditional one, and the cohort boundary is a published scorer rule rather than a fitted split.

### 8. Adopt the published seed-noise floors as the go/no-go rule for arm selection

**Mechanism.** Arc publishes the SD of the replicate anchor over its 5 splits as a fraction of the span
the score divides by, and says explicitly this is "the scale on which a difference is too small for the
metric to resolve": pds **0.5–1.3%**, mse **0.8–2.2%**, **fidelity 1.5–4.8%**, reach **0.2–0.9%**,
jaccard **0.8–2.2%**, nmae **0.7–2.7%**. In scaled units that makes a fidelity move below **~0.048**
unresolvable, and a reach move below ~0.009 resolvable. Several of our shipped deltas sit near those
bounds (`Emitter.grade` fid −0.0094, jac +0.0079), and our note that "HEK-87 fidelity scale is unstable
(span 0.004)" is a symptom of the same thing.
**Test.** No experiment: encode the six floors in `src/vcc26/evalx/board.py` next to the anchors and have
`board_rescore.py` mark any member whose delta falls below its floor as unresolved. This is purely
defensive — it stops us spending submission slots on noise, which at 0.16396 and rank 255 is the scarcest
resource we have.

### 9. Target `sig_jaccard` deliberately — it has 2.5–2.9× leverage and the leader is absent there

**Mechanism.** An exact reproduction of the reference scores **2.48–2.85** on scaled `sig_jaccard`,
versus 1.00–1.75 on every other member, because the split-half replicate anchor is only **0.375–0.423**
(independently corroborated by LaPierre's ~39% technical-replicate measurement in 2025). A perfect
prediction averages ≈ **1.51** overall, and jaccard supplies more than a third of that excess. Our own
09-11 diagnosis says the leader "earns pds/mse/reach/nmae and ~0 on fid/jac" — so this is the one member
where the top of the board is *not* competing. Arithmetic: moving scaled jac from ~0 to 0.5 is
**+0.083 overall** on its own, and needs raw `J = 0.03032 + 0.5(0.40478 − 0.03032) = 0.218`. At
`n_real ≈ 300` and `n_pred` reduced to ~560, that requires ~154 of the 300 true DE genes inside our call
set — **51% recall**, demanding but specified.
**Test.** This is a target, not a single experiment: it says the next architecture should be selected on
*recall of the reference DE set at controlled `n_pred`*, measured on the panel from idea 3, rather than on
per-target effect cosine. Note our own hard-won rule — per-target cosine is **not** the objective, and
co-dependency pooling improved it 19–26% while costing −0.0334 end-to-end — so the selection statistic
must be DE-set recall with a between-target-cosine guard at 0.0125.

### 10. Share effects only within obligate heterodimers, with a pre-registered discrimination guard

**Mechanism.** METTL3 and METTL14 are obligate heterodimers — neither functions without the other — and
their knockdown profiles correlate at **0.971 with 100% sign agreement, the highest of any pair in the H1
screen**. The biology is deterministic rather than statistical: a complex that cannot function partially
must produce one response. **This is adjacent to our refuted "co-dependency pooling of effects", and the
difference is the reason to consider it:** that experiment pooled over a *learned co-dependency
neighbourhood* and collapsed between-target cosine 0.026 → 0.589. Obligate-heterodimer membership is a
curated, tiny, externally-specified set (CORUM obligate complexes; on the order of tens of pairs in a
300-gene panel), so it cannot collapse the between-target geometry — but it can denoise the shallow
sources (KOLF at 0.8M UMIs/target) exactly where sampling noise dominates.
**Test.** Enumerate the obligate-complex pairs within the 300-gene panel from CORUM before touching any
score. **Gate the experiment on our own rule: compute between-target cosine first and abandon if it moves
off 0.0125.** Then pool effects within pairs only, and score. Low expected value in absolute terms
because the pair count is small; listed here because it is cheap, biologically rather than statistically
motivated, and distinguishable from the refuted version.

### 11. Use Systema's systematic-variation statistic to screen candidate source screens

**Mechanism.** Systematic variation = mean cosine between each perturbation's shift from control and the
average effect over all perturbations, i.e. **the fraction of a screen that is shared stress response
rather than target-specific signal**. Measured: VCC 2025 H1 **0.187**, Replogle K562 **0.32**, Norman
**0.50**, Adamson **0.76**, Systema mean over ten datasets **0.41**. A high-systematic-variation source
contributes mostly the shared axis — which `pds_cosine` cannot reward (it is a discrimination score) and
which our own measurement says explains only `f ≈ 0.05` of true challenge-panel energy. This is a
one-number, no-fitting diagnostic for whether a new source will help the discrimination channel, and we
have added several sources (Ward, PerturbAtlas, LINCS, Orion, KOLF) without it.
**Test.** Compute the statistic for every screen already in `~/vcc-data/raw/`, and for the challenge
panel itself. Check whether it predicts the sign of each source's measured contribution in our existing
ablation record — if it retrodicts the Feng and T-cell results, it becomes a cheap pre-filter for the
next source. Pure analysis of data we already hold; no submission slot.

### 12. Depth-aware (inverse-sampling-noise) source weighting, distinguished from lineage weighting

**Mechanism.** Sheldon's decomposition separates each source's contribution into **context mismatch**
`(1−a)² + extrinsic/t²` and **measurement noise** `sampling/t²`, estimated by resampling the source
pseudobulk at its own depth and measuring the variance it induces in the scoring space. The resulting
table resolves the paradox our refutation of lineage weighting left open: KOLF2.1J has the **highest**
effect alignment of five screens (`a = 0.20`, `q_∥²/q² = 0.0104`) and the **worst** transfer, purely
because it is the shallowest (0.8M UMIs/target → `sampling/t² = 2.65`); CD4+ T has mediocre alignment
(`a = 0.11`) and the best MSE ratio (2.06) purely because it is 17× deeper (13.8M → 0.29). So the right
weight is **alignment ÷ sampling noise**, not lineage similarity — which is why lineage weights failed
and why "drop the T-cell term" also failed.
**Partly present.** Our production model already uses gene-specific SE weighting from DESeq2, which is
the same idea at gene resolution. What is absent is the **screen-level** decomposition and the explicit
`sampling/t²` estimate, and therefore any check that KOLF is being up-weighted after denoising rather
than merely included.
**Test.** Reproduce Sheldon's three-column decomposition (`a`, `mismatch/t²`, `sampling/t²`) for every
source we hold, against a held-out challenge-panel context, by resampling each source pseudobulk at its
own depth. Then compare our current effective weights to `a / (sampling/t²)`. If KOLF (282/300 coverage,
the closest analog to a pluripotent context, highest alignment) is under-weighted relative to that, raise
it and A/B. Note our own measurement that source estimates are **90–96% noise** on this panel
(split-half reliability 0.04–0.10) with disattenuated cross-context conservation **0.23–0.39** — the
decomposition is a way to spend that known noise budget per-source instead of globally.

---

### Watch item

Sheldon's next post is announced as a noise analysis of the donor screens — "to see if we can get bounds
on the simplest types of transfer and what tools we can use to reduce the noise in these" — followed by
regularised regressions. It is **not published as of 2026-10-01**. Given that his decomposition table is
the most useful published artifact so far, that post is worth re-checking before the final phase.
