## 2026-09-11 — Codex continuation: 0.139611 published; second entry queued

Reviewed Claude's `c4d19b8` changes and completed the atlas/denoising work. The useful improvement was the authors' donor-adjusted T-cell DESeq2 estimates combined with the existing GWPS/HCT116 backbone. First entry **`xtnwIjx3k3rdbbNAclcP`: 0.1396112391, rank 126**, versus previous entry 0.1176299916 and previous best 0.1232778329. All five non-MSE scaled metrics improve; raw MSE falls from 6.5403 to 5.1292 but still scores zero. Leader `iCell` remains 0.2872087252.

Bill authorized two entries in this sequence. The native API reports the daily limit reached after the first. The second frozen candidate uses uncertainty-weighted T-cell evidence with the same data, scale and CPU sampler. Three paired CPU seeds average **0.100926 vs 0.099531** locally; two of three improve, while seed 0 regresses. Jurkat improves 0.311975 → 0.314991. This is a modest, mixed validation advantage, not evidence of beating the leader.

Second artifact passed `vcc prep`: 360,000 cells × 18,533 genes, 2,065,886,046 stored entries, no drops/reordering. A one-shot user service, `vcc-second-20260912-deseq.service`, is **active and waiting**. It begins checking official allowance at **2026-09-12 00:01 UTC / September 11 20:01 Toronto**, expires after 24 hours, and submits only if the previous team row and frozen artifact still match. It never retries an ambiguous upload. User lingering was enabled so the service survives the interactive session ending. The second is queued, **not yet submitted**.

Important negative findings: low-rank and raw-atlas models lost on official scoring; covariance transport and functional-neighbor smoothing did not establish a useful improvement; increasing scale helped GPU sampling but hurt the production CPU sampler. The independently selected K562 100-cell panel fails official FID anchor validity and is excluded from six-metric promotion. No invalid scale was overridden.

**57 project tests pass.** Exact code snapshots, data hashes, decisions, and CLI receipts accompany both artifacts. Cloud spend: **$0**. Full evidence, limitations, and the next research block: [SEQUENCE_2026-09-11.md](SEQUENCE_2026-09-11.md).

First receipts: `/home/billmdevs/vcc-data/submissions/20260911_deseq_quarter/`.
Second state: `/home/billmdevs/vcc-data/submissions/20260912_deseq_confident/queue_state.json`.
Campaign state: `/home/billmdevs/vcc-data/campaign/20260911/continuation_state.json`.

# VCC 2026 experiment journal

## 2026-09-11 (later) — Review of Codex's round, board diagnosis, new data, atlas benchmark

Bill asked for a review of Codex's Sept 10 round and a plan to beat the leader, BioInsight
(Illumina) "iCell" at **0.2872**. No submissions in this entry.

### Codex's report checks out numerically

Every headline number in `SEQUENCE_2026-09-10.md` matches its result files: the tile rescoring
(e09 0.2497 → 0.0870), the oracle diagnostic (mse 1.000, overall 1.068), the Feng confirmation
(GPU seeds +0.0150/+0.0135/+0.0129, CPU +0.0121), the learned models (bulk programs r1.0 0.0831
down to r0.0 −0.0665; calibrator 0.0451/0.0716; ridge translation 0.0740 after rescoring) and
batch matching (H1 −0.0003, RPE1 +0.0006). The problems were strategic:

- **Validation panels were weak proxies for the challenge.** H1 had 97 repeatedly tuned
  targets; the RPE1 panels came from the essential-gene library, which the challenge panel
  excludes; the HEK panel was degenerate (median real significant genes 0); the HCT116 panels
  failed reference validity. Nearly every decision rested on H1.
- **The learned models saw no features of the target context**, so they could only denoise or
  reshape source signal, never condition it on the new cell line.
- **The exploratory entry changed source and generator at once.**

### What the leader's row says

| metric | leader raw → scaled | our latest raw → scaled |
|---|---|---|
| pds | 0.873 → 0.828 | 0.739 → 0.528 |
| mse | 0.723 → 0.279 | 6.54 → 0 |
| nmae | 0.856 → 0.243 | 0.959 → 0.068 |
| reach | 0.367 → 0.326 | 0.201 → 0.137 |
| fid | 0.522 → 0.032 | 0.508 → −0.015 |
| jac | 0.036 → 0.015 | 0.026 → −0.013 |

Against our best entry the gap in overall points is pds 0.049, mse 0.047, reach 0.030, nmae
0.026, fid 0.008, jac 0.005. The leader scores almost nothing on fid and jac. **Our 09-08/09
push for DE call volume was tuned on the broken dispersed-anchor scale and aimed at the wrong
metrics.**

### Magnitude sweep with raw values (H1, GPU generator, tile anchors)

| shrink | raw pds | raw mse | scaled overall |
|---|---|---|---|
| zero effect | 0.474 | 1.061 | −0.280 |
| 0.05 | 0.559 | 1.052 | −0.242 |
| 0.2 | 0.722 | 1.179 | −0.114 |
| 0.4 | 0.790 | 1.570 | +0.011 |
| 0.9 | 0.829 | 3.604 | +0.081 |

- Zero-effect generated cells read mse 1.06, so **the generator adds no material offset**.
- A quadratic fit, mse(α) ≈ 3.19α² − 0.043α + 1.06, gives a **noise-corrected alignment of
  about 0.01**. Transferred effects carry per-target specificity (pds 0.83) but almost no
  correctly sized signal. The board entries at shrink 0.7 and 0.9 (raw mse 4.27 and 6.33) give
  the same picture on A/B/C.
- pds falls as effects shrink: generator sampling noise, which pds does not correct, swamps
  small intended effects.

### CRISPRi neighbouring-gene knockdown is strong and context-independent

Genes within 1 kb of the target TSS have mean LFC about −0.8 to −1.1 (HCT116), −1.0 (K562) and
−0.5 (HEK293T), with 25–35% significantly down against a 0.2–0.6% background. The effect decays
with distance: −0.23 to −0.76 at 1–2 kb, −0.1 to −0.35 at 5–10 kb, about −0.1 at 10–50 kb. In
A/B/C, 48/45/43 challenge targets have a scored neighbour expressed above 5 CPM within 1 kb, and
79/70/73 within 10 kb (C5orf22→DROSHA, EPM2AIP1→MLH1, TRIP4→PCLAF, LMBRD2→SKP2). Table:
`~/vcc-data/campaign/20260911/design_audit/challenge_neighbors_10kb.csv`.

### Data

- Downloaded and verified: Nadig raw HepG2 (145,473 cells × 9,624 genes, dense) and Jurkat
  (262,956 × 8,882), and Feng targeted counts (md5 verified).
- **Genome-scale CD4+ T cell CRISPRi Perturb-seq** (Zhu, Dann et al., Cell 2026) uses 10x Flex,
  the challenge's chemistry: 4 donors × Rest/Stim8hr/Stim48hr, MIT license, public S3
  `genome-scale-tcell-perturb-seq/marson2025_data/` (1.84 TB). Downloading the pseudobulk
  (44.6 GB), DE statistics (16.8 GB) and supplementary tables.
- X-Atlas/Pisces (includes genome-wide resting and active Jurkat) is still "coming soon" on
  Hugging Face. The Jurkat genome-wide screen GSE247601 measures only 374 genes: low priority.

### Tooling

- `scripts/pseudobulk_atlas.py`: per-target summed counts in two random halves on the challenge
  axis, GPU accumulation, control-cell reservoir. Verified exactly against direct sums for Nadig
  targets and Orion controls. Building eight screens into `~/vcc-data/atlas/`.
- `src/vcc26/atlas.py` and `src/vcc26/bench.py`: scored-space profiles, split-half noise, exact
  pds and the noise-corrected error ratio (tests in `tests/test_bench.py`).
- `scripts/transfer_bench.py`: leave-one-context-out benchmark over K562, HCT116 and HEK293T
  with challenge-like strong-response panels.

### Plan

1. Run the benchmark to find transfer operators with real alignment; add T cells (10x Flex) as
   the most challenge-like held-out context.
2. Candidates: consensus and denoised multi-source transfer, a neighbour-gene model, magnitude
   calibrated out of context, context conditioning from control expression and covariance, and
   low-noise faithful cell emission (to discuss with Bill before any use).
3. Use board slots as measurement probes of individual components, each with Bill's approval.

## 2026-09-11 — Cross-context design audit: where genuine paired supervision exists

Metadata-only audit of every local perturbation source, plus two remote ones read without
downloading them. Purpose: decide what a context-conditioned model can be trained and validated
on. No training, scoring or submissions. Reproduce with `scripts/design_audit.py`. Outputs are in
`~/vcc-data/campaign/20260911/design_audit/`: `inventory.csv`, `measurements.parquet`,
`pairs_basal_min{20,50,100}.csv`, `challenge_depth_by_group.csv`, `feng_*_replication_min50.csv`,
`depmap_similarity.csv` and `summary.json`.

**Counting rule.** A group counts once. K562 GWPS and K562 essential are one group, the Feng iPSC
lines are pooled as `iPSC` (donor and clone kept for replication analysis), and H1 is separate.
"At depth" means at least 50 cells for a target in a single dataset.

### Challenge targets have at most three unstimulated contexts, and one of them is weak

| groups at depth | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| challenge targets | 5 | 14 | 51 | 203 | 26 | 1 |

Per group: HEK293T 276, HCT116 263, K562 258, iPSC 24, H1 13. RPE1, HepG2 and Jurkat have 0,
because they are essential-gene libraries and the panel excludes common essentials. The production
backbone (K562 + HCT116) has both at depth for 227 targets and either for 294. **Consequence:
per-target transfer can never average over more than about three contexts for most of the panel,
so context dependence has to be learned from non-challenge targets and then applied.**

### Where paired cross-context supervision exists (unstimulated, at depth in both)

| pair | shared targets | what differs |
|---|---|---|
| HCT116 × HEK293T (Orion) | 16,176 | line and knockdown efficiency (75.4% vs 51.5%); same study |
| K562 × HEK293T / × HCT116 | 8,327 / 7,917 | line and study/platform (10x vs fixed-cell FiCS) |
| K562 × Jurkat / × RPE1 / × HepG2 | 1,765 / 1,557 / 1,020 | mainly line (same lab and platform family) |
| K562, RPE1, HepG2 and Jurkat, all four | 713 (1,631 in at least three) | mainly line |
| iPSC pool × K562 / HCT116 / HEK293T | 989 / 987 / 1,029 | line, study and donor mixture |
| H1 × K562 | 128 | line and study; H1 is development data |

The Replogle/Nadig essential screens are the cleanest context-shift supervision: one lab and
platform family across four lines (RPE1, HepG2 and Jurkat share one 2,393-target library). They
include **Jurkat, the only source close to context A** (DepMap Spearman 0.750, versus at most 0.608
for every other source line). Nadig's raw HepG2 (145,473 cells, median 45 cells per target) and
Jurkat (262,956 cells, median 83) are on GEO GSE264667 (5.6 and 9.4 GB) and not local. The local
`state_subsets` copies are normalized 68-target derivatives. Caveat: essential genes are the
strong, conserved response regime, while the challenge panel is non-essential.

### True replication is rare

- **Feng targeted screen is the only replicated design.** 444 targets × 19 iPSC lines from 10
  donors (9 with two clones), 3 guides, 8,241 explicit NonTarget cells, median 74 cells per
  target×line. 404 targets reach depth in at least 10 lines; 311 in both clones of at least 5
  donors. That measures a biological replicate ceiling: how much one knockdown varies between
  sibling clones versus donors. Counts are on figshare (4.48 GB), not local. 5 challenge targets.
- **Feng genome-wide screens are not per-line data.** Non-fitness: 4,959 targets, median 22 cells
  pooled over about 11 lines. Fitness: 2,259 targets, median 41. No target reaches depth in any
  single line, so use them pooled only. Their controls are almost entirely the authors' unassigned
  cells (12 and 36 NonTarget cells). Donor kolf (kolf_2, kolf_3) is in all three Feng screens and at
  depth for 426 targeted-screen targets, so a KOLF2.1J holdout would not be independent.
- **Every Jiang 2025 cell is ligand-stimulated.** 1,628,476 cells, every sample named
  line_pathway, no unstimulated arm. 218 regulators × 6 lines (A549, BXPC3, HAP1, HT29, K562, MCF7)
  × 5 pathways, 3 guides, Rep1/Rep2. Regulators at depth in all six lines: IFNB 60/61, IFNG 54/59,
  INS 42/44, TGFB1 49/52, TNFA 54/55; median 478–1,209 cells per regulator×line. Every line×pathway
  has both replicates except TGFB1 BXPC3 (Rep2 only). Only 9 challenge regulators: ELK1, FOXO4,
  IFNAR2, IFNGR2, MED15, MTF1, SMARCA5, STAT6, ZNF22. Condition/study-shift pairs at depth: K562
  Replogle basal × Jiang K562 stimulated 182; Orion HCT116 × Jiang HT29 191.
- **Replogle, Nadig, Orion and H1 have one guide pair per target.** Replication is only across GEM
  batches (median 30–128 per target), with no replicate line.

### DepMap similarity (descriptive; E07 showed similarity does not set useful source weights)

| context | best DepMap match | closest source lines with perturbation data |
|---|---|---|
| A | JURKAT 0.750 | Jurkat 0.750, HAP1 0.608, HCT116 0.593, K562 0.592 |
| B | HELA 0.660 | A549 0.573, HCT116 0.539 |
| C | CAL27 0.685 | BXPC3 0.610, HCT116 0.590, A549 0.587 |

These reproduce the 09-08 identities. RPE1 and HEK293T are not matched by name in DepMap.

### Proposed next steps (not started; downloads need Bill's go-ahead)

1. Fetch Nadig raw HepG2 and Jurkat (15 GB) and extract exact-parity signatures with the existing
   pipeline, completing the four-line essential set.
2. Fetch Feng targeted counts (4.48 GB) and compute per-line effects, to measure clone versus donor
   versus cell-type variability of the same knockdown.
3. Reserve Nadig HepG2 and Jurkat as the untouched unstimulated holdout: opened only for promotion
   checks, then included when refitting the final model. They are platform-matched to K562/RPE1, so
   they isolate context shift, and Jurkat doubles as the context-A proxy. Develop on Orion
   HCT116×HEK293T, Replogle K562×RPE1 and Feng targeted clone pairs, with Jiang as a labelled
   stimulated auxiliary. H1 and the RPE1 panels remain development data.
4. Then build the paired source summaries (measurement error, basal and target expression, batch,
   protocol and condition labels) for the context-conditioned residual model.

### Tooling and data handling

- `src/vcc26/signatures/rds.py` streams gzip XDR `.rds` files without R and reads past large
  vectors. `scripts/jiang_metadata.py` extracted each Seurat meta.data in 60–136 s (0.6 GB peak on
  TGFB). Synthetic round-trip tests: `tests/test_rds.py`.
- `scripts/remote_h5ad_obs.py` reads h5ad obs through HTTP range requests (15 and 21 MB fetched for
  the Nadig files), including the legacy `__categories` encoding.
- `scripts/orion_census.py` counts Orion cells by target, guide and GEM batch from metadata columns
  in under 2 minutes: HCT116 3.41M cells and 165,777 controls, HEK293T 4.53M and 218,838.
- `scripts/download_feng.py` now skips already-verified files and also fetches the fitness and
  targeted cell metadata (17 MB).
- Jiang label quirks are handled explicitly: 62,827 BXPC3 cells labelled `BXCP3_*` (IFNG and TNFA
  Rep1) and 10,128 IFNB BXPC3 cells labelled `unknown_unknown`.

## 2026-09-11 — Board: exploratory Feng entry 0.1176 (rank 214) now displayed instead of 0.1233

Entry `pPvXJvpe5LtdRrYTNrFH` scored below the published champion on every metric that is not zero:
pds 0.5361→0.5282, nmae 0.0847→0.0681, reach 0.1448→0.1373, fid −0.0134→−0.0153,
jac −0.0125→−0.0127, mse 0. The board shows a team's latest entry, so the displayed rank moved
183→214; validation rank does not carry into the final. The entry changed two things at once: the
Feng source and the GPU generator, which alone scores about 0.004 lower on H1. So Feng cannot be
blamed alone. Still, H1 predicted a gain for exactly this change and the broad RPE1 panel predicted
the loss. **This is the first time the H1 ordering has missed on the board; do not select on H1
alone.** A CPU-generator Feng entry would isolate the cause if a slot is spent on it.

## 2026-09-10 late evening — Authorized exploratory submission

Bill explicitly instructed submission before 23:30 Toronto and then asked to continue
after another usage interruption. Selected **GWPS + HCT116 + Feng, shrink0.9, seed0**,
using the already locally tested GPU generator to meet the short preparation window.
H1 candidate GPU score is 0.096456 versus published-configuration CPU 0.086997;
independent broad RPE1 is worse. This is an authorized exploratory entry, not a
previously passed generalization gate. It changes source and generation backend, so
the board delta will not isolate Feng alone.

Full artifact built: 360,000 cells × 18,533 genes, 2,064,691,126 stored entries.
Build completed around 23:24, but the usage interruption delayed prep/upload orchestration
until 23:34. **The 23:30 deadline was missed.** Official prep passed. Upload completed at **23:40:44 Toronto**, with matching checksum
and a server scoring job created. Entry: **pPvXJvpe5LtdRrYTNrFH**. Status and immutable input manifests are under
`~/vcc-data/submissions/20260911_feng_exploratory/`.

## 2026-09-10 — Codex audit: local comparator corrected; previous MSE ceiling withdrawn

Read [the new campaign report](SEQUENCE_2026-09-10.md) before using historical numbers below.

**Round complete: no new submission.** Feng's H1 gain survives three GPU seeds and
the production CPU generator (0.086997→0.099115), but broad RPE1 regresses
0.098104→0.087098. Do not add it globally. Batch-matched Orion references were
extracted from 476 targets and 165,777 controls; they are effectively neutral in
the tested H1/RPE1 comparisons. Two HCT116 fixtures fail official reference
validity checks; do not force them through scoring. The broad RPE1 fixture
`RPE1-dc546cf9f0f9a413` is valid, with its 100-cell real-depth limitation recorded.
Resume state: `~/vcc-data/campaign/20260910/sequence_state.json`.
The generic scorer helper had used dispersed baseline cells; the published comparator
uses identical mean-response cells. Explicit `--emit tile` is now the default, with a
separate content-identified bundle namespace. Rescoring the same CPU H1 champion changes
local overall **0.249735 → 0.086997**. The actual board score remains **0.123278**.

Earlier squared-median-cosine reasoning did **not** establish a bound on the official
noise-corrected MSE ratio, nor a universal 0.100 cosine threshold. The diagnostic now
separates pooled uncorrected geometry from official numerator/denominator calculations.
Latest entry raw MSE is **6.333145**; 4.274 referred to an earlier entry.

New source-only PCA, paired-screen ridge, nonlinear calibration and pooled-expression
PCA were trained and independently tested on H1. None improved the controlled GPU
reference. A new Feng non-fitness iPSC reference improves corrected GPU H1
**0.081482 → 0.096456**, but independent confirmation is required. HEK's fidelity
scale is unstable (span .004212, replicate-split SD .050348); use raw metrics and
quiet-target behavior, not its extreme scaled overall, for diagnosis.

An oracle known-answer diagnostic recovers MSE1.0; it is explicitly excluded from
model selection and submission. Full methods, immutable artifact paths, negative
results and the continuing sequence are in the report. Historical entries follow
unchanged for provenance; their claims are superseded where corrected here.

## 2026-09-10 — BOARD 0.1233, rank 183/841. Local ordering now 4-for-4.

Submitted (single slot): calibrated generator, gwps+hct116, shrink **0.9**.
**0.1233, rank 183** (from 0.1173, rank 199). pds 0.5361, fid −0.0134, reach 0.1448,
nmae 0.0847, jac −0.0125, mse 0.

Local predicted +0.0037, board delivered **+0.0060** — local *ordering* has now predicted the
board correctly on four consecutive comparisons, while local magnitude has understated it
twice and overstated it twice. Keep using ordering only.

Trajectory: −0.3046 → −0.1996 → +0.1021 → +0.1173 → **+0.1233**. Leader 0.2630 (Illumina),
#2 0.2497. fid and jac are both converging on zero from below (fid −1.716 → −0.013).

**Raw mse read off the leaderboard: 4.274.** Independent confirmation of the alignment
diagnosis — our predicted profiles sit ~4.3× further from truth than the control itself does,
exactly as `1 + r² − 2·r·cos` predicts for r=1.42, cos=0.067 (≈2.8, plus sampling correction).
Rescaling to the optimum would land at ≈0.996, still under the 0.99 baseline, still clamped to
0. Confirms: mse is unreachable without better alignment, and no scale tuning changes that.

**Leaderboard viewing note (asked today):** member area → Leaderboard → **"Prior Rankings
(validation panel)"** tab (the default "Final Week" tab shows a placeholder — final-phase
framing is part of the known banner bug), then Search by team name or the "My team" filter.
One row per team, always the *latest* submission only. Per-entry history comes from
`vcc status <entry-id>`; some superseded entry IDs stop resolving, so `experiments/log.csv`
is the durable record. The "rankings are frozen" notice is also wrong — our rank moved
189 → 199 overnight purely from other teams' submissions.

## 2026-09-10 — E08: context-conditioned transfer refuted (third mechanism to fail)

Scaled each target's whole effect vector by a saturating function of that target's own
control expression in the context, normalized so the median target keeps full magnitude
(`TransferLibrary.target_scale`, tested). Motivation: every context currently receives the
*identical* effect vector, so predictions differ across A/B/C only through resampled control
cells, not biology — a structural ceiling on alignment.

Mechanism reach on the challenge is real: at half-saturation 20, 184/300 targets get
meaningfully different predictions across contexts (263/300 at 60), versus 0 today.

| half-saturation | overall | pds | jac | fid | nmae |
|---|---|---|---|---|---|
| off (baseline) | **0.2460** | **0.7287** | **0.1009** | **0.5676** | −0.0155 |
| 5 | 0.2420 | 0.7155 | 0.0911 | 0.5525 | −0.0146 |
| 20 | 0.2302 | 0.6696 | 0.0868 | 0.5439 | −0.0166 |
| 60 | 0.2209 | 0.6347 | 0.0886 | 0.5361 | −0.0252 |

**Monotonically harmful** — the more context-conditioning, the worse, with pds degrading
steadily. The premise ("a lowly expressed target has less to remove, so responds less") does
not hold in the data, or is already absorbed by the transferred effect itself: a gene only
carries a reference signature because it was expressed enough to be screened there.

*Caveat honestly stated:* H1 is a single-context fixture, so this measures the within-context
redistribution component, not the cross-context differentiation that motivated the idea. But
the redistribution harm is large exactly at the half-saturations where differentiation would
bite (−0.016 to −0.025), so betting our one daily slot on an unmeasured benefit outweighing a
measured harm is a bad trade. Not submitted.

Running tally of refuted mechanisms: hard selection (E03), evidence moderation (E04), extra
corpora (E05), lineage-based weighting (E07), context conditioning (E08). Every one of them
tried to *redistribute or restrict* existing signal. None raised alignment. That is now a
strong prior: the remaining upside is in acquiring better signal (a learned model, or
reference data closer to the challenge panel's non-essential genes), not in reshaping it.

### E09 — shrinkage was mistuned for the calibrated generator (the day's actual win)

Shrinkage had only ever been swept with the bootstrap engine. The calibrated engine has a
different count model, so its optimum is not the same:

| shrink | overall | pds | jac | fid | nmae | pred_n |
|---|---|---|---|---|---|---|
| 0.7 | 0.2460 | 0.7287 | 0.1009 | 0.5676 | −0.0155 | 1649 |
| **0.9** | **0.2497** | **0.7422** | 0.1150 | 0.5853 | −0.0538 | 2560 |
| 1.2 | 0.2440 | 0.7518 | **0.1273** | **0.5992** | −0.1126 | 3664 |

A clean interior optimum at 0.9: pds/jac/fid keep improving with magnitude all the way to 1.2,
but nmae degrades faster past 0.9, so overall turns over. New local best **0.2497**.

**Submitted (single slot today):** calibrated generator, gwps+hct116 equal weights, shrink 0.9.
Gate: 1,952 calls/target, 0 silent. The gate's jaccard-ceiling warning is not binding — our
board jaccard (raw ≈0.023) sits far below the ~0.06 cap that volume implies.

A note on tuning discipline: this gain came from re-testing an *old* parameter after a
component changed underneath it, not from a new mechanism. Worth remembering, since five
consecutive new mechanisms failed while a stale hyperparameter was quietly costing 0.004.

## 2026-09-09 — BOARD (both slots): +0.1173, rank 189. Calibrated generator confirmed.

Slot 2 (calibrated gamma-Poisson generator, gwps+hct116, shrink 0.7): **+0.1173, rank 189**
— pds 0.5191, fid −0.0343, reach 0.1404, nmae 0.0970, jac −0.0185, mse 0.0000.
Beats slot 1 by **+0.0152** where the fixture predicted +0.0099: local ordering held again,
and the board delta was slightly larger than the local one.

Board history:

| date | entry | Overall | pds | fid | jac | mse |
|---|---|---|---|---|---|---|
| 09-08 | zero anchor | −0.3046 | −0.024 | −1.716 | −0.083 | 0 |
| 09-08 | v0 (sig-gated) | −0.1996 | 0.157 | −1.416 | −0.004 | 0 |
| 09-09 | full transfer | +0.1021 | 0.467 | −0.067 | −0.019 | 0 |
| 09-09 | **+ calibrated gen** | **+0.1173** | **0.519** | **−0.034** | −0.019 | 0 |

### mse diagnosed: alignment-limited, and the target is quantified

`scripts/mse_diagnostic.py` on the best candidate (calibrated, gwps+hct116), H1 fixture,
97 targets, in the metric's own profile space (sum counts → TS=5e4 → log1p):

| quantity | value |
|---|---|
| ‖predicted effect‖ / ‖measured effect‖ | 1.42 |
| **cosine(predicted, measured)** | **0.067** |
| error-optimal rescale α* | 0.049 |
| targets currently reducing error | **0.0%** |
| genes our references can move | 17,351 / 18,080 (**96%**) |

At the error-optimal scale the residual is ‖D‖²(1 − cos²), so **cos² is the best achievable
error reduction at any scale**: 0.44%. The context-mean baseline already achieves ~1.0%.
That is precisely why mse reads exactly 0.0000 — not overshoot, and not coverage (96% of the
axis is movable). **It is alignment.**

Two consequences:
1. **Rescaling is a dead end.** α*≈0.05 would minimize squared error, still fail to beat the
   baseline, and gut fid/jac (which need magnitude to cross the detection threshold). Do not
   spend a submission on a magnitude split.
2. **The campaign now has one central number: expression-space cosine, currently 0.067,
   needs > 0.100** (≈1.5×) for mse to leave zero. That is a modest, concrete target — and
   alignment is the shared upstream cause of *every* metric, so raising it lifts pds, fid,
   jac and nmae at the same time. This, not metric-specific tuning, is the main line.

Note this also explains the pds/mse split: pds only needs our effect to resemble its *own*
target more than the other 299, which 0.067 alignment can do (board pds 0.519), while mse
needs absolute error reduction, which it cannot.

### E05 — a third reference context HURTS, and cosine predicts it

| config | overall | cosine | pds | jac | fid |
|---|---|---|---|---|---|
| gwps + hct116 | **0.2460** | **0.067** | 0.729 | 0.101 | 0.568 |
| gwps + hek293t | 0.2277 | 0.062 | 0.662 | 0.094 | 0.555 |
| gwps + hct116 + hek293t | 0.2258 | 0.063 | 0.648 | 0.086 | 0.542 |

**Reference quality beats reference count.** HEK293T (Orion median on-target knockdown 51.5%,
vs HCT116's 75.4%; near-triploid embryonic kidney) is a weaker screen, and adding it *lowers*
the score. The cause is our combiner: an unweighted mean across corpora lets a noisy reference
drag the estimate toward noise.

**Cosine tracked overall across all three configs** (0.067/0.062/0.063 vs 0.2460/0.2277/0.2258),
confirming the alignment framework and giving us a screening proxy that skips full scoring.

### E06 — weighted aggregation works; the combiner is a real lever

| config | overall | pds | jac | fid |
|---|---|---|---|---|
| **gwps×2 + hct116** | **0.2479** | **0.7344** | **0.1048** | **0.5730** |
| gwps + hct116 + hek×0.25 | 0.2457 | 0.7077 | 0.0979 | 0.5629 |
| gwps + hct116 (equal) | 0.2460 | 0.7287 | 0.1009 | 0.5676 |
| gwps + hct116 + hek×0.5 | 0.2374 | 0.6878 | 0.0935 | 0.5524 |
| gwps + hct116×2 | 0.2371 | 0.6931 | 0.0987 | 0.5632 |

Both directions are monotone: down-weighting HEK293T recovers the score it destroyed
(0.2258 → 0.2374 → 0.2457 → 0.2460 when excluded), and K562 is worth more than HCT116 on this
fixture (0.2479 > 0.2460 > 0.2371). New local best: **0.2479**.

### Is K562's advantage lineage or screen quality? (E07, running)

Not yet answerable, and the two imply opposite strategies, so do not assume. K562-GWPS is also
by far our deepest screen (1.99M cells, genome-wide), and H1 is a pluripotent stem line with no
lineage claim on K562 — so "quality" is at least as plausible as "similarity" for why it wins.

**DepMap similarity of the challenge contexts to our available references** (rank correlation
of control pseudobulk, computed today):

| context | best match | HCT116 | K562 |
|---|---|---|---|
| A | JURKAT 0.902 | 0.775 | 0.774 |
| B | HCT116 0.807 | **0.807** | 0.741 |
| C | HCT116 0.823 | **0.823** | 0.740 |

### E07 — lineage does NOT drive weighting. Do not build per-context weights.

RPE1 held out (epithelial, 120 targets), references K562-GWPS + HCT116:

| config | H1 (stem) | RPE1 (epithelial) |
|---|---|---|
| equal | 0.2460 | **0.2058** |
| K562 ×2 | **0.2479** | 0.2025 |
| HCT116 ×2 | 0.2371 | 0.1923 |

**Lineage predicts the wrong answer.** HCT116 is epithelial, RPE1 is epithelial, and weighting
HCT116 up is the *worst* option on RPE1 — as it was on H1. The consistent pattern across both
fixtures is about the references themselves, not their relationship to the target.

Read carefully, though: K562×2 wins on H1 (+0.0019) and loses on RPE1 (−0.0033). Those are
small and opposite, so **the K562-vs-HCT116 balance is within noise; only down-weighting the
clearly weaker HEK293T is a real and consistent effect** (0.2258 → 0.2460, replicated
monotonically). Conclusion: keep equal weights on the two good corpora, exclude or heavily
down-weight HEK293T, and **do not spend effort on per-context similarity weighting** — the
DepMap similarities above must not be used to set weights, since the one experiment that could
justify that mapping refutes it.

Corpus selection and weighting are now closed as a line of work. Every remaining avenue we have
tested — more corpora (E05), reweighting them (E06/E07), selecting within them (E03), moderating
by evidence (E04) — is exhausted or refuted. The bottleneck is unchanged and unmoved:
**expression-space alignment, 0.067 against the 0.100 needed.**

### Next experiment: context-conditioned transfer

Currently the *same* transferred effect vector is applied to A, B and C; predictions differ
across contexts only through the control cells the generator resamples, not through biology.
Since each context is scored separately and then averaged, that is a structural limit on
alignment. The cheap, principled version: condition each gene's transferred effect on its
expression in the *target* context relative to the reference (a gene the target barely
expresses cannot fall much; one it expresses far more strongly may move more). Today this is
only a hard `cpm_gate` at 0.5. A smooth conditioning is the first untested idea that could
raise the cosine rather than redistribute it.

### Superseded plan: mse as the largest untouched lever

mse has read exactly 0.0000 in every run we have ever done — 14 local configs and 4 board
entries — while the leader gets 0.254. Scaled mse is clamped at [0,1] with baseline b≈0.99,
so 0 means our raw ratio never beats the context mean. It is 1/6 of Overall sitting idle.

Do not guess at it. The algebra says the numerator improves only when
`2⟨δ̂, δ⟩ > ‖δ̂‖²`, so the mse-optimal scale is the regression coefficient
`α* = ⟨δ̂, δ⟩/‖δ̂‖²`. Two distinct failure modes produce our 0, and they need opposite fixes:
overshoot (‖δ̂‖ ≫ ‖δ‖, α too large) versus low correlation (δ̂ barely aligned with δ, so no α
helps). Uniform shrinkage at 0.3 did not move mse either, which already argues against simple
overshoot — but that test also degraded the DE metrics, so it is confounded.

**Diagnostic to run first (local, cheap, no submission):** on the H1 fixture compute, per
target, ‖δ̂‖, ‖δ‖, their correlation, and the implied α*, plus the fraction of the 18,533-gene
axis our references can move at all (GWPS carries ~8.2k genes; Orion ~38.6k pre-mapping). If
coverage is the binding constraint, more reference contexts fix mse; if α* is far from 0.7,
a per-metric scale split does (pds is scale-free, so a magnitude change is free there, while
fid/jac want magnitude — the tension is real and must be measured, not assumed).

HEK293T extraction running (chunk 3/36, ~350s each, ~3.5h) as the third reference context.

## 2026-09-09 — BOARD: −0.1996 → +0.1021, rank 625 → 236

Slot 1 (full-effect transfer, gwps+hct116, shrink 0.7, bootstrap generator):

| metric | 09-08 (v0) | 09-09 (slot 1) | delta |
|---|---|---|---|
| **Overall** | **−0.1996** | **+0.1021** | **+0.3018** |
| pds | 0.1572 | 0.4671 | +0.310 |
| mse | 0.0000 | 0.0000 | — |
| nmae | 0.0344 | 0.0961 | +0.062 |
| **fid** | **−1.4156** | **−0.0665** | **+1.349** |
| reach | 0.0309 | 0.1349 | +0.104 |
| jac | −0.0043 | −0.0192 | −0.015 |

The 09-08 diagnosis is confirmed end to end: the entry was silent, not wrong, and removing
source-significance gating fixed it. fid moved 1.35 and pds nearly tripled from the same
change, because a denser, better-populated effect vector also carries more discrimination
signal.

**Local-to-board calibration (the number to plan with): local H1 0.2361 → board 0.1021,
i.e. the fixture overstates by ~2.3×.** Ordering has held so far, magnitude has not. Judge
candidates on local ordering, never on local absolute values, and re-derive this ratio each
time a board result lands.

**Where the remaining gap is** (leader ≈ 0.2419): mse is exactly 0.0000 in every configuration
we have ever run, local or board — a full sixth of the score untouched, where the leader gets
0.254. jac is also still slightly negative on the board. Those two are the next targets;
pds/fid/nmae/reach are now all positive and moving.

## 2026-09-09 — v2 volume control: a clean negative result; the silence bug is fixed

Built on the Codex harness (batch-split fixture, provenance, caching) rather than around it;
its control-leak fix is a genuine correction to my earlier rehearsal.

**E03 — confidence-split volume control (`top_k` + `tail_damp` in `backbone/library.py`).**
Hypothesis: the champion over-calls (1,133 predicted vs 120 reference genes), which caps
jaccard at `n_real/n_pred` ≈ 0.106 and dilutes fid precision; ranking by transfer confidence
and damping the tail should raise both while keeping the full vector for pds/mse geometry.

| tag | overall | pds | jac | fid | pred_n | real_n |
|---|---|---|---|---|---|---|
| champion (no selection) | **0.2361** | 0.706 | **0.0955** | **0.5482** | 1133 | 120 |
| v2_k500_t0.35 | 0.1940 | 0.653 | 0.0415 | 0.4356 | 198 | 120 |
| v2_k250_t0.35 | 0.1883 | 0.653 | 0.0380 | 0.4069 | 133 | 120 |
| v2_k120_t0.15 | 0.1491 | 0.564 | 0.0202 | 0.3196 | 54 | 120 |

**Hypothesis refuted, and the refutation is informative.** `v2_k250` matched the reference
volume almost exactly (133 vs 120) and still lost on every metric. Backing the intersection
out of the raw jaccards: the champion's 1,133 calls capture ≈76 of the reference's 120 genes,
while v2_k250's 133 calls capture ≈11. Direction precision also *fell* (67% → 63%). So the
top of our confidence ranking is no better than its middle: **transferable signal is diffuse,
not concentrated in the largest effects.** Volume matching cannot help until the ranking can
actually separate true from false positives. The sweep is monotonic toward "more genes, less
damping" — the champion is the endpoint of that trend, not a point on the way to something.

Consequence for fid: since `F_p = k/max(n_pred, n_real)`, over-calling costs nothing on fid
so long as precision holds (it becomes plain precision), while under-calling is penalized
linearly. Over-calling only really costs jaccard. With today's ranking quality, over-calling
is the correct policy.

**E04 — evidence weighting also refuted; the generator is the real win.**

| tag | overall | pds | jac | nmae | fid | reach | pred_n |
|---|---|---|---|---|---|---|---|
| **e04_calibrated_s0.7** | **0.2460** | **0.7287** | **0.1009** | **−0.0155** | **0.5676** | 0.0940 | 1649 |
| e04_champion_repro | 0.2361 | 0.7061 | 0.0955 | −0.0320 | 0.5482 | 0.0989 | 1133 |
| e04_ew0.5_s0.7 | 0.2078 | 0.6714 | 0.0609 | −0.0154 | 0.4476 | 0.0824 | 227 |
| e04_ew1.0_s1.0 | 0.1474 | 0.5618 | 0.0543 | −0.0236 | 0.2648 | 0.0269 | 13 |
| e04_ew1.0_s0.7 | 0.1295 | 0.5032 | 0.0448 | −0.0322 | 0.2375 | 0.0236 | 11 |

Scaling effects by `-log10(p_adj)` loses more signal than noise: weakly-supported transferred
effects are still informative, and moderating them collapses call volume (1133 → 227 → 11).
Two independent mechanisms (hard selection E03, continuous moderation E04) now fail the same
way, so treat this as established: **with current reference evidence, broad uniform transfer
beats every attempt to concentrate it.** Stop tuning selection; the next real gains have to
come from better evidence (more reference contexts — HEK293T is extractable, Pisces has
Jurkat pending) or a genuinely predictive per-gene reliability model, not from reweighting
what we already have.

Codex's gamma-Poisson `CalibratedGenerator` is the session's best single change (+0.0099,
and it wins on five of six metrics). It can express technical zeros and preserves
compositional structure, which the bootstrap+thinning engine cannot — consistent with the
"more expressed genes is better" trend. Promoted to the default for challenge builds.

**Two Orion corpus bugs, both caught by Codex's stricter guards.**
1. *Duplicate gene symbols.* Orion annotates 21 symbols under two Ensembl ids each; 4 sit on
   the scored axis (ELFN2, GOLGA8M, MKKS, SPATA13). My original `extract_orion.py` had no
   guard, so those became duplicate `var_names` and one measurement silently overwrote the
   other in `predict()`. Blast radius is 4/18,533 genes, so existing HCT116-based results
   stand, but the guard was right. Fixed at the root in `orion_resumable.py`: duplicate
   symbols now collapse to one column (summing counts), which is correct because the scored
   axis is keyed by symbol — both ids are the same gene.
2. *Control label capitalization.* HCT116 writes `non-targeting`, HEK293T writes
   `Non-Targeting`. Now resolved case-insensitively, requiring exactly one match so a corpus
   with multiple control arms fails loudly instead of silently choosing one.

Also made `p_adj` optional at load (only `evidence_weight` needs it) after my change broke a
Codex test on a corpus without p-values — the test was right; the loader was wrong.

**Board.** Pre-submission gate (`scripts/emitted_calls.py`, new) measured the champion on the
real challenge controls: **median 780 calls/target, 0 silent targets**, versus v0's 3.5. The
silence that floored fid on 09-08 is fixed. Submitted as slot 1. Note the gate exists because
local fixture scores did *not* predict the board's fid collapse — challenge-panel effects are
weaker than fixture effects, so call volume must be measured on challenge data directly.

## 2026-09-08 — Claude handoff reconciled; revised plan and evidence corrections

Planning/documentation update only. No new training, downloads, submissions, or credential tests were performed for this reconciliation. Full continuation plan: [WINNING_PLAN_2026.md](../docs/WINNING_PLAN_2026.md).

- Bill supplied the original campaign decisions and two later Claude summaries. Confirmed operating preferences: solo, workstation 24/7, approximately $500 cloud envelope, daily check-ins, and Bill approves each submission.
- **W&B revocation is reported complete in the later summary**, which records `viewer: null` after the earlier successful identity response. This supersedes the older ALIVE/action-required note below. The old credential was not retrieved or retested here.
- Authentication, challenge downloads, both scored entries, Orion download, and HCT116 extraction are completed work. Submodule removal was independently verified at git commit `d529e4e`; no tracked state gitlink or `.git/modules/state` remains. Banners were reported resolved as a site mistake. Do not restart these setup tasks.
- **Score arithmetic correction:** with the other five metrics fixed, changing fid from −1.4156 to 0 moves overall from −0.1996 to approximately +0.0363; changing it to +0.5 gives approximately +0.1197. The earlier +0.25–0.30 scenario requires additional gains in other metrics.
- **Evidence correction:** median 3.5 calls over 40 targets establishes low local call volume, not correct hidden directions or the hidden response count. The 75% sign-agreement measurement comes from essential-gene screens whose target lists have zero overlap with the validation panel. Transfer to this panel remains to be tested. Locally scaled H1 scores cannot establish superiority to public leaderboard scores on different contexts and anchors.
- The first audit verified remaining code issues: `hash(ctx)` seeds, filename-only prediction reuse, shared model/scoring controls in the H1 rehearsal, and source-significance gating. The next implementation sequence is E00 validation repairs → six E01 gating/shrinkage configurations → E02 multi-reference evidence → separately controlled generator comparison. No v2 gain has been demonstrated yet.

## 2026-09-08 — ON THE BOARD. Lines identified. Orion landed.

- Bill: vcc CLI authenticated (plaintext store), submodule removed+committed, banners
  confirmed as site mistake. **Leaked wandb key verified ALIVE** — Bill to revoke via
  wandb.ai/settings (org page shows nothing; personal keys are elsewhere).
- **Challenge data downloaded** (validation bundle): 18,533-gene axis (Ensembl-ID order),
  300-target panel (same across A/B/C), 18,400 NTC × 3 contexts, median UMI ~20.1k.
- **Context identities (DepMap Spearman)**: A = JURKAT (0.750, T-lymphoblastic cluster);
  B ≈ HeLa (0.660, clear gap); C ≈ head&neck/skin squamous carcinoma (CAL-27/CAL-33 ~0.68).
- **Panel excludes common-essential genes**: K562-essential & RPE1 corpora overlap = 0/300(!);
  GWPS covers 269/300. ⇒ genome-wide corpora are the transfer backbone; Nadig essential
  screens are context-priors only. X-Atlas Pisces (has Jurkat!) not yet uploaded by Xaira
  ("Coming Soon") — watch it. **Orion downloaded (118GB, HCT116+HEK293T, 12 min)**.
- **Submission #1 (zero anchor)**: Overall **−0.3046**, rank 704. pds/mse/nmae/reach ≈ 0 as
  designed. KEY CALIBRATION: held-out controls ≠ released controls → even pure NTC-resample
  gets spurious DE calls (jac −0.083) whose random directions sink fid to −1.716 (near floor).
  ⇒ board fid punishes uncontrolled significance FAR harder than our LOCO fixture (same-cells
  controls). Engine v2 needs a significance margin absorbing replicate-level control noise.
- **Submission #2 (v0 transfer, gwps-only, shrink 0.7)**: Overall **−0.1996**, rank 625
  (+0.105 over anchor). pds **+0.157**, nmae +0.034, reach +0.031, jac −0.004, mse 0,
  **fid −1.4156**.
- **Orion HCT116 signatures**: 17,768 targets, 197M rows (36 chunks, ~2.7h). NOTE median
  n_sig = **2** — Orion is shallow per target (~140 cells); its value is breadth/coverage,
  not per-target depth. (`pd.Categorical` needed for obs labels; a polars→pandas Series
  assignment NaN'd every label via index misalignment.)

### THE DECISIVE FINDING: we are silent, not wrong

Ran scoring-parity DE of our own v0 submission (context A, 40 targets) vs the released
controls: **median 3.5 significant genes per target; 5/40 call ZERO**. Universe = 9,929
tested genes.

Spec §3: `F_p = k / max(n_pred, n_real)`, and "a submission that calls nothing has
n_pred = 0 → k = 0 → scores 0 whenever the reference found anything: **silence is not
rewarded**." Inverting the scale (b≈0.51, span≈0.30): our fid −1.4156 ⇒ raw ≈ 0.085, and
the anchor's −1.7157 ⇒ raw ≈ 0.00. So the floor-level fid is **not** bad directions — it is
**almost no calls at all** against a deep reference that calls hundreds.

Arithmetic of the fix (fid is 1/6 of Overall):
- fid −1.4156 → 0 (call ≈ n_real genes at chance precision): Overall −0.1996 → **+0.036**
- fid → +0.5 (75% direction precision at full coverage — our measured K562→RPE1 rate),
  with jac/reach/nmae rising alongside: Overall ≈ **+0.25–0.30** (leader is 0.2243)

Root cause of the silence: v0 only shifts genes that were significant *in the reference
corpus*, but genome-wide screens are shallow (GWPS median n_sig ≈ 19 for panel targets,
Orion ≈ 2), so the transferred sets are tiny; then shrink 0.7 puts many below the
400-cell detection frontier (cpm~32 needs |lfc| 0.35; cpm~7 needs 1.0).

**v2 mandate** (both halves required):
1. **Volume**: stop gating on reference significance. Rank candidate genes by transferred
   |LFC| / cross-reference agreement and take the top-N, where N comes from a DEG-count
   model calibrated to the challenge's depth — not from the shallow screen's own calls.
2. **Crossing**: shape the intended set so it actually clears the frontier at 400 cells
   (closed loop: generate → local DE → compare called set to intended → adjust → regenerate),
   never inflating beyond the predicted magnitude.
Also: pds 0.157 vs leader 0.826 is the other gap — needs multi-reference similarity
weighting and full-vector (not truncated) geometry.

One entry per meaningful event (submission, LOCO result, decision, pivot). Newest first.
Submission log lives in `experiments/log.csv` (tracked): one row per leaderboard submission —
`date_utc, entry_id, lane, config_hash, model_desc, local_tierA, local_tierB, board_overall,
pds, mse, jac, nmae, fid, reach, notes`.

---

## 2026-09-04 (dawn) — Challenge-regime LOCO: v0 +0.084; v1 negative result teaches v2

Depth-matched fixture (h1_fix400: 400 cells/pert, 18,400 ctrl, ~20k UMI — challenge mirror):

| tag | overall | pds | mse | jac | nmae | fid | reach | notes |
|---|---|---|---|---|---|---|---|---|
| zero | −0.037 | 0.067 | 0.0 | −0.010 | −0.105 | −0.167 | −0.007 | control resample |
| v0 (shrink .7, ≤3k genes) | **+0.084** | **0.518** | 0.0 | **0.073** | −0.074 | −0.016 | 0.006 | 123/150 covered |
| v1 (frontier-only S) | +0.040 | 0.392 | 0.0 | 0.038 | −0.090 | −0.100 | −0.001 | WORSE — see below |

- **v0's jac +0.073 already beats every current leaderboard team's jac (~0.03 best).**
- **v1 negative result** (important): truncating the LFC vector to the honest-significance set S
  destroyed pds geometry (0.52→0.39) and shrank jac; tiny S hurt fid coverage more than
  precision gained. Frontier (measured, fix400 ctrl: cpm~7→|lfc|1.0; cpm~32→0.35; cpm~548→0.15)
  is the right *instrument* but wrong *policy* when used as a hard gate on the whole vector.
- **v2 design**: keep full transferred vector (pds/mse geometry), then closed-loop shaping:
  generate → run exact local DE (seconds on GPU) → compare called set C to confident-S →
  dampen low-confidence genes that crossed, lift confident misses toward (≤) their unshrunk
  predicted magnitude → regenerate (≤2 iterations). This tunes ONLY around the significance
  boundary instead of amputating the geometry.
- Sweep results (fix400): shrink 0.7/3k genes stays champion (overall 0.0844, pds 0.518);
  shrink 0.5 → 0.0729 (pds 0.488); shrink 0.9 → 0.068 but BEST jac 0.077 & fid −0.007;
  1k genes → 0.0715. Read: stronger shifts cross significance (jac/fid up) at the cost of
  pds/nmae (overshoot). ⇒ per-confidence-bucket λ (high λ on confident genes, low on tail)
  is the right v2 policy, alongside the closed-loop boundary shaping.

## 2026-09-04 (night, cont. 2) — First LOCO numbers; GWPS gene-column bug found & repaired

- **LOCO loop closed** on deep-H1 (150-pert panel, full-depth reference):
  `zero` (control resample) → overall −0.111 (slightly below baseline exactly as spec predicts
  for control-pasting: nmae −0.10, fid −0.34 from coverage penalty). Machinery verified.
- **Bug**: `extract_chunked` didn't set var_names → GWPS parquet's gene column held positional
  indices as strings; only 50/150 targets got signal. Repaired in place by positional mapping
  (no recompute); code fixed.
- **v0 with repaired GWPS** (coverage 123/150): **pds +0.5003 scaled**, overall +0.009 on the
  deep fixture. DE metrics still negative THERE (n_real≈2064 at full depth — wrong regime).
- **Depth-matched fixture built** (`~/vcc-data/loco/h1_fix400/real.h5ad`): 400 cells/pert,
  18,400 controls, binomially thinned to median 19,997 UMI (challenge mirror). Bundle +
  zero/v0 rescoring in flight — these become the decision-grade numbers.

## 2026-09-04 (night, cont.) — Transferability calibration: strategy quantitatively validated

- **Jiang cross-context frame** (`~/vcc-data/signatures/jiang2025_crosscontext.parquet`,
  12.8M rows, 218 regulators × 6 lines): naive single-line transfer is WEAK there — median
  cross-line LFC Pearson 0.08, sign agreement 0.537. But these are stimulation-dependent
  pathway regulators — the worst-case regime.
- **K562-essential → RPE1 on OUR exact-parity signatures** (1,186 shared targets):
  sign agreement median **0.75** (q25 0.65, q75 0.82; top-50-by-|lfc| ≈ same), and a median
  **34%** of source-significant genes are also significant in the target (single reference,
  no set-size calibration). ⇒ fid ≈ +0.45..+0.8 scaled and jac ≈ +0.4 look achievable —
  against a leaderboard field at ≈ 0 on both. Multi-reference sign-voting should push the
  conservative-S precision higher still.
- Two regimes confirmed: conserved essential-machinery responses (transfer well) vs
  context-dependent programs (transfer poorly). A per-target "transferability" predictor
  (features: gene module, cross-reference agreement, target expression) is a core
  differentiator — it decides S aggressiveness per target.
- Scoring-contract gotcha found empirically: the scorer REQUIRES control rows in the
  prediction (platform concatenates held-out controls onto uploads). Local Tier-A must append
  reference NT cells; uploads must omit them. Documented in scoring_notes §8.

## 2026-09-04 (night) — Signature library live; first LOCO rehearsal in flight

- **Signature extraction pipeline** (`src/vcc26/signatures/extract.py`) wraps cell-eval2's
  `compute_de` → signatures carry EXACT scoring semantics (CPM-1e6 Wilcoxon, control-only
  5-CPM filter, BH per pert, ε=1e-9). gpudge on the 3090 is absurdly fast: full corpus DE in
  ~10-40s; the 1.99M-cell K562-GWPS ran in 10 chunks (pert-partitioning is exact because BH is
  per-pert) in 51 min.
- **Library now** (`~/vcc-data/signatures/`): replogle_k562_gwps **9,787 targets** (80.7M rows),
  replogle_k562_essential 2,021, replogle_rpe1 2,204, vcc2025_h1 150 (LOCO ground truth only).
  Median n_sig varies wildly by context/depth: 60 (K562-ess) / 416 (RPE1) / 2,064 (H1 deep) —
  the DEG-count model must be depth/context-aware.
- **Context-ID validated** (`src/vcc26/similarity.py` vs DepMap 24Q2): K562-essential NT
  pseudobulk → top hit "P2UR/K-562" (a K562 derivative), top-6 all CML/myeloid. Method ready
  for contexts A/B/C the moment controls are downloaded.
- **H1 bundle** built (~25 min): full competition anchors for the 150-pert panel. Anchors
  consistent with spec's challenge-context values modulo depth (H1 is ~1000 cells/pert @ 50k
  UMI vs challenge 400 @ 20k) — reminder: build depth-matched fixtures next.
- **v0 engine + backbone** (`engine/generate.py`, `backbone/v0.py`): NTC bootstrap + binomial
  thinning / Poisson top-up; naive sig-gated mean-transfer LFC. First rehearsal attempt was
  OOM-killed by RAM contention with concurrent GWPS extraction (lesson: serialize GPU/RAM-heavy
  jobs; int64→int32 halved prediction memory; unbuffered prints). Rerun in flight.
- **Jiang DE tables unpacked**: ~271 regulator files, each = genes × {log2FC, beta, p} across
  all six lines — ready-made cross-context transfer/DEG-count training features (Mixscale, so
  features only, not LOCO ground truth).

## 2026-09-04 (later) — Tier-A harness operational; stage-1 data landed

- **Stage-1 downloads complete (~31GB)**: Replogle scPerturb trio (`~/vcc-data/raw/replogle/`,
  K562-gwps 1.99M cells × 8,248 genes dense / 9,867 perts; K562-essential; RPE1 248k × 8,749 /
  2,394 perts), Jiang 2025 five pathway Seurat objects + **precomputed Mixscale DE tables per
  (regulator × cell line × pathway)** (`~/vcc-data/raw/jiang2025/`, Parse chemistry), DepMap 24Q2
  expression + Model.csv (`~/vcc-data/raw/depmap/`) for context ID. DepMap 25Q2 isn't on figshare
  (portal-only) — 24Q2 fine for line identification.
- **Tier-A exact scorer works end-to-end** (`src/vcc26/evalx/tierA.py`): drives
  `cell-eval2 baseline --save-pred → prep-real-bundle → run → score` via CLI. Score CSV:
  `from_replicate` = competition scale; `avg_score` row = Overall (= mean of six, verified).
  Fixture results: oracle-ish pred → overall 0.839; context-mean pred → −0.088 ≈ 0 ✓;
  baseline pds exactly 0.5 ✓; mse ρ-trap reproduced (identical-cells pred reads mse ≈ 1.05) ✓.
- Gotchas learned: `python -m cell_eval2.cli` is a silent no-op (use the `cell-eval2` console
  script); `prep-real-bundle --baseline` wants the baseline-arm **h5ad** from `--save-pred`, not
  the outdir; target labels must resolve in var_names or pass `target_gene_map` (matters for
  gene-filtered corpora like scPerturb's 8k-gene matrices).
- **Running in background**: full-H1 (2025, 150 perts, 221k cells) competition bundle build →
  `~/vcc-data/loco/h1_2025/` — the parity/LOCO fixture for the Week-1 gate.

## 2026-09-04 — Campaign start (Day 0)

- Plan approved: `~/.claude/plans/make-a-thorough-plan-unified-pudding.md`. Board #1 = 0.2243
  (cqawesome); field ≈ 0 on jac/fid. Win condition = DE metrics via transfer backbone +
  count-generation engine while holding pds ≈ 0.8.
- Repo restructured: 2025 work → `legacy2025/`; data → `~/vcc-data/`; new `src/vcc26` package;
  single uv env (py3.11, torch 2.9.0+cu128, cell-eval2 0.16.0, CUDA OK on 3090).
- `state` submodule: data moved out, salvage complete (`~/vcc-data/legacy2025/`). Submodule
  removal itself pending (needs Bill: destructive git ops blocked for agent).
- vcc CLI 0.2.0 installed + agent skill. NOT authenticated yet (needs Bill's API key).
- Full vcc2026 metric spec distilled → `docs/scoring_notes.md`. Headlines: pds excludes all 300
  target genes (trans-effects only); fid narrowest span (leverage); jac 2.8× headroom;
  mse ρ-trap forbids reusing identical cells across perts; all DE metrics key on predicting the
  reference significant set + directions.

## Official result for authorized exploratory entry pPvXJvpe5LtdRrYTNrFH

Status: **published**. Overall: **0.11762999159597935**. Rank: **214**.
Full result: `~/vcc-data/submissions/20260911_feng_exploratory/official_result.json`.
