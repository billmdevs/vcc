# Finalist methods description — DRAFT for the counted entry f24a

**PRIVATE DRAFT. Do not post it anywhere.** The rules require this description only if the team is named a finalist.
Arc publishes it after that. It goes to Arc when they ask for it, and Bill decides the final wording.
Drafted 2026-11-03 from the build records of f24a (entry `EwXQGc8TYMUitqOUwQB5`; package sha256 `46cb413a…3c3f`),
`~/vcc-data/campaign/20261023/final_dh_lg_vm/pipeline.json`, `bulk/config_DEF.json` and the scripts named below.
Items marked **[verify]** are not yet checked against a primary source. Licences re-checked 2026-11-03 against the
Zenodo and figshare APIs, the IGVF file record and the download logs.

## Decisions for Bill before sending

1. **Orion licence.** Xaira's X-Atlas/Orion (HCT116 and HEK293T) is CC BY-NC-SA 4.0. It is one of the two
   highest-weighted sources in the fusion (weight 2). In October you decided to use it and disclose it. The rules say
   no data "that you do not have rights to use for that purpose", and Arc will see the licence once this description
   names Orion. If the non-commercial question matters to you, ask help@virtualcellchallenge.org before sending this.
2. **How much to say about cell generation.** The submitted cells are built from released control cells, with counts
   adjusted to the predicted profile, as Arc's 10-26 email allows. A few high-depth "carrier" cells per perturbation
   hold the pooled profile. The rules let Arc alter the scoring rubric if they see manipulation "in violation of the
   spirit of the Challenge". The draft describes the construction plainly (section 5). Softening it is your call; it
   should not be left out.
3. **Cell-line matching.** We matched D/E/F to DepMap lines from their released controls (D MOLM-13, E U-87 MG,
   F ABMT0009). Describing this is safe after the deadline. Before Nov 6 it stays private, as agreed.

---

## 1. Datasets used in training

All perturbation data come from public screens of other cell lines. No perturbation data from the D, E or F cell
lines themselves were used.

| dataset | cells / design | where | licence |
|---|---|---|---|
| Replogle et al. 2022: K562 genome-wide, K562 essential, RPE1 essential | CRISPRi Perturb-seq | scPerturb h5ad files (Peidli et al.), Zenodo 10044268 | CC BY 4.0 |
| VIPerturb-seq, K562 genome-wide (bioRxiv 2026.02.12.705613) | CRISPRi | Zenodo 18460279 | CC BY 4.0 |
| Xaira X-Atlas/Orion: HCT116, HEK293T | genome-wide CRISPRi | Hugging Face `Xaira-Therapeutics/X-Atlas-Orion` | **CC BY-NC-SA 4.0** |
| KOLF2.1J iPSC Perturbation Cell Atlas (Nat Biotechnol 2026) | CRISPRi, 11,692 genes | figshare+ 27261219 (file 64650261, DOI 10.25452/figshare.plus.27261219.v1) | CC BY 4.0 |
| Genome-scale CD4+ T-cell Perturb-seq (Marson lab, 2025): resting, 8 h and 48 h stimulation | CRISPRi, 10x Flex | public S3 `genome-scale-tcell-perturb-seq` | MIT |
| Saunders et al. 2026, H1 hESC | CRISPRi, 2,979 targets | GEO GSE295214 | GEO public; NCBI places no restrictions on use |
| Schnitzler et al. 2024, TeloHAEC | CRISPRi (KRAB), 2,285 genes | IGVF file IGVFFI8645YMGX (Engreitz lab; GEO GSE210523) | IGVF open access, status released (the record has no licence field) |
| Nadig et al. 2025, Jurkat and HepG2 | CRISPRi | GEO GSE264667 | GEO public; NCBI places no restrictions on use |
| Arc Virtual Cell Challenge 2025, H1 | CRISPRi | Arc VCC 2025 release (training set; validation and test sets released after the 2025 challenge) | Arc's own release; terms not recorded locally **[verify with Arc]** |
| DepMap public release (CRISPR gene effect, expression, model annotation) | — | depmap.org | CC BY 4.0 (DepMap Public) |
| VCC 2026 non-targeting control cells (validation A/B/C; final D/E/F) | — | challenge release | challenge use |
| Gene annotation (TSS coordinates) | — | Ensembl GRCh38 release 110 | Ensembl places no restrictions on data use |

Other public screens were used only to evaluate design choices, never as training inputs to the submitted model;
for example THP-1, MOLM-13, primary fibroblasts, HCASMC and astrocytes.

## 2. Data processing and model inputs

- Each screen is reduced to per-target responses on the challenge's 18,533-gene axis. The pooled response is
  `log1p(5e4 · p_target) − log1p(5e4 · p_control)`, where `p` is the expression share. The per-cell response is a log2
  fold change of pseudo-UMI-shrunk pseudobulks at a 5 CPM pseudocount, centred on the screen's common response.
- The targeted gene's own entry is removed. Split-half replicates give each entry a reliability z-score, and
  responses are shrunk by each source's own split-half noise.
- Responses are re-expressed for the destination cell line using its expression shares, taken from the released
  control cells.
- Each destination is described by its released control cells: expression shares, log expression and control
  principal components. Its closest DepMap line chooses the lineage prior (blood vs non-blood) and sets
  gene-essentiality amplitudes.

## 3. Models used

No published foundation model or pretrained network is used in the submitted entry. Arc's STATE was trained and
tested during development and lost to the approach below; Arc's PIE was considered and not used. All models were trained by us on the datasets above.

- **Pooled response model** (drives the pseudobulk metrics):
  - A weighted fusion of the screens' responses to the same target. Source weights were chosen by
    leave-one-cell-line-out evaluation: Orion HCT116 / HEK293T 2, VCC 2025 H1 2, KOLF2.1J 0.5, the others 1.
  - Learned per-entry fusion networks, blended into the fusion at weight 0.3.
- **DE model** (drives the differential-expression metrics):
  - A per-cell fold-change head that blends the fusion's log fold changes with multi-source count fusion.
  - A learned sign-confidence model ("DC2") that sizes each per-cell effect.
- **Shared response:** a lineage-matched mean response, blended at 0.4 (D: the blood screens K562, T cells and
  Jurkat; E: the mean of the HCT116, HEK293T, HepG2, RPE1 and TeloHAEC screens; F: none).

## 4. Architecture of the nonpublic models

- **Per-entry fusion network.** A small multilayer perceptron (two hidden layers, GELU) that predicts each
  (target, gene) entry. Its features are:
  - per source: the response, its reliability z, coverage, row norm, on-target knockdown, and expression
    compatibility between source and destination;
  - across sources: mean, spread and sign agreement;
  - the destination's control-profile descriptors;
  - DepMap co-dependency: the mean response of each target's 10 most co-dependent genes.

  Training uses whole target panels with MSE plus an InfoNCE contrastive term across targets, so predictions stay
  distinguishable between perturbations. The submitted model averages three seeds.
- **DC2 sign-confidence model.** It estimates the probability that our final sign for a gene is right, given that
  the gene is differentially expressed. It is trained on public screens with leak-free folds that hold out the
  destination's family and lab. Its features combine per-entry evidence with study-level agreement; screens from one
  family count as one vote.

## 5. Classical, statistical and mechanistic components (including anything blended with model outputs)

- **Amplitude calibration.** For each cell line, the across-perturbation spread of the pooled prediction is scaled to
  a budget estimated from that line's released control cells.
- **Essentiality amplitude.** Response size grows with the target's DepMap essentiality.
- **CRISPRi neighbour knockdown.** Genes near the target's transcription start site get a distance-dependent
  knockdown: 17% of expression remains at ≤ 0.5 kb, 53% at ≤ 1 kb, 75% at ≤ 2 kb, 85% at ≤ 10 kb and 92% at ≤ 50 kb.
  The profile is estimated from public H1 CRISPRi data. Predicted decreases within 10 kb are also boosted.
- **Denoising.** Control-PCA smoothing (100 components) and a transform for weak, low-reliability rows.
- **Cell generation.** Each perturbation's 400 cells are bootstrapped from released control cells at a common depth.
  Counts are then adjusted so the group carries the predicted profile and the predicted DE calls (top 4,000 genes per
  perturbation by |log fold change| × CPM^0.35, ordered by joint evidence). Sixteen high-depth "carrier" cells per
  perturbation hold the pooled profile. No unmodified control cell is submitted.

## 6. Training, adaptation and inference

1. Training used public screens only. Every design choice was checked on held-out screens (leave one cell line or
   family out) and on the validation leaderboard for cell lines A/B/C.
2. Nothing was trained on D/E/F perturbation data.
3. For the final entry, inputs were the released D/E/F control cells, the public screens and DepMap. One build
   produced all three cell lines with the same code and settings.

## 7. Compute (optional)

One workstation: NVIDIA RTX 3090 (24 GB), 16 CPU cores, 62 GB RAM. Total GPU-hours: **[to estimate]**.
