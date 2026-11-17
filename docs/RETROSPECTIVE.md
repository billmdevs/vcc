# VCC 2026 — Campaign retrospective

Written 2026-11-16, eleven days after the deadline and three days before the results.
Solo team "Bill M" (Monad Labs), Arc Institute Virtual Cell Challenge 2026.

## 1. Where things stand

| Item | State (checked 2026-11-16) |
|---|---|
| Challenge | Closed. `vcc whoami`: "the challenge is closed to new submissions; scoring has closed". |
| Counted entry | **f24a**, entry `EwXQGc8TYMUitqOUwQB5`, status `published`, mode FINAL, panel `vcc2026-test-1` (D/E/F). |
| Final score and rank | **Unknown.** Hidden until the awards livestream, 00:00 UTC Nov 20. |
| Best validation score | **0.28406** (r21a, 2026-10-21), rank 65 of 1,619 on contexts A/B/C. |
| Website | Up (HTTP 200) but it is a JavaScript app, so its banner text was not read. Arc's newsroom has no finalist or winner announcement yet. |
| Code of the counted entry | commit `f593711` on `exp/vcc-3090`, tagged `final-f24a-20261102`. |
| Package | `~/vcc-data/submissions/20261102_claude_f24a/submission.vcc`, sha256 `46cb413a…3c3f`. |

The leaderboard was not read for this document (standing rule for the final round).

## 2. What was reviewed

| Source | Extent | Where |
|---|---|---|
| Claude Code | 8 sessions, 2026-09-04 to 2026-11-06, roughly 20,000 assistant turns (two sessions share a forked start) | `~/.claude/projects/-home-billmdevs-devs-opus-dei-R-D-ai4science-vicells-vcc/` |
| Claude's records | `experiments/JOURNAL.md` (13,284 lines, 249 entries), 22 memory files, `~/vcc-data/CAMPAIGN_STATE.md` | repo and memory dir |
| Codex | 9 named threads; 92 session files touching this repo on 15 days (09-08 to 11-01); 3 memory roll-ups | `~/.codex/sessions/2026/`, `~/.codex/memories/rollout_summaries/` |
| Codex's records | `SEQUENCE_2026-09-10/11.md`, `REVIEW_2026-09-30.md`, `REVIEW_2026-10-01.md`, two journal entries of 10-04 | `experiments/` |
| Gemini (Antigravity agent server) | 42 chat files, 09-29 to 10-17 | `~/.gemini/tmp/vicells/chats/` |
| Submission log | 58 rows: 53 scored validation uploads, 4 final entries, 1 cancelled | `experiments/log.csv` |
| Data | 1.1 TB: 71 campaign run folders, 77 build folders | `~/vcc-data/`, `/mnt/scidrive/` |

Limits of this review. The journal was read by its index and its key syntheses (the 10-23 board audit, the final
record), not line by line. The Gemini chat files were counted, not parsed. Bill's messages in Claude were read in
full for six sessions and up to 10-31 for the seventh; 10-31 to 11-06 was read through the journal and state file. From 10-17
Bill pasted reviews from "a colleague"; which tool wrote them is not established. Their timing matches a Gemini
session and a Codex "Guardian review" thread on 10-17.

One finding to act on: the first Claude transcript (09-08) contains the VCC API token in clear text, and the 2025
notebook history held a wandb key. Submissions are closed, so the exposure is small, but the VCC token should be
revoked on the site.

## 3. The task and how it was scored

Predict, for three unseen cell lines, the single-cell expression response to 300 CRISPRi knockdowns: 400 cells per
perturbation, 18,533 genes, raw counts. The only input per cell line is about 18,400 control cells.

The score is the mean of six members, each rescaled so that 0 is "predict the average response" and 1 is a
replicate experiment:

| Member | Channel | What it rewards |
|---|---|---|
| pds | pooled | telling perturbations apart from their mean profiles |
| mse | pooled | the mean profile itself (noise-corrected squared error) |
| nmae | per-cell (DE) | fold-change size on the truly changed genes |
| fid | per-cell (DE) | the direction of our significant calls |
| reach | per-cell (DE) | how deep our confidence ranking stays 90% sign-correct |
| jac | per-cell (DE) | overlap of our significant set with the real one |

Two facts shaped the whole campaign. The two channels can be set almost independently in the emitted cells. And
only the validation board (A/B/C, two uploads a day) measured anything reliably; the final (D/E/F) is blind.

## 4. Timeline

| Dates | Phase | Board (overall, rank) | What happened |
|---|---|---|---|
| 09-04 to 09-08 | Setup | — | Plan, scorer harness, signature library, first transfer model. |
| 09-08 to 09-13 | On the board | -0.305 → 0.159 (rank 85 of ~940) | Format fix, silence fix, calibrated generator, T-cell source, deterministic emitter. |
| 09-14 to 09-28 | **Idle** | 0.159 | No uploads for 15 days. The field moved from 0.28 to 0.42. |
| 09-29 to 10-01 | Diagnosis | 0.164 (rank 247) | Board anchors solved from the API; 15+ ideas refuted offline; Codex reviews. |
| 10-02 to 10-10 | Pooled channel opens | 0.172 → 0.242 | Dual-moment emission switches mse on; multi-source fusion; scorer mechanics. |
| 10-11 to 10-17 | Plateau | 0.242 → 0.248 | Six structural ideas fail; call budget settled; claim calibration saturates. |
| 10-18 to 10-21 | Late jump | 0.260 → **0.284** (rank 54–65) | Source breadth, shared-response DE head, trained entry models v3/v5/v7. |
| 10-22 to 11-02 | Final phase (blind) | hidden | D/E/F identified; f22a → f22b → f23a → f23cf → **f24a**. |
| 11-02 to 11-05 | Hold | hidden | Research closed; f24a confirmed by the organizers; no replacement. |

The field at the close of validation: Illumina AI about 0.47 (proprietary data), then X-team 0.352, Vitaura 0.341,
cqawesome 0.332 (public data only), and a cluster at 0.316–0.335. We were 0.05 below the public-data cluster.

## 5. The model that was submitted (f24a)

1. **Corpus.** Pseudobulk knockdown effects from about 15 public screens (Replogle K562 genome-wide, Orion HCT116
   and HEK293T, CD4+ T-cell screens, VIPerturb, KOLF iPSC, Whitehead H1, VCC 2025 H1, TeloHAEC), shrunk by their
   standard errors and re-expressed on the target line's control profile.
2. **Pooled channel** (pds, mse). A weighted fusion of the sources per target, sharpened for weak targets, smoothed
   on the control cells' principal components, then mixed 0.7 / 0.3 with a small trained cross-context model (v5 and
   v7: an MLP with squared-error plus contrastive loss). Amplitude set by cross-source agreement and essentiality.
3. **Per-cell (DE) channel** (nmae, fid, reach, jac). A blend of the fusion with the September transfer model, a
   sign-only lineage "shared response" (blood for D, epithelial for E, none for F), the v7 model at 0.3, L1-optimal
   fold-change sizes from a calibrated sign-confidence model (DC2), and 4,000 significant calls per perturbation.
4. **Emitter.** Deterministic: resampled control cells, a few high-depth "carrier" cells set the pooled mean, the
   rest carry the DE pattern; noise budget calibrated per context (B/claim 1.00).
5. **Cis repair** (the f24a change). Genes within 1 kb of a target, which CRISPRi also silences, had been emitted as
   "no change" because of a `nan_to_num` default. Fixed; it improved pds and mse on 10 of 10 held-out screens.

Known open risk in f24a: one target, SLC30A1, puts metallothionein genes at 49% of context E's emitted pooled mass
(sources measure a 3–63x induction; we emit the 256x clip). Three general caps failed their tests and a stop rule
ended the work. It may cost mse on E.

## 6. What worked

Board-measured gains, from the 10-23 audit of every upload (25 wins, 15 losses, 6 foundation steps, 2 compliance
costs).

| Category | Entries and gain (overall) | Sum |
|---|---|---|
| New sources and multi-source fusion in the pooled direction | T-cell source +0.0163; B2 fusion +0.0160; BREADTH +0.0117; S6a weak-target consensus +0.0047 | ≈ +0.05 |
| Scorer mechanics inside measured ranges | emitter +0.0158; dual-moment 0.25 +0.0078; E amplitude +0.0073; S2 +0.0065; S3 control-PCA +0.0041; S4 +0.0080; E1 carrier spread +0.0073; claim 0.97/0.99/1.00 +0.0022 | ≈ +0.06 |
| Trained entry models mixed at 0.3 into the pooled direction | v3 +0.0063; v5 +0.0100; v7 +0.0007 | +0.017 |
| DE head structure | C per-cell blend +0.0085; S5 L1-optimal sizes +0.0079; G4 4,000 calls +0.0026; r20b +0.0030; G2 +0.0008 | +0.023 |
| Lineage shared response (sign only) in the DE head | SHR050 +0.0038 (fid nearly doubled) | +0.004 |

Process that worked:
- **Solving the board's anchors from its own API** (09-29) made local scores comparable to the board.
- **Pre-registration** from 10-17: a written bar before every run. It stopped several attractive false positives.
- **Byte-identical recipes** (`final_pipeline.py`), sha256-pinned packages, frozen checkpoints, and the tracked
  submit wrapper. No submission was ever lost or malformed after 09-09.
- **The reviewer loop.** Codex caught a leak in the ESM test and several overclaims; the "colleague" reviews of
  10-17 to 10-19 found the entry-model feature bug and pushed source breadth and the trained model. The three days
  after those reviews produced +0.036, the largest stretch of the campaign.

## 7. What did not work

### On the board (15 losses)

| Failure mode | Entries | Lesson |
|---|---|---|
| Replacing the DE head with a learned or transported one | S7 generic DE replacement −0.038; S12 Jurkat program (Codex) −0.029; G3 transfer operator −0.002 | Validated on tables that were not the scored object. |
| Re-weighting or selecting sources | DepMap weights −0.018; GWPS alone −0.034; knockdown weights 0; Feng −0.006; S8c, E2 | 0 for 6. More sources helped; cleverer weights never did. |
| Pushing a lever past its measured range | F2 spread 1.51x −0.030; kappa 1.4 −0.002; 2,000 calls −0.004; 800 calls −0.016 | 0 for 4. |
| Bundles that broke a hidden coupling | R −0.0065 | Each piece was priced alone; the claim coupling was not in the screen. |
| Global rescaling for one member | alpha 0.70, scale 0.5 | The proxy optimised a member the board was not paying. |
| Negative-binomial generator | −0.0007, −0.0012 | Fixed depth gives too few zeros; a compliance cost, later made unnecessary by Arc's ruling. |

### Offline (refuted before costing a slot)

- Arc's **STATE** model, zero-shot: 16x worse than transfer on the demo subsets; the fusion approach stayed ahead.
- **ESM-2** target embeddings; **LightGBM** response calibrator; rank-128 PCA; paired-screen ridge.
- **Co-dependency pooling** of effects: +19–26% per-target cosine, −0.033 end to end, because it makes all
  perturbations look alike and pds scores discrimination.
- Every **shared low-rank treatment of the pooled channel**: linear transfer operator (worse in 15/15 contexts),
  control-PC projection (12/12), coefficient model (13/13).
- **Context-conditioned transfer** by target expression; **lineage, DepMap and control-similarity source weights**.
- Five **significant-gene ranking priors**; four learned **call-selection models** (DM1–DM4, W2); per-target call
  budgets.
- **PIE** (Arc's knowledge model) as a call head; licence also unresolved.
- Final phase: DC3 recalibrations, v8, masks on v7, MOLM-13 source additions, P2/P4/P6/P8/P9, O1–O9 except the cis
  repair, removing E's generic.
- Lineage-matched fixtures for D/E/F: THP-1, U-87 MG, HCASMC all unscorable or too weak; only the fibroblast
  fixtures (FIB, HFF) gave a usable sign, which decided "no generic for F".

### Errors of method, each recorded when found

- The local comparator was wrong until 09-10 and inflated local scores (the H1 champion read 0.2497, then 0.0870 once fixed).
- The mse member was mis-derived three times; it read exactly 0 on every entry until 10-02.
- The H1 DE fixture mis-forecast G2 by about 700x and had the wrong sign six times: H1 responds to the panel, our
  source lines barely do.
- A running mean over 5 of 12 non-random folds was reported as +0.0073; the true figure was +0.0018.
- Projections given to Bill (0.30–0.33 by Nov 5) were withdrawn a day later.
- The f23cf entry id was lost by a silent `--json --wait`; fixed with the tracked wrapper.

## 8. What could have won, that we were able to do and did not

First place was not reachable on public data. Illumina held the field maximum on all six members at once, with
proprietary multi-context data. The reachable target was the public-data cluster and the podium behind Illumina: 0.33–0.35
on validation, about +0.05 above our best. Nothing below is proven; these are the gaps the record supports, in order
of likely size.

1. **Start the trained cross-context model in September, not on 10-18.** It was the one lever that paid on both
   pooled members, and its second version alone was worth +0.010. It reached the board three days before
   validation closed, as a small MLP trained for 400 steps on three seeds. The GPU sat mostly idle for six weeks
   (Bill noted on 10-12 that the GPU was little used, and asked on 10-18 why the model was not being trained) and the $500 cloud budget was never spent. Four more weeks of board
   feedback on that line (larger models, ensembles, a trained DE head) is the largest unrealised option.
2. **Use every slot.** 53 of roughly 88 available validation uploads were used. Fifteen days in September had none.
   Four more went to byte-identical restores that protected the displayed rank, which carried no prize
   value. The board was the only instrument that ranked changes correctly, so each unused slot was a lost
   measurement.
3. **Open the pooled channel in week one.** The mse member ended up contributing 0.074 of our overall score and sat at zero
   until 10-02, when competitors' public entry descriptions revealed dual-moment emission. The scorer is open
   source and the leaderboard API returned every team's per-member values and descriptions from the start; that API
   was first read on 09-14 and the descriptions on 10-02.
4. **Census the public data first.** Three of the five largest gains were "add a coherent source". The three
   BREADTH sources were in the atlas by 10-12 and board-tested on 10-18. A competitor described 33 source
   profiles while we shipped 8. A full census of public Perturb-seq, LINCS and bulk knockdown data in week one,
   each source admitted through one on-panel screen, would have moved those gains a month earlier and left room
   for more. `ELEM-1200RS` (63 cell lines, bulk knockdowns) was found on deadline day.
5. **Build the on-panel validator before tuning anything.** Through September, changes were screened on fixtures
   containing none of the 300 panel targets, or on H1, whose regime differs from the board's. A first on-panel
   benchmark appeared on 10-01. The on-panel screen in production's own pipeline, which then got the sign of pooled
   changes right 5 times out of 5, dates from 10-17. Orion HCT116 and HEK293T cover 275 and 287 panel targets and
   had been on disk since 09-08. The reviewer's phrase, accepted at the time, was
   that a panel-blind validator "trapped" the work into polishing the September baseline.
6. **Fix the DE channel's ranking, not its call count.** Four of six members are DE. Our reach (0.23 scaled) trailed
   every top-12 team by 0.04–0.09 and jac was near zero. Reach needs a top tier of calls that is 90% sign-correct;
   ours was about 82%. The call-selection models all failed on the H1 fixture, which item 5 shows was the wrong
   judge. This line was never tested on the board with an on-panel judge.
7. **Prepare for lineage-diverse final lines.** Arc's 10-12 post said the final lines would include immortalised
   and lineage-diverse lines. The search for myeloid, glial and mesenchymal perturbation data began after the
   10-22 release and found nothing usable in time.
8. **Team up.** Merging teams was allowed. A partner with complementary data or a stronger DE head was a legitimate
   route that was not explored. (Running several accounts was proposed on 10-14 and declined; Arc banned teams for
   it.)
9. **Smaller items.** Target the SLC30A1 row directly instead of a general cap. Resolve the PIE licence early and
   test it as an extra pooled source. Read the 2025 winners' write-up on day one rather than day ten.

What would not have helped: more re-weighting of existing sources, more emitter tuning (saturated by 10-17), fid
and jac chasing (the whole field sat near zero), or STATE-style foundation models at our data scale.

## 9. Lessons to carry forward

1. Find the instrument that predicts the score, then spend it fully. Here it was the board.
2. Read everything public first: scorer source, leaderboard API, competitor descriptions, last year's write-ups.
3. Data breadth beat modelling cleverness three times out of five. Census before modelling.
4. Start the learned model early, even if the heuristic baseline is ahead; it needs the most iterations.
5. A local proxy must contain the scored object (same panel, same test, same depth) or it will mislead.
6. One change per upload is right for attribution and wrong for speed; pair it with enough uploads.
7. Pre-register bars, keep recipes byte-reproducible, capture every entry id at creation.

## 10. Where everything is

| What | Location |
|---|---|
| Architecture and code map | `docs/ARCHITECTURE.md` |
| Per-experiment record (Claude) | `experiments/JOURNAL.md` (newest first) |
| Codex's round reports and reviews | `experiments/reviews/` |
| Every board entry with members | `experiments/log.csv` |
| Board audit: each change, predictor, transfer ratio | JOURNAL entry 2026-10-23 06:45 |
| Final record | JOURNAL entry 2026-11-05 23:44Z; `~/vcc-data/CAMPAIGN_STATE.md` |
| Finalist methods draft (private) | `docs/FINALIST_DESCRIPTION_DRAFT.md` |
| Data layout | `docs/DATA_LAYOUT.md` |
