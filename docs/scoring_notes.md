# VCC 2026 scoring — exact semantics and strategic implications

> September 10 comparator correction: `cell-eval2 baseline` defaults to dispersed cells, while the published VCC mean-response comparator uses identical cells. Always pass `--emit tile` for competition-style local anchors. The wrapper now records emission mode and keeps tile bundles separate. This changes metric weights; old dispersed-anchor scores are not comparable. See [the campaign report](../experiments/reviews/SEQUENCE_2026-09-10.md). Local cosine summaries do not bound the noise-corrected official MSE ratio.


Distilled 2026-09-04 from `third_party/cell-eval2` @ main (pkg 0.16.0; spec doc dated 2026-08-19,
written against 0.15.0 / rule_version 3) — spec: `docs/vcc2026_metrics/vcc2026-metrics.md`,
config: `src/cell_eval2/configs/vcc2026.yaml`. Re-verify against source before trusting any
subtle point (`de_compute.py`, `scoring.py`, `scales.py`, `moments.py`, `baseline.py`, `ceiling.py`).

## Shared machinery

- **Pseudobulk profile**: sum raw counts over group cells → normalize sum to **TS = 5e4**
  (`bulk_target_sum`) → `log1p`. Effect δ_p = b_p − b_ctrl (control = *held-out real* NTC pool;
  platform concatenates it — `control_source: real`).
- **DE table** (both sides vs the same measured control): per-cell normalize to **1e6**
  (`target_sum`), two-sided **Wilcoxon rank-sum, normal approximation**; gene tested only if
  **control mean CPM > 5.0** (control-only filter — same tested set for pred and ref);
  **BH per perturbation** over surviving genes, **adj-p < 0.05**;
  **lfc = log2((mean_pert + 1e-9)/(mean_ctrl + 1e-9))**, arithmetic mean of per-cell-normalized
  values. `sort_by: abs_log2_fold_change`, `nan_lfc_policy: mask`.
- **Own target-gene row excluded from every metric.** Reference side: perts downsampled to
  **400 cells, median ~20k UMI** — mirror of what we submit. Controls = pooled 46 NT guides.
- **Scaling**: s = (u − b)/(r − b) per metric per context; b = context-mean-response arm
  (equal-weight mean count vector of qualifying constructs, submitted as-is), r = mean of five
  disjoint half-split self-comparisons (base seed 0, each half its own control). Overall = flat
  mean over 6 metrics × 3 contexts.

## Per metric — exact + measured anchors + implications

### pds (`pds_cosine`)
- Cosine distance between δ̂_p and every δ_q, **with ALL 300 panel target genes removed** from the
  vectors (fixed feature space; `exclusion_scope: panel`). Midrank ties; PDS_p = 1 − k_p/(n−1);
  mean over 300.
- Anchors: b = 0.500 exactly; r = 0.927–0.984. Exact-reproduction ⇒ scaled 1.03–1.17.
- ⇒ **On-target knockdown contributes NOTHING to pds. Trans/downstream effects are the entire
  signal.** Scale-invariant for positive scaling of the final scored effect vectors; LFC shrinkage and emission need not preserve those vectors. Zero-norm effect ⇒ all-ties ⇒ 0.5 (= baseline = scaled 0).

### mse (`expr_mse_unbiased_capped_norm`)
- MSE = Σ_p N_p / Σ_p D_p (one panel ratio). N_p = (‖b̂_p−b_p‖² − ρ·min(Ĉ_p,C_p) − C_p)/G_p with
  **delete-one jackknife** corrections; D_p likewise for real-vs-control. Own gene excluded.
- **ρ-trap**: ρ scales the total claimed correction by the submission's own across-pert profile
  spread B. Emitting the *same cells* for every pert ⇒ B = 0 ⇒ forfeits correction ⇒ reads > 1.
  Independent draws avoid this particular control-copy construction, but bootstrap sampling is not a submission requirement. Compute the actual correction/spread; the current deterministic emitter also needs direct scoring.
- Anchors: b = 0.986–0.992 (context mean ≈ no-skill 1), r = 0.028–0.045; span ≈ 0.95 (widest).
  Clamped [0,1] scaled. Board raw ↔ scaled sanity: raw 0.747 → scaled ≈ 0.255 ✓ (#1's numbers).
- ⇒ Getting predicted pseudobulk close to truth in log-TS50k space is rewarded smoothly; our
  bootstrap sampling noise is exactly what the jackknife correction removes.

### fid (`de_wilcoxon_direction_fidelity_yield_raw`)
- F_p = k / max(n_pred, n_real): directional precision × coverage capped at 1. Call set =
  prediction-significant ∩ adjudicable (ref lfc defined & ≠0). Null/NaN/0-lfc calls = misses.
  No-call ⇒ 0 when ref found anything; 0/0 perts dropped (cohort 295–300).
- Anchors: b = 0.505–0.522 (chance), r = 0.795–0.832. **Narrowest span (0.28–0.33) ⇒ highest
  scaled leverage per raw point of any metric.** Floor −1.55..−1.85. A genuine half-replicate
  scores *negative* here (coverage penalty) — the field's fid ≈ 0 is no accident.
- ⇒ ~~**Must call ≈ n_real genes**~~ **REFUTED 2026-10-01.** While n_pred ≤ n_real the denominator
  is PINNED at n_real, so a wrong-sign call costs nothing and a right-sign call is pure gain --
  extra calls are free options, and F_p asymptotes to our mean sign accuracy over the whole
  adjudicable set, not to a peak at n_real. Confirmed three independent ways: the local c120->c12000
  sweep is monotone in calls (fid -0.2388 -> -0.0744, jac -0.0297 -> -0.0009); an offline replay of
  the official formulas over `de_real`/`de_pred` reproduces it (flat120 -0.1091 overall vs current,
  and even a per-target ORACLE budget b=n_real gains only +0.0182); and Arc's own metric document
  says it outright -- "calling more genes than the reference found buys nothing, since the coverage
  term saturates; calling fewer costs proportionally." Issue #259 ruled the under-calling penalty
  INTENTIONAL. Call large; the ~12000 budget already saturates against the CPM>5 gate (~10,774
  genes). The original rule below is kept for the record but is wrong:
  precision 0.65 at full coverage ⇒ scaled ≈ +0.45; 0.75 ⇒ ≈ +0.8. Random directions at full
  coverage ⇒ 0.5 raw ⇒ ~scaled 0 (what everyone gets). Direction accuracy is THE lever.

### reach (`de_wilcoxon_direction_reach_raw`)
- Pool = ref-significant genes (n_real). Order by OUR confidence: significant-first → asc pred
  adj-p → asc pred p → desc |pred lfc| → gene name. k* = deepest prefix with sign-purity ≥ 0.9
  (dips may recover); R_p = k*/n_real.
- Anchors: b = 0.047–0.097, r = 0.958–0.978. Exact-reproduction 1.02–1.05 (min headroom).
- ⇒ Our emitted p-values/lfc magnitudes must RANK confident-correct genes first. Ordering
  quality is scored directly — rank fusion calibration matters, not just set membership.

### jac (`de_wilcoxon_sig_jaccard`)
- J_p = |R∩R̂|/|R∪R̂| on significant sets (own gene removed). Empty union ⇒ 1 (agreeing "no
  response" is rewarded!). Cohort = all 300.
- Anchors: b = 0.021–0.037, r = 0.375–0.423. **Exact-reproduction scores 2.48–2.85 — the largest
  headroom of the suite.** Floor only −0.05..−0.11 (cheapest downside).
- ⇒ Every point of raw Jaccard ≈ 2.8× scaled. Raw 0.20 ⇒ ~+0.47; 0.30 ⇒ ~+0.75. Overcalling and
  undercalling cost symmetrically; for perts with tiny predicted response, calling *nothing* can
  be optimal (empty-∩-empty = 1). ⚠️ The Jaccard ceiling is real -- `.unique()` on both sides makes
  tp <= min(a,b) structural, so J <= min(a,b)/max(a,b) and for b>a exactly a/b, ATTAINED when
  R subset P. On H1 we call a median 5,320 against a median n_real of 120 (43x; >10x on 70/97
  targets), so our jac is sitting on that a/b ceiling. BUT closing it is worth almost nothing:
  the oracle b=n_real lifts raw jac only 0.0568 -> 0.0596, because the binding constraint is the
  OVERLAP tp, not the budget. Budget-matching trades a large fid loss for a negligible jac gain.
  "Predicting n_real well is central" does NOT follow and is withdrawn.

### nmae (`de_wilcoxon_lfc_nmae`)
- Gate = ref-significant, finite ref lfc, own gene removed, ≥10 genes else pert omitted
  (cohort 209–261/300). NMAE_p = Σ|l̂fc − lfc| / Σ|lfc| over gate; absent/non-finite pred lfc ⇒ 0.
- Anchors: b ≈ 1.001 (zero-lfc-everywhere = exactly 1 ⇒ scaled 0), r = 0.369–0.431. Scaled floor
  −6 (binds at raw 4.4–4.8); max ≈ +1.58..+1.75 at raw 0.
- ⇒ Zero-shrinkage on genes we're wrong about is punished linearly; full-magnitude on genes we're
  right about is rewarded. Per-confidence-bucket shrinkage λ is the tuning knob. NB: gate is the
  REFERENCE's set — unknown at prediction time; our lfc on all likely-significant genes matters,
  and everything else can stay ~0 (costs nothing on nmae because non-gate genes aren't scored).

## Cross-metric strategy consequences

1. All four DE metrics key on the **reference significant set R_p and its directions** — a good
   estimate of (R_p size, membership, directions, magnitudes, ordering) moves 4 of 6 metrics at
   once. This is the campaign's core modeling target, alongside the trans-effect δ for pds/mse.
2. **DEG-count model predicts n_real(g,t)** — feeds fid coverage, jac balance, and where to stop
   down the confidence ordering.
3. Sig-calling on OUR side is determined by our emitted cells: Wilcoxon(our 400 cells vs real
   NTC pool) — fully simulable locally with the released controls (scoring uses held-out controls
   from the same experiment; treat as distribution-identical, verify via board deltas).
4. Because pds ignores the 300 target-gene rows and DE excludes the own row: **never spend effort
   on the on-target knockdown row itself** except its physiological downstream consequences.
5. Evaluate the actual MSE correction/spread of the emitter; independent bootstrap is one design, not a required algorithm. Depth-match ~20k UMI.
6. fid coverage penalty + jac symmetry mean the "shrunk-context-mean" strategies the field uses
   are structurally capped ≈ 0 on DE metrics — our headroom is real and defensible.
7. Version note: installed cell-eval2 = 0.16.0, spec measured on 0.15.0 — diff the configs on
   upgrade days; pin our env and re-run the parity fixture whenever we bump.
8. Upload vs scoring contract (spec §7, verified empirically): `validate_pair` REQUIRES the
   prediction to contain the control group — the platform concatenates the held-out real NT
   cells onto uploads before scoring. **Local Tier-A runs must append the reference's NT cells
   to the prediction** (label `non-targeting`); challenge uploads must NOT contain them
   (`vcc prep` rejects control rows). With `control_source: real` the metrics read the real
   side's controls either way.
