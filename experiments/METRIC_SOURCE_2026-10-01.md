# `vcc2026` DE metrics — exact definitions read from source

**Date:** 2026-10-01
**Source of truth:** `/home/billmdevs/devs/opus-dei/R&D/ai4science/vicells/vcc/third_party/cell-eval2`
— a clean, unmodified clone of `github.com/ArcInstitute/cell-eval2`, `pyproject.toml` version
`0.16.0`, single commit `5e64833 "Import cell_eval2 0.16.0 from ArcInstitute/cell_eval2@241196679ace"`,
`git status` empty. Nothing here is from docs prose or from the GitHub web UI; every formula below is
read off the implementation, and all of it was additionally executed (see §7).

(There is also `cell-eval` **0.8.2** — the *v1* package — installed at
`/home/billmdevs/vcc-data/envs/state/lib/python3.12/site-packages/cell_eval/`. That is a different
package and does **not** define any of these four metrics. Ignore it.)

---

## 0. The one structural fact that frames everything

A submission is **cell-level counts** (an h5ad), not a DE table. `cell_eval2` computes *both* DE
tables itself, including the prediction's p-values:

`src/cell_eval2/run.py:957` → `_compute_de_side(...)` → `de_compute.compute_de(...)`, called at
`run.py:1068` for `side="real"` and `run.py:1077` for `side="pred"`.

So "the number of genes the prediction calls significant" is **not a free parameter** you set — it is
an emergent property of the predicted expression matrix (per-gene effect size *and* within-group
variance across your predicted cells) run through the scorer's own Wilcoxon + BH. You steer it
indirectly. Everything in §5 about call-count geometry is therefore a statement about what your
*predicted matrix's* dispersion buys you.

---

## 1. The `vcc2026` profile config

### 1.1 `src/cell_eval2/configs/vcc2026.yaml` (verbatim, the whole file)

```yaml
metrics: vcc2026
cache_strict: true
pert_col: target
control: non-targeting
version: v2
control_source: real
input_type: counts
max_counts_per_cell: 1000000.0
target_sum: 1000000.0
allow_discrete: false
allow_fractional_counts: false
autodetect_input_type: false
validate_input: true
filter:
  filter_gene_min_cpm_cell: 5.0
num_threads: -1
device: auto
pert_chunk: 512
outdir: null
cache_real: null
cache_pred: null
discrimination:
  distance: cosine
  rank_denominator: n-1
  exclude_target_gene: true
  exclusion_scope: panel
  embed_key: null
  tie_policy: midrank
de:
  p_adj_threshold: 0.05
  min_abs_log2fc: 0.0
  sort_by: abs_log2_fold_change
  method: wilcoxon
  nan_lfc_policy: mask
  backend: auto
  replicate_col: null
  mean_calc: arithmetic
  epsilon: 1.0e-09
  clip_value: null
  fdr_scope: per_pert
  auc_pval_floor: min_nonzero
  auc_pval_floor_value: 1.0e-10
gather_threads: -1
target_gene_map: null
bulk_target_sum: 50000.0
```

**The only parameters that touch the four metrics:** `de.p_adj_threshold = 0.05` (this is α,
applied as a strict `<` on BH-adjusted p-values, on **both** sides), `de.method = wilcoxon`,
`de.fdr_scope = per_pert`, `de.min_abs_log2fc = 0.0` (the effect-size floor is **off**),
`de.nan_lfc_policy = mask`, `filter.filter_gene_min_cpm_cell = 5.0`, `control_source = real`.

There is **no top-k parameter** and **no n_genes parameter** anywhere in these four metrics.

### 1.2 The resolved metric list (executed, not inferred)

`PROFILES["vcc2026"]` — 10 entries, 6 scored:

| metric | scored | direction | anchor | clamps | penalty | metric_min | agg |
|---|---|---|---|---|---|---|---|
| `pds_cosine` | ✓ | higher | 1.0 | (None, None) | none | 0.0 | mean |
| `expr_mse_unbiased` | — | — | — | (0.0, None) | none | — | mean |
| `expr_mse_unbiased_capped` | — | — | — | (0.0, None) | none | — | mean |
| `expr_distance_unbiased` | — | — | — | (0.0, None) | none | — | mean |
| `expr_real_mass_ratio` | — | — | — | (0.0, None) | none | — | mean |
| `expr_mse_unbiased_capped_norm` | ✓ | lower | 0.0 | (0.0, 1.0) | boxcox | — | ratio_of_sums |
| `de_wilcoxon_lfc_nmae` | ✓ | **lower** | 0.0 | **(−6.0, None)** | none | — | mean |
| `de_wilcoxon_direction_fidelity_yield_raw` | ✓ | higher | 1.0 | (None, None) | none | **0.0** | mean |
| `de_wilcoxon_direction_reach_raw` | ✓ | higher | 1.0 | (None, None) | none | **0.0** | mean |
| `de_wilcoxon_sig_jaccard` | ✓ | higher | 1.0 | (None, None) | none | **0.0** | mean |

The four `expr_*` entries are diagnostics (`scored=False`); two of them are the numerator and
denominator of `expr_mse_unbiased_capped_norm`. `avg_score` is a plain unweighted mean over the
**six** scored members.

Registrations: `catalog.py:507` (`lfc_nmae`), `:642` (`direction_fidelity_yield_raw`), `:649`
(`direction_reach_raw`), `:669` (`sig_jaccard`).

### 1.3 Frozen metric constants not reachable from config

| constant | value | where | reachable from config? |
|---|---|---|---|
| `REACH_PURITY_FLOOR` | `0.9` | `metrics/direction.py:29` | **no** — module constant; `de_direction_reach`'s `purity_floor=` arg is function-only (`direction.py:874`, and `catalog.py:649-651` registers with no override) |
| `min_gate_size` | `10` | `metrics/de.py:597` | **no** — the catalog passes the bare function, so the default stands |
| reach `universe` | `"adjudicated"` | `catalog.py:650` | no |
| reach `corrected` | `False` | `catalog.py:650` | no |

Both the purity floor and target-gene exclusion are frozen into the competition rule digest
(`competition.py:470`, `partition.py:223`: `"reach_purity_floor": REACH_PURITY_FLOOR`).
`min_gate_size` is *not* in the digest — it is simply unoverridable.

---

## 2. Shared machinery: how "significant" is determined

### 2.1 The test and the correction

Wilcoxon rank-sum per (target, gene) vs the control group, then **Benjamini–Hochberg within each
target** (`fdr_scope: per_pert`). `src/cell_eval2/de_compute.py:1167`:

```python
def _bh_per_target(df: pl.DataFrame) -> pl.DataFrame:
    """Recompute BH-FDR within each target over `df`'s OWN p_values, row order preserved.

    Every gene gate owes this: BH's step-up reads `i/m` over the rows actually tested, so
    dropping rows changes each target's multiple-testing universe `m` and the incoming `p_adj`
    stops describing the table it sits in.
```
…
```python
    codes = (df["target"].cast(pl.Categorical).to_physical()
             .cast(pl.Int64).fill_null(-1).to_numpy())
    order = np.argsort(codes, kind="stable")
    sorted_codes = codes[order]
    run_start = np.flatnonzero(np.r_[True, sorted_codes[1:] != sorted_codes[:-1]])
    for lo, hi in zip(run_start, np.r_[run_start[1:], order.size]):
        idx = order[lo:hi]
        pv = p[idx]
        valid = ~np.isnan(pv)
        if valid.any():
            adj[idx[valid]] = false_discovery_control(pv[valid], method="bh")
    return df.with_columns(pl.Series("p_adj", adj))
```

So `p_adj` is `scipy.stats.false_discovery_control(method="bh")` over **each target's own** non-NaN
p-values. NaN p-values (constant/degenerate genes) get NaN `p_adj` and are never significant.

Significance everywhere below is **strictly** `p_adj < 0.05`.

### 2.2 The gene universe — the reference-only CPM gate

`de_compute.py:1212` `_apply_cpm_filter`, verbatim from the docstring:

```
Keep (target,gene) rows whose gene clears `threshold` in the REFERENCE group's mean CPM
(negative threshold = keep-all), then recompute BH-FDR per target.
...
⚠️ The REFERENCE group ALONE decides the kept set (#351), so it is one property of the data,
identical for every target. It used to be `target-group OR reference-group`, and that OR made a
row's mere PRESENCE a disclosure of its log2FC's sign
...
⚠️ The per-target BH recomputation below is LOAD-BEARING for that, not bookkeeping. Dropping
rows shrinks each target's multiple-testing universe, and it is applied to EACH SIDE's own
table, so the prediction's `p_adj` is re-adjusted too
```

At `filter_gene_min_cpm_cell: 5.0`, a gene is in the universe iff the **reference group's** mean CPM
> 5. Under `control_source: real` the prediction's reference group *is* the real control pool, so in
practice both sides carry the same gene universe. **BH is then recomputed per target on the surviving
rows, per side** — so shrinking your own significant set is not a local edit: dropping a block of
very-low-p rows collapses the step-up and your remaining marginal calls stop clearing α too.

### 2.3 Pre-metric `p_adj` rewrites

- `de.py:271` `apply_nan_policy(nan_lfc_policy="mask")`: a NaN log2FC row is forced to `p_adj = 1.0`.
- `de.py:300` `apply_lfc_floor(min_abs_log2fc=0.0)`: **inert** at the `vcc2026` value (guarded no-op).

### 2.4 Target-gene exclusion (all four metrics; issue #172)

Each target's own gene is anti-joined out. `de.py:89` `resolve_target_genes` resolves a target label
to a feature by `target_gene_map` then exact label match; `de.py:164` `exclude_on_target` does the
anti-join; `de.py:176` `require_resolution` **raises** if nothing resolves.

`metrics/de.py:17` (the wrapper used by `sig_jaccard` and `lfc_nmae`):

```python
def _exclude_own_gene(df: pl.DataFrame, prepared: PreparedDE, *,
                      who: str, side: str) -> pl.DataFrame:
    """Drop each resolved target's own gene from ``df``, gated and counted. Issue #172.

    Two scored ``vcc2026`` members call this -- ``de_sig_jaccard`` (both sides) and
    ``de_lfc_nmae`` (the real-side gate).
```

### 2.5 "Adjudicable" and "match" — `metrics/direction.py:32` and `:183`

```python
def _defined(col: str) -> pl.Expr:
    """A log2FC carries a direction iff it is non-null, non-NaN and non-zero.

    NOT `is_finite()`: sign(+-inf) is well-defined, so an infinite log2FC (a gene going
    from zero to non-zero expression) IS a direction.
    """
    c = pl.col(col)
    return (c.is_not_null() & c.is_not_nan() & (c != 0)).fill_null(False)
```

```python
    frame = (
        pred.join(real, on=["target", "feature"], how="inner", validate="1:1")
        .with_columns(
            in_denom=_defined("lfc_real"),
            _committed=_defined("lfc_pred"),
            abs_lfc_pred=pl.when(
                pl.col("lfc_pred").is_null() | pl.col("lfc_pred").is_nan().fill_null(True)
            ).then(float("-inf")).otherwise(pl.col("lfc_pred").abs()),
        )
        .with_columns(
            match=(
                pl.col("in_denom")
                & pl.col("_committed")
                & (pl.col("lfc_pred").sign() == pl.col("lfc_real").sign()).fill_null(False)
            )
        )
        .drop("_committed")
    )
```

**Notation used from here on**, per target *t* (target-gene row always already removed):

- `in_denom(g)` ⟺ real log2FC is non-null, non-NaN, **≠ 0** ("the reference can adjudicate *g*")
- `match(g)` ⟺ `in_denom(g)` ∧ pred log2FC non-null/non-NaN/≠0 ∧ `sign` agree
  (a model that declines to commit stays in the denominator and counts as a **miss**)
- `R` = {g : p_adj_real(g) < 0.05}; `P` = {g : p_adj_pred(g) < 0.05}
- `N_conf` = |R|, computed **from the real table alone**, never from the join
- `S` = `P` ∩ `in_denom` ∩ (genes present in *both* DE tables) — the "scored set"
- `n_pred` = |S|, `k` = #{g ∈ S : match(g)}

---

## 3. `de_wilcoxon_direction_fidelity_yield_raw`

### 3.1 Code, verbatim

`src/cell_eval2/metrics/direction.py:385` — the components:

```python
def _components(prepared: PreparedDE) -> pl.DataFrame:
    """`_reference_stats` plus the per-target scored-set size `n_pred` and match count `k`.

    Scored set = {g : p_adj_pred(g) < alpha} INTERSECT {in_denom}, with the target gene
    removed (spec 2.1). `k` counts matches within it. Every perturbation gets a row.
    """
    def build() -> pl.DataFrame:
        alpha = prepared.p_adj_threshold
        scored = _ontarget_excluded_frame(prepared).filter(
            (pl.col("p_adj_pred") < alpha) & pl.col("in_denom")
        )
        agg = scored.group_by("target").agg(
            n_pred=pl.len(), k=pl.col("match").cast(pl.Int64).sum()
        )
        return (
            _reference_stats(prepared)
            .join(agg, on="target", how="left")
            .with_columns(
                n_pred=pl.col("n_pred").fill_null(0).cast(pl.Int64),
                k=pl.col("k").fill_null(0).cast(pl.Int64),
            )
        )
```

`direction.py:343` — `N_conf` (and `q`, `d`, used only by the *corrected* siblings):

```python
    def build() -> pl.DataFrame:
        alpha = prepared.p_adj_threshold
        real = _exclude_on_target(
            prepared.real_df.select(["target", "feature", "log2_fold_change", "p_adj"]),
            prepared,
        )
        sig = real.filter(pl.col("p_adj") < alpha)
        n_conf = sig.group_by("target").len().rename({"len": "n_conf"})
```

`direction.py:761` — **the metric itself** (last line of `_fidelity_family`'s return):

```python
    return comp.with_columns(
        direction_fidelity=fidelity,
        direction_fidelity_raw=fidelity_raw,
        direction_coverage=coverage,
        direction_yield_raw=_safe_div(k, n_conf),
        ...
        direction_fidelity_yield=fidelity_yield,
        direction_fidelity_yield_raw=_safe_div(k, pl.max_horizontal(n_pred, n_conf)),
    )
```

with `direction.py:689`:

```python
def _safe_div(num: pl.Expr, den: pl.Expr) -> pl.Expr:
    """num/den as Float64, with a zero denominator giving NaN rather than +-inf."""
    return (
        pl.when(den == 0)
        .then(pl.lit(_NAN, dtype=pl.Float64))
        .otherwise(num.cast(pl.Float64) / den.cast(pl.Float64))
    )
```

And the authoritative one-line statement, `direction.py:843` (`_FAMILY_DOCS`):

```
"de_direction_fidelity_yield_raw":
    "k/max(n_pred, N_conf) -- the uncorrected companion to fidelity_yield. The "
    "max() denominator makes it exactly min(precision, recall) over the scored set: "
    "over-calling is charged through n_pred, under-calling through N_conf. ⚠️ Issue "
    "#259 called that under-calling penalty a defect and it was RULED INTENTIONAL "
    "(2026-08-15) -- a submission that declines to call collapses to ~0 because it "
    "has no recall, which is the answer this metric is supposed to give.
```

### 3.2 (a) The formula

$$\mathrm{FYR}(t) \;=\; \frac{k(t)}{\max\!\big(n_{\mathrm{pred}}(t),\, N_{\mathrm{conf}}(t)\big)}
\;=\; \min\!\left(\frac{k}{n_{\mathrm{pred}}},\ \frac{k}{N_{\mathrm{conf}}}\right)$$

- $N_{\mathrm{conf}}(t) = |R|$ — from `real_df` **alone** (an inner-join-independent budget).
- $n_{\mathrm{pred}}(t) = |S|$, $S = P \cap \{in\_denom\} \cap (\text{genes in both tables})$.
- $k(t) = \#\{g \in S : \mathrm{sign}\,\widehat{\ell}_g = \mathrm{sign}\,\ell_g\}$.
- Significance: BH-per-target `p_adj < 0.05` on each side. Target gene excluded from both.
- Panel value = **NaN-skipping mean over targets** (`run.py:1978-1980`: `drop_nans().mean()`).
- Degenerate: NaN **iff** `max(n_pred, N_conf) == 0`, i.e. both zero — then dropped from the mean.
  Note the spec-5 precedence chain at `direction.py:737-759` (the `zero_conf → 1.0/0.0`, `q_undef →
  NaN` branches) applies **only** to the *corrected* `fidelity` / `fidelity_yield`. The `_raw`
  member scored by `vcc2026` is a bare `_safe_div` and **never reads `q`**.

**No gene set is unioned here.** The populations are *asymmetric*: the numerator and `n_pred` live on
the **inner join** (`direction.py:184`), while `N_conf` is from the real table only. A reference-
significant gene absent from your pred table counts in `N_conf` but is in no other term.

### 3.3 (c) What the "yield" factor multiplies

Two different objects share the name; only one is scored.

**Scored (`_raw`)** — there is no explicit multiplicative factor in the code; the `max()` denominator
*is* the yield cap. Algebraically, for $n_{\mathrm{pred}} > 0$:

$$\frac{k}{\max(n_{\mathrm{pred}}, N_{\mathrm{conf}})}
= \underbrace{\min\!\left(1, \frac{n_{\mathrm{pred}}}{N_{\mathrm{conf}}}\right)}_{\text{capped coverage = the yield factor}}
\times \underbrace{\frac{k}{n_{\mathrm{pred}}}}_{\text{raw directional precision}}$$

So the yield factor is **capped coverage** $\min(1,\,n_{\mathrm{pred}}/N_{\mathrm{conf}})$, and it
multiplies the **raw directional precision** $k/n_{\mathrm{pred}}$. Direction agreement is computed
over **$S$ = your significant calls that the reference can adjudicate and that exist in both tables** —
*not* over the reference's DE set. Calls on genes the reference did not find significant are fully
inside the precision term.

**Not scored (the corrected sibling `de_direction_fidelity_yield`, `full`/`de` only)**, for contrast —
`direction.py:747`:

```python
    fidelity_yield = (
        pl.when(zero_conf)
        .then(pl.when(zero_pred).then(1.0).otherwise(0.0))
        .when(q_undef)
        .then(pl.lit(_NAN, dtype=pl.Float64))
        .when(zero_pred)
        .then(0.0)
        # min(1, coverage) * fidelity -- the CAPPED-COVERAGE form (spec 2.3), NOT
        # min(fidelity, yield), which flips branch once fidelity < 0 and rewards an
        # under-calling model for calling less.
        .otherwise(pl.min_horizontal(pl.lit(1.0), coverage) * corrected)
        .cast(pl.Float64)
    )
```
there the same factor multiplies the **chance-corrected** fidelity $(k/n_{\mathrm{pred}} - q)/d$ with
$q = \max(n_+, n_-)/n_{\text{votes}}$ over the reference-significant adjudicable set and
$d = \max(1-q,\,0.05)$. **`vcc2026` does not score this one.**

### 3.4 (e) p-values or binary?

**Binary only, on both sides.** `p_adj_pred` enters solely through the `< alpha` filter at
`direction.py:393-395`; no ranking, no magnitudes. The *signs* of log2FC enter; the *magnitudes*
do not.

---

## 4. `de_wilcoxon_direction_reach_raw`

### 4.1 Code, verbatim

`direction.py:411` `_purity_curve` — the ranking and the cumulative purity:

```python
    if universe not in ("adjudicated", "all"):
        raise ValueError(f"universe must be 'adjudicated' or 'all', got {universe!r}")
    if universe == "adjudicated":
        frame = frame.filter(pl.col("p_adj_real") < alpha)
    return (
        frame.with_columns(
            ...
            _sig_pred=(pl.col("p_adj_pred") < alpha).fill_null(False),
        )
        .sort(
            ["target", "_sig_pred", "rank_p_adj", "rank_p_value", "abs_lfc_pred", "feature"],
            descending=[False, True, False, False, True, False],
        )
        .with_columns(
            n_denom=pl.col("in_denom").cast(pl.Int64).cum_sum().over("target"),
            n_match=pl.col("match").cast(pl.Int64).cum_sum().over("target"),
        )
        .with_columns(
            k=pl.col("n_denom"),
            purity=pl.when(pl.col("n_denom") > 0)
            .then(pl.col("n_match") / pl.col("n_denom"))
            .otherwise(None),
        )
        .select(["target", "k", "n_denom", "n_match", "purity"])
    )
```

`direction.py:529` `_k_star`:

```python
def _k_star(curve: pl.DataFrame, *, p0: float | Mapping[str, float]) -> dict[str, int]:
    """Deepest prefix whose purity still reaches p0, per target.

    'Deepest' is literal: purity is not monotone, so a k past a dip counts if purity
    recovers. Targets that never reach p0 are absent from the result -- callers read that
    as k* = 0, a computed zero rather than a missing value.
    """
    if curve.height == 0:
        return {}
    if not isinstance(p0, Mapping):
        hit = curve.filter(pl.col("purity") >= float(p0))
    ...
    hit = hit.group_by("target").agg(pl.max("k").alias("k_star"))
    return dict(zip(hit["target"].to_list(), hit["k_star"].to_list(), strict=True))
```

`direction.py:29`:

```python
#: Purity floor for the RAW form of `de_direction_reach` -- the `vcc2026` scored member.
#: CALIBRATED, not derived, and deliberately INDEPENDENT of alpha; the derivation it
#: replaced produced the metric's own ceiling. See `de_direction_reach`.
REACH_PURITY_FLOOR = 0.9
```

`direction.py:1014-1056` — the metric body (`corrected=False` branch):

```python
    curve = _purity_curve(_ontarget_excluded_frame(prepared), universe=universe, alpha=alpha)
    stats = _reference_stats(prepared)

    if corrected:
        ...
    else:
        p0 = REACH_PURITY_FLOOR if purity_floor is None else float(purity_floor)
    k_star = _k_star(curve, p0=p0)

    out: dict[str, float] = {}
    for target, n_conf, q in zip(stats["target"].to_list(), stats["n_conf"].to_list(),
                                 stats["q"].to_list(), strict=True):
        if n_conf == 0 or (corrected and q is None):
            out[target] = _NAN
        else:
            out[target] = _to_float_nan(k_star.get(target, 0) / n_conf)
    return out
```

### 4.2 (a) The formula

$$\mathrm{RR}(t) \;=\; \frac{k^{*}(t)}{N_{\mathrm{conf}}(t)},\qquad
k^{*}(t) \;=\; \max\Big\{\,k \;:\; \mathrm{purity}_t(k) \ge P_0 = 0.9 \,\Big\},\ \ \max\emptyset := 0$$

The ranked pool for target *t* (`universe="adjudicated"`) is

$$\Pi_t = \{\,g : g \text{ in BOTH DE tables},\ g \ne \text{own gene},\ p^{\mathrm{adj}}_{\mathrm{real}}(g) < 0.05\,\}$$

ordered by the **prediction's** key (see 4.4). Walking that order,

$$\mathrm{purity}_t(k) = \frac{\#\{\text{matches among the first } k \text{ \textbf{adjudicable} pairs}\}}{k}$$

— depth counts **adjudicable** pairs only (`k=pl.col("n_denom")`, aliased deliberately so depth and
the purity denominator cannot drift; issue #204). $N_{\mathrm{conf}}$ is the same real-table-only
budget as in §3. NaN iff `N_conf == 0`. Panel value = NaN-skipping mean over targets.

$P_0 = 0.9$ is **calibrated, not derived from α** — `direction.py:907-916` records that it replaced
the old $1-\alpha/2 = 0.975$ because a real split-half replicate's directional accuracy measures
0.9561 / 0.9391 / 0.9488 on the three official val lines, i.e. *a real experimental replicate failed
the old threshold*. Raw reach does **no arithmetic on α at all**.

Range: $k^{*} \le |\Pi_t| \le N_{\mathrm{conf}}$, so $\mathrm{RR} \in [0,1]$.

### 4.3 (b) Behaviour vs. call count — **essentially independent**

This is the sharpest result in this document, and it is counter-intuitive, so §7 verifies it four
ways. Two structural facts drive it:

1. The pool is filtered on the **reference's** significance (`p_adj_real < alpha`), never on yours.
   **Genes you call significant that the reference did not are not in the pool at all.** Calling
   10 extra genes or 400 extra genes outside *R* changes `reach_raw` by exactly **zero**.
2. Your `p_adj_pred` enters **only as a sort key**. The leading key is the boolean
   `_sig_pred = (p_adj_pred < alpha)`, descending — so your call set partitions the pool into a
   *called block* followed by an *uncalled block*, and within each block the order is
   `(p_adj, p_value, |log2FC| desc, feature)`.

Consequence: `reach_raw` measures **per-gene sign accuracy over the reference's own DE set, ordered
by your confidence**. Your call count matters only insofar as it reorders that pool.

Non-monotone and cliff-shaped. $k^{*}$ is the **deepest** qualifying depth (purity is not monotone, so
a dip that recovers still counts), and the first depth that tolerates a single error is
$\lceil 1/(1-P_0)\rceil = 10$. So one sign error among your top 9 reference-significant genes forces
$k^{*}=0$ **for the whole target** unless purity recovers later. Measured in §7.3: 10 errors out of
100 → `reach_raw = 1.0`; **11** errors out of 100 → `reach_raw = 0.0`.

Known exploit, documented in source (`direction.py:946-968`, `_reference_stats:300-328`): the
no-skill level is $\approx c/N_{\mathrm{conf}}$ and is decided almost entirely at the **head** of a
ranking you control — a first-pair match alone gives $k^{*}\ge 1$ (purity $1/1 \ge P_0$). Fitted
$c \approx 0.96$ for a coin-flip predictor vs $\approx 1.90$ for one that ranks a single
habitual-direction gene first. And because the numerator's pool is an *inner* join while
$N_{\mathrm{conf}}$ is not, **deleting head-ranked misses from your pred table raises `k*`
discontinuously** (measured in-source: 0.0 → 0.8875 on an 80-pair toy), while *declining to call*
those same rows scores even higher (0.975) because `_rank_p` demotes them to the tail.

### 4.4 (e) p-values or binary?

**Both, and ranking dominates.** Full sort key, in order:

| # | key | direction | source |
|---|---|---|---|
| 1 | `_sig_pred = (p_adj_pred < 0.05)` | **desc** (True first) | prediction |
| 2 | `rank_p_adj` = `p_adj_pred` cast Float64, null/NaN → `+inf` | asc | prediction |
| 3 | `rank_p_value` = `p_value_pred` likewise (constant `0.0` if the column is absent/non-numeric) | asc | prediction |
| 4 | `abs_lfc_pred` = \|pred log2FC\|, null/NaN → `−inf` | **desc** | prediction |
| 5 | `feature` | asc | tiebreak |

Note key 3: if your pred DE table has no usable numeric `p_value` column, `direction.py:155` warns and
ranking falls back to `p_adj` alone — BH plateaus then make the ordering coarse *within* a plateau and
keys 4–5 decide. The reference's role is binary only (pool membership) plus the real log2FC sign.

---

## 5. `de_wilcoxon_sig_jaccard`

### 5.1 Code, verbatim — `metrics/de.py:176`, the whole computation

```python
    prepared = _ensure_prepared(prepared, de_pred, de_real, control=control, sort_by=sort_by,
                                p_adj_threshold=p_adj_threshold, nan_lfc_policy=nan_lfc_policy,
                                min_abs_log2fc=min_abs_log2fc)
    T = prepared.p_adj_threshold
    # Jaccard is defined on sets, so unique significant (target, feature) pairs are the
    # definition, not a workaround for dirty input. Uniqueness makes tp <= min(a, b)
    # structural, hence union >= max(a, b) >= 0 and every ratio lies in [0, 1]. It also
    # leaves union == 0 with exactly its documented meaning: a == b == 0, rather than a
    # many-to-many join artifact.
    ...
    real_sig = _exclude_own_gene(
        prepared.real_df.filter(pl.col("p_adj") < T).select("target", "feature").unique(),
        prepared, who="de_sig_jaccard", side="real",
    )
    pred_sig = _exclude_own_gene(
        prepared.pred_df.filter(pl.col("p_adj") < T).select("target", "feature").unique(),
        prepared, who="de_sig_jaccard", side="pred",
    )
    a_map = _count_map(real_sig.group_by("target").len())
    b_map = _count_map(pred_sig.group_by("target").len())
    inter = real_sig.join(pred_sig, on=["target", "feature"], how="inner").group_by("target").len()
    tp_map = _count_map(inter)

    out: dict[str, float] = {}
    for p in prepared.perturbations:
        tp = tp_map.get(p, 0)
        union = a_map.get(p, 0) + b_map.get(p, 0) - tp
        # |R ∪ P| == 0 <=> a == b == 0: neither side called anything significant. Returns
        # 1.0, the set convention J(empty, empty) = 1 -- both sides agree there is no
        # response. Alex's call, 2026-08-02.
        out[p] = 1.0 if union == 0 else tp / union
    return out
```

### 5.2 (a) The formula

$$\mathrm{J}(t) \;=\; \frac{|R_t \cap P_t|}{|R_t \cup P_t|} \;=\; \frac{tp}{a + b - tp},
\qquad a=|R_t|,\; b=|P_t|,\; tp=|R_t\cap P_t|$$

with, for each side independently, deduplicated `(target, feature)` pairs:

$$R_t = \{g \ne \text{own gene}(t) : p^{\mathrm{adj}}_{\mathrm{real}}(t,g) < 0.05\},\qquad
P_t = \{g \ne \text{own gene}(t) : p^{\mathrm{adj}}_{\mathrm{pred}}(t,g) < 0.05\}$$

**Both** sets are intersected *and* unioned; the exclusion is applied symmetrically (and *after*
`.unique()`). Empty union → **1.0** by the $J(\emptyset,\emptyset)=1$ convention, so this member is
finite for every target and is never dropped from the mean. Note each side is counted from its **own**
table with no restriction to shared genes, so a prediction-significant gene absent from the real DE
table still counts in $b$ (in practice the reference-only CPM gate makes the two universes the same —
see §2.2 — but the metric does not enforce it).

### 5.3 (b) Behaviour vs. call count — **the cap is real; here is the derivation**

From the code: `.unique()` on both sides makes both frames true sets, and `inter` is an inner join
between two sets, so

$$tp \le \min(a, b) \quad\text{(structural — the source comment at de.py:223-225 states exactly this)}$$

Therefore

$$|R\cup P| = a + b - tp \;\ge\; a + b - \min(a,b) \;=\; \max(a,b)$$

and so

$$\boxed{\;\mathrm{J} \;=\; \frac{tp}{a+b-tp} \;\le\; \frac{\min(a,b)}{\max(a,b)}\;}$$

**When the prediction over-calls ($b > a$), this is exactly $\mathrm{J} \le a/b = |R|/|P| =
|\mathrm{truth\_DE}|/|\mathrm{pred\_DE}|$, with equality iff $R \subseteq P$.** Confirmed numerically
to the digit in §7.1 — once $tp$ saturates at $a$, the measured Jaccard equals $a/b$ exactly.

Shape in $b$ at fixed $a$: adding one call changes $(tp, b)$ by $(1,1)$ if it is a true positive —
union unchanged, **J strictly increases** — or by $(0,1)$ if a false positive — union $+1$,
**J strictly decreases**. Hence:

- **Not monotone.** Unique interior optimum at $P = R$ (J = 1, requires $b = a$ *and* $tp = a$).
- Rising while your calls are mostly hits, falling once they are mostly misses.
- Hard hyperbolic ceiling $a/b$ above $b = a$: at $|P| = 10\,|R|$ your maximum possible score on this
  member is **0.1**, no matter how good the calls are. Over-calling by 10× costs 90% of the member.
- The chance level is *not* 0: `scales.py:449` records $E[J] \approx (ab/G)/(a+b-ab/G)$, measured
  0.0062 at replicate-sized sets and 0.0121–0.0124 at the generic baseline's set sizes.

This member is **by far the most call-count-sensitive of the four**, and the only one with a hard
$1/|P|$ ceiling.

### 5.4 (e) p-values or binary?

**Binary only, both sides.** `p_adj` appears solely in `filter(pl.col("p_adj") < T)`. No ranking,
no magnitudes, no log2FC at all.

---

## 6. `de_wilcoxon_lfc_nmae`

### 6.1 Code, verbatim — `metrics/de.py:706-804`

```python
    if min_gate_size < 1:
        raise ValueError(f"min_gate_size must be >= 1, got {min_gate_size!r}")
    ...
    T = prepared.p_adj_threshold
    # Issue #172: the perturbed gene's own row leaves the GATE, so it counts in neither the
    # numerator nor the denominator nor `n_gate`.
    real_sig = _exclude_own_gene(
        prepared.real_df.filter(pl.col("p_adj") < T)
        # Real-side non-finite LFCs leave the GATE, before the prediction is joined. A real
        # NaN has no target value to be right about.
        .filter(pl.col("log2_fold_change").is_finite())
        .select("target", "feature", "log2_fold_change"),
        prepared, who="de_lfc_nmae", side="real (gate)",
    )
    ...
    merged = real_sig.join(
        prepared.pred_df.select("target", "feature", "log2_fold_change"),
        on=["target", "feature"], suffix="_pred", how="left",
    )
    ...
    # ONE expression for null AND non-finite -> 0.0. `when(null)` takes the otherwise
    # branch, so nulls are covered without a separate fill_null. NEVER replace this with a
    # filter: dropping the row would shrink n_gate below, which is the whole gameability
    # hole (see the docstring).
    merged = merged.with_columns(
        pl.when(pl.col("log2_fold_change_pred").is_finite())
        .then(pl.col("log2_fold_change_pred"))
        .otherwise(0.0)
        .alias("log2_fold_change_pred")
    )
    agg = merged.group_by("target").agg(
        num=(pl.col("log2_fold_change_pred") - pl.col("log2_fold_change")).abs().mean(),
        den=pl.col("log2_fold_change").abs().mean(),
        n_gate=pl.len(),
    )
    ...
    for target, num, den, n_gate in agg.iter_rows():
        if n_gate < min_gate_size:
            small.append(target)
            continue
        if den is None or not math.isfinite(den) or den == 0.0:
            degenerate.append(target)
            continue
        out[target] = float(num) / float(den)
```

Signature (`de.py:587-598`) pins the only parameter: `min_gate_size: int = 10`.

Docstring, first lines (`de.py:599`):

```
"""Per-perturbation normalized MAE of log2 fold changes over real-significant genes
(issue #208): ``mean|lfc_pred - lfc_real| / mean|lfc_real|``, lower is better.
```

### 6.2 (a) + (d) The formula, and which genes enter

$$\mathrm{NMAE}(t) \;=\;
\frac{\dfrac{1}{|G_t|}\sum_{g\in G_t}\big|\widehat{\ell}_{t,g} - \ell_{t,g}\big|}
     {\dfrac{1}{|G_t|}\sum_{g\in G_t}\big|\ell_{t,g}\big|}
\;=\;\frac{\sum_{g\in G_t}|\widehat{\ell}_{t,g}-\ell_{t,g}|}{\sum_{g\in G_t}|\ell_{t,g}|}$$

**(d) answered precisely:**

- **Which genes:** the **gate** $G_t$ — the **truth's DE set only**. Not the union, not the
  intersection:
  $$G_t = \{\,g \ne \text{own gene}(t)\;:\; p^{\mathrm{adj}}_{\mathrm{real}}(t,g) < 0.05\ \wedge\ \ell_{t,g}\ \text{finite}\,\}$$
  Every filter is **real-side**, applied **before** the prediction is joined. The join is a
  **LEFT** join onto the gate, so the gate size is prediction-independent; a gene you did not
  report, or reported as NaN/±inf, is **filled with $\widehat{\ell}=0$ and kept** (never dropped —
  `de.py:756-758` calls dropping it "the whole gameability hole").
- **What normalizes it:** $\mathrm{mean}_{g\in G_t}|\ell_{t,g}|$ — the **reference's own** mean
  absolute log2FC over the same gate. Same numerator and denominator population, so
  $\widehat{\ell}\equiv 0$ gives exactly **1.0** (the "no-change" anchor).
- **Omission rules** (all real-side, hence identical for every submission): a target is **omitted
  entirely** — not scored 1.0, not filled — if $|G_t| = 0$, or $|G_t| < 10$, or the denominator is
  0 / non-finite. `worst_value=None` in the catalog, so there is no fill. Measured in-source on the
  official val panels: this member returns only **272 / 229 / 218** of 300 targets.

Caveat worth knowing (`de.py:610-619`, issue #286): the exact-1.0 identity holds in log2FC space but
**not** under `control_source="real"`, which is what `vcc2026` scores — a prediction's LFC is computed
against the *real* control's cells, and the per-cell normalize-then-average need not agree with
normalizing the mean. Measured: 1.0058 / 1.0047 / 1.0097 on val A/B/C for an exact-control-mean
submission, and a *dispersed* arm can land up to 0.91% **below** 1.0 for free.

### 6.3 (b) Behaviour vs. call count — **completely independent**

`p_adj_pred` is **never read** by this function. The gate is real-side; the join is left; missing
values are filled, not dropped. Verified in §7.1: the `lfc_nmae` column is bit-identical
(`0.100000`) across a call-count sweep from 0 to 2000.

What it *is* sensitive to: the **magnitudes** of your log2FCs on the reference's DE set. Shrinking
every $\widehat{\ell}$ toward 0 moves you toward exactly 1.0 from either side; overshooting magnitude
is unbounded above (NMAE has no upper bound, which is why `clamp_low=-6.0` exists on the score).

### 6.4 (e) p-values or binary?

**Neither.** Only your log2FC values, and only on the reference's DE set. Your p-values are
irrelevant to this member.

---

## 7. Numerical verification (executed against this source tree)

Synthetic single-target panel, 2001 features, target `TGT` resolving to its own gene (so exclusion is
live), $N_{\mathrm{conf}} = 100$ reference-significant genes (70 up / 30 down → $q = 0.70$,
confirmed), non-significant reference log2FC = ±0.05 (nonzero → adjudicable). The prediction ranks the
100 truth genes first, then the rest; per-gene sign accuracy 0.95 on the truth set and 0.50 off it;
log2FC magnitudes exact, so `lfc_nmae` isolates signs. $M$ = number of genes called significant.

### 7.1 The call-count sweep

```
     M  n_pred  N_conf     k   |P|   |R|  fid_yld_raw  reach_raw   jaccard  |R|/|P| cap  lfc_nmae
     0       0     100     0     0   100     0.000000   1.000000  0.000000          nan  0.100000
     1       1     100     1     1   100     0.010000   1.000000  0.010000   100.000000  0.100000
     5       5     100     4     5   100     0.040000   1.000000  0.050000    20.000000  0.100000
    10      10     100     9    10   100     0.090000   1.000000  0.100000    10.000000  0.100000
    25      25     100    22    25   100     0.220000   1.000000  0.250000     4.000000  0.100000
    50      50     100    46    50   100     0.460000   1.000000  0.500000     2.000000  0.100000
    80      80     100    75    80   100     0.750000   1.000000  0.800000     1.250000  0.100000
   100     100     100    95   100   100     0.950000   1.000000  1.000000     1.000000  0.100000
   120     120     100   106   120   100     0.883333   1.000000  0.833333     0.833333  0.100000
   150     150     100   120   150   100     0.800000   1.000000  0.666667     0.666667  0.100000
   200     200     100   148   200   100     0.740000   1.000000  0.500000     0.500000  0.100000
   300     300     100   201   300   100     0.670000   1.000000  0.333333     0.333333  0.100000
   500     500     100   307   500   100     0.614000   1.000000  0.200000     0.200000  0.100000
   800     800     100   455   800   100     0.568750   1.000000  0.125000     0.125000  0.100000
  1200    1200     100   647  1200   100     0.539167   1.000000  0.083333     0.083333  0.100000
  2000    2000     100  1050  2000   100     0.525000   1.000000  0.050000     0.050000  0.100000
```

Reading it:

- **`jaccard` equals the `|R|/|P|` cap exactly for every $M \ge 120$.** The cap is attained, not
  merely respected, because $R \subseteq P$ there. The derivation in §5.3 is confirmed to the digit.
- **`fid_yld_raw` has an interior optimum at $M = N_{\mathrm{conf}} = 100$** (0.95 = the truth-set sign
  accuracy). Below that it is $k/N_{\mathrm{conf}}$ (rising, non-decreasing in $M$); above it is
  $k/n_{\mathrm{pred}}$ = running precision (falling). It is **not** bounded by
  $N_{\mathrm{conf}}/n_{\mathrm{pred}}$ — note $k = 1050 > N_{\mathrm{conf}} = 100$ at $M=2000$. It
  **asymptotes to your mean per-gene sign accuracy over the whole adjudicable universe** (0.525 here,
  ≈ the 0.5 chance level off the truth set), which is exactly the 0.5 no-skill base
  `scales.py:427` records. Over-calling is therefore only *mildly* penalized on this member.
- **`lfc_nmae` is constant at 0.100000** across the entire sweep (5 flipped signs × |Δ| = 2 over 100
  gate genes / mean|real lfc| = 1.0). Fully call-count-independent.
- **`reach_raw` is constant at 1.0** — see 7.2–7.4.

Perfect-direction control arm (every called sign correct), which isolates the pure geometry —
`fid_yld_raw` becomes exactly $\min(1, n_{\mathrm{pred}}/N_{\mathrm{conf}})$ and saturates:

```
     M  n_pred     k  fid_yld_raw  reach_raw   jaccard
    10      10    10     0.100000   1.000000  0.100000
    50      50    50     0.500000   1.000000  0.500000
   100     100   100     1.000000   1.000000  1.000000
   200     200   200     1.000000   1.000000  0.500000
   500     500   500     1.000000   1.000000  0.200000
  2000    2000  2000     1.000000   1.000000  0.050000
```

Note the asymmetry this exposes: with perfect directions, over-calling 20× costs `fid_yld_raw`
**nothing** (1.0 → 1.0) while it costs `sig_jaccard` **95%** (1.0 → 0.05).

The `in_denom` subtlety, made visible — same sweep with every non-significant reference log2FC set to
**exactly 0.0** (unadjudicable), so predicted false positives there never enter $n_{\mathrm{pred}}$:

```
     M  n_pred     k  fid_yld_raw   jaccard
   100     100    95     0.950000  1.000000
   200     100    95     0.950000  0.500000
   500     100    95     0.950000  0.200000
  2000     100    95     0.950000  0.050000
```

`fid_yld_raw` goes **blind to over-calling** while `sig_jaccard` does not. On real data the real
log2FC is essentially never exactly 0, so this is mostly a statement about *genes missing from the
real DE table* (dropped by the 5-CPM reference gate): calls there are invisible to
`fid_yld_raw`/`reach_raw` but **do** count in `|P|` for `sig_jaccard`.

### 7.2–7.4 `reach_raw`: what it actually depends on

600 features, 100 reference-significant genes all with real log2FC = +1, 15 sign errors placed by
construction, $M$ = call count.

**(A) the 15 errors at the HEAD of the prediction's ranking:**
```
    M called  reach_raw    k*  pool
           0   0.000000     0   100
           5   0.000000     0   100
          15   0.000000     0   100
          50   0.000000     0   100
         100   0.000000     0   100
         300   0.000000     0   100
         600   0.000000     0   100
```
**(B) the SAME 15 errors, ranked LAST by the prediction:**
```
    M called  reach_raw    k*
           0   0.000000     0
          50   0.550000    55
          85   0.940000    94
         100   0.940000    94
         600   0.940000    94
```
**(C) prediction calls NOTHING ($M=0$); only sign accuracy varies:**
```
    #wrong   purity  reach_raw
         0     1.00   1.000000
         5     0.95   1.000000
        10     0.90   1.000000
        11     0.89   0.000000
        15     0.85   0.000000
        50     0.50   0.000000
```
**(D) 15 errors in the tail, plus 400 extra calls on non-reference-significant genes:**
```
   M= 85  reach_raw=0.940000  k*=94
   M=485  reach_raw=0.940000  k*=94
```

Conclusions, each independently confirmed:

- The **pool is always 100 = $N_{\mathrm{conf}}$**, independent of $M$ — it is the reference's
  significant set, intersected with your table.
- **(D): 400 extra false calls outside $R$ change `reach_raw` by exactly 0.** Over-calling off the
  reference's DE set is *free* on this member.
- **(A) vs (B): identical call counts, identical error counts, 0.0 vs 0.94** — purely from the
  induced order. Ordering is the entire lever.
- **(C): the cliff.** 10/100 errors → 1.0; 11/100 → 0.0. $\lceil 1/(1-0.9)\rceil = 10$ is the first
  depth that tolerates a single error, so errors concentrated in your top 9 zero the target out.
  (B)'s $k^{*}=55$ and $94$ are exactly $\max\{k : \text{matches}(k)/k \ge 0.9\}$:
  $50/55 = 0.909 \ge 0.9$, $50/56 = 0.893 < 0.9$; $85/94 = 0.904 \ge 0.9$, $85/95 = 0.895 < 0.9$.
- **(B) at $M=0$ reads 0.0** while $M=85$ reads 0.94 — with nothing called, keys 1–3 are all tied and
  the order collapses to $|\widehat{\ell}|$ desc then **alphabetical feature name**. Calling your
  confident genes is what *promotes* them into the prefix; this is the one channel through which the
  call count genuinely moves `reach_raw`.

---

## 8. Call-count behaviour, consolidated — answer to (b)

Let $a = |R|$ (truth DE count), $b = |P|$ (your call count).

| member | monotone in $b$? | interior optimum | upper bound as a function of $b$ | asymptote as $b \to G$ |
|---|---|---|---|---|
| `sig_jaccard` | **no** | **yes, at $P = R$** (J = 1) | $\;\mathbf{\min(a,b)/\max(a,b)}$; for $b>a$ exactly $\mathbf{a/b}$, attained iff $R\subseteq P$ | $\to a/G \approx 0$ |
| `direction_fidelity_yield_raw` | non-decreasing for $b \le a$, decreasing after | **yes, at $b \approx a$** | $\min(1, b/a)$ — *not* $a/b$ | → your **mean sign accuracy** over all adjudicable genes (≈0.5 at no skill) |
| `direction_reach_raw` | **~independent of $b$** | n/a | 1 (structural: $k^\* \le N_{\mathrm{conf}}$) | unchanged |
| `lfc_nmae` | **independent of $b$** | n/a | unbounded above (error metric) | unchanged |

**The answer to your specific question: yes.** `sig_jaccard` is capped at
$|\mathrm{truth\_DE}|/|\mathrm{pred\_DE}|$ whenever the prediction over-calls, derived in §5.3 from
`.unique()` ⇒ $tp \le \min(a,b)$ ⇒ $|R\cup P| \ge \max(a,b)$, and confirmed to be *attained* in §7.1.
`fidelity_yield_raw` does **not** share that cap — its over-calling penalty decays to your mean sign
accuracy rather than to zero, because $k$ is not bounded by $N_{\mathrm{conf}}$.

Net gradient on `avg_score` (two of six members move with $b$, both peaking at $b \approx a$, one
with a hard $1/b$ ceiling): **calibrate your predicted dispersion so the scorer's Wilcoxon calls
roughly as many genes per target as the truth does.** Over-calling is charged twice — hyperbolically
on `sig_jaccard`, mildly on `fidelity_yield_raw` — and under-calling is charged on both as well
(ruled intentional, `direction.py:846-850`). Neither `reach_raw` nor `lfc_nmae` cares.

---

## 9. Scoring and the baseline/reference anchoring scheme

### 9.1 The kernel — `scoring.py:379` `_raw_score`

```python
    r = None
    if policy.anchor is not None and policy.direction == "lower":
        r = (u - policy.anchor) / (b - policy.anchor)   # anchor 0 -> exactly u/b
        s = 1.0 - r                                     # == compat._norm_by_zero
    elif policy.anchor is not None:
        s = (u - b) / (policy.anchor - b)               # anchor 1 -> == compat._norm_by_one
    else:
        gap = (u - b) if policy.direction == "higher" else (b - u)
        s = gap / denominator(b, policy)
```

$u$ = your panel aggregate, $b$ = the **measured baseline** aggregate, $a$ = the anchor. Then
`score_one` clips to `[effective_clamp_low, clamp_high]`.

### 9.2 Two anchors — and the official one is the **measured replicate**

**`from_baseline`** uses the catalog anchor: $a = 1.0$ for the three higher-is-better DE members,
$a = 0.0$ for `lfc_nmae`.

**`from_replicate`** (#276 part C) **replaces** `from_baseline` at `avg_score` for an enrolled
competition run. `score.py:973`:

```python
            if rule is not None and not rb_waivers:
                # #276 part C (Alex, 2026-08-13): `from_replicate` REPLACES `from_baseline` in
                # avg_score. Nulling the old cell rather than leaving both is the whole point
                out = out.with_columns(
                    pl.when(pl.col("metric") == "avg_score")
                      .then(pl.lit(None, dtype=pl.Float64))
                      .otherwise(pl.col("from_baseline"))
                      .alias("from_baseline")
                )
```

`score.py:377` `_replicate_entries` — the substitution:

```python
    """The replicate scale as `(base, Scoring)` pairs: 0 = baseline, 1 = replicate.

    #276 comment 1 fixes the scale; part C makes it POLICY-APPLIED. `score_one` with
    `policy.anchor` set to the measured replicate has `(u - b) / (r - b)` as its unclamped
    linear core for both directions, so the replicate scale needs no arithmetic of its own
    """
...
                policy = replace(spec.scoring, anchor=float(rep), allow_negative_baseline=False)
```

So the **official per-member score is**

$$s_m \;=\; \frac{u_m - b_m}{a_m - b_m}
\qquad\text{(both directions; for `lower` the kernel's } 1-\tfrac{u-a}{b-a}\text{ is the same number)}$$

with $b_m$ = the **measured baseline arm's** aggregate (0 end) and $a_m$ = the **measured split-half
replicate** (1 end). `avg_score` = unweighted mean of the six $s_m$.

### 9.3 The replicate anchor — `anchor.py:1` (module docstring, verbatim)

```
"""Replicate anchor: the 1.0 end of #276's 0=baseline/1=replicate scale.

A RAW split-half replicate, measured on the real data alone. Deliberately NOT
Spearman-Brown corrected and not depth-corrected in any other way
...
ONE shared split-and-score core, so the split semantics never get a second
implementation. `control_source` is forced to "pred" inside that core and is not
optional: under "real" the pred side's DE reference comes from the real side, so scoring
half_b against half_a computes BOTH halves' log2FCs against half_a's control.
```

Five splits off one pinned base seed (`SEED_DERIVATION =
"numpy.random.SeedSequence(base_seed).generate_state(n_splits)"`), averaged. `de_lfc_nmae` uses a
**different estimator** — `FULL_GATE_RAW` (`anchor.py:67`; the others use `SPLIT_HALF_RAW`,
`anchor.py:55`) — because a half calls 1.83–3.36× fewer
genes significant, so the uniform core would average over only 65–79% of the member's cohort;
`compute_lfc_nmae_reference` takes the gate *and denominator* from the **full** real table and only
the numerator's two vectors from the halves. The other members use `SPLIT_HALF_RAW`.

Note the anchor leg runs under `control_source="pred"` while the **scored** leg runs under
`control_source="real"` (§1.1) — the asymmetry is deliberate and documented at `anchor.py:10-18`.

### 9.4 Clamping and missing values

- Three higher members (`BOUNDED_UNFLOORED`, `scoring.py:212`): `clamp_low=None`, `clamp_high=None`,
  `metric_min=0.0`. **A finite score is not clamped at all** (the old clip-at-0 was removed, so
  below-baseline signal is preserved — measured depths to −2.68). A *missing or non-finite* aggregate
  takes the sentinel $= (0 - b)/(a - b) = -b/(a-b)$ (`scoring.py:_sentinel_score`, `_unusable`).
- `lfc_nmae` (`ERROR_LINEAR`, `scoring.py:187`): `direction="lower"`, `anchor=0.0`, `penalty="none"`,
  **`clamp_low=-6.0`**. The Box-Cox tail is straightened to a line; the floor is declared, not
  derived from `penalty_cap`.
- `DEFAULT_PENALTY_CAP = 6.0` is **inert** for the `vcc2026` default path (`scoring.py:17-27`).
- Per-member panel aggregate is a **NaN-skipping mean over perturbations** (`run.py:1979`:
  `pl.col("value").drop_nans().mean()`). So a target returning NaN (both counts zero for
  `fidelity_yield_raw`, `N_conf == 0` for `reach_raw`) is *dropped from the denominator*, not scored 0.
- A **degenerate baseline** on any `vcc2026` member **raises** (`is_decisive`, `catalog.py:229`:
  `or "vcc2026" in spec.profiles`), rather than being silently excluded.

### 9.5 Do not confuse: the frozen `--scale` column

`scales.py:311` defines `low-random_high-1_v10`, a **constant** reference scale used only for an
optional `--scale` output column — *not* the official number. Its bases (`scales.py:415, 427, 441,
450`):

```python
        "de_wilcoxon_lfc_nmae": _lower(1.0, -1.0),
        "pds_cosine": _higher(0.5, -1.0),
        # base 0.5: a coin-flip sign. Measured 0.4863-0.5148 over 12 line x baseline cells.
        "de_wilcoxon_direction_fidelity_yield_raw": _higher(0.5, -1.0),
        ...
        "de_wilcoxon_direction_reach_raw": _higher(0.0, 0.0),
        ...
        "de_wilcoxon_sig_jaccard": _higher(0.0, 0.0),
```

These are the documented **no-skill points**: 0.5 for `fidelity_yield_raw` (coin-flip sign),
≈0 for `reach_raw` (measured 0.0017–0.011 on VCC Test, 0.043–0.081 on the three val lines),
0 for `sig_jaccard` (the theoretical minimum; the *analytic* chance level is
$E[J]\approx(ab/G)/(a+b-ab/G)$ ≈ 0.006–0.012, so this base gives away a little free overlap),
1.0 for `lfc_nmae` (the $\widehat{\ell}\equiv 0$ identity).

---

## 10. Gaps and caveats — stated rather than guessed

1. **No official `vcc2026` baseline or replicate-anchor values are in this tree.** $b_m$ and $a_m$ are
   *measured artifacts* (`baseline.py`, `anchor.py` produce them), not constants in the repo. The
   numbers quoted in docstrings (e.g. `direction_reach_raw` baseline 0.0423 on val A, replicate
   anchor 0.904381) are measurements recorded in comments, not shipped values. Treat them as
   indicative only.
2. **I did not run the full pipeline end-to-end on real data.** §7 exercises the four metric
   functions directly through the real `prepare_de` → metric path, which is exactly the code the
   dispatch calls, but the DE computation itself (Wilcoxon/BH/CPM gate) was supplied synthetically
   rather than computed from counts. The formulas in §§3–6 are read from source; the §7 numbers
   confirm them.
3. **`p_value` on the pred side matters for `reach_raw`** (sort key 3). I confirmed the code path and
   the warning at `direction.py:155` but did not measure how much a missing `p_value` column moves the
   member on real data — in-source the claim is only that BH plateaus make the ordering coarser.
4. The `_sig_pred`-as-leading-sort-key behaviour (§4.4) is from issue #207 and is specifically about
   making `{p_adj < alpha}` a prefix by construction; it is inert when both sides are Float64, which
   every DE producer in the repo emits.
