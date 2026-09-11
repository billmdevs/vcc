"""Batch-load reference evidence once, retaining nonsignificant measured effects."""
from __future__ import annotations
from pathlib import Path
import numpy as np
import polars as pl

CONTEXTS = {"replogle_k562_gwps": "K562", "replogle_k562_essential": "K562",
            "replogle_rpe1": "RPE1", "vcc2025_h1": "H1", "xatlas_hct116": "HCT116",
            "xatlas_hek293t": "HEK293T", "feng_nonfitness": "Feng_iPSC",
            "xatlas_hct116_global": "HCT116", "xatlas_hct116_matched": "HCT116"}


def assert_held_out(corpora, context):
    if any(CONTEXTS.get(c) == context for c in corpora):
        raise ValueError(f"Held-out context {context} appears in reference corpora")
    if any(c not in CONTEXTS for c in corpora):
        raise ValueError("Unknown reference context: register its biological identity before use")


class TransferLibrary:
    def __init__(self, corpora, targets, sig_dir, *, held_out=None, corpus_weights=None):
        """corpus_weights: {corpus: weight} for combining references.

        Averaging references equally assumes they are equally informative, and they are
        not: adding HEK293T (median on-target knockdown 51.5%) to K562+HCT116 lowered
        expression-space alignment 0.067 -> 0.063 and the H1 score 0.2460 -> 0.2258.
        A weaker screen should dilute a stronger one less.
        """
        if held_out:
            assert_held_out(corpora, held_out)
        weights = {c: float((corpus_weights or {}).get(c, 1.0)) for c in corpora}
        if any(w < 0 for w in weights.values()) or not any(weights.values()):
            raise ValueError(f"Corpus weights must be nonnegative and not all zero: {weights}")
        self.weights = weights
        frames = []
        for corpus in corpora:
            path = Path(sig_dir) / f"{corpus}.de.parquet"
            if not path.exists():
                raise FileNotFoundError(path)
            scan = pl.scan_parquet(path)
            # p_adj carries the evidence behind an effect. Curated corpora may omit it;
            # only evidence weighting needs it, so keep it optional here and fail there.
            has_p_adj = "p_adj" in scan.collect_schema().names()
            columns = ["target", "gene", "log2_fold_change", "sig"] + (["p_adj"] if has_p_adj else [])
            f = (scan.filter(pl.col("target").is_in(targets)).select(columns)
                 .filter(pl.col("log2_fold_change").is_finite())
                 .with_columns(pl.lit(corpus).alias("corpus"),
                               pl.lit(weights[corpus]).alias("weight")).collect())
            if not has_p_adj:
                f = f.with_columns(pl.lit(None, dtype=pl.Float64).alias("p_adj"))
            if f.select(pl.struct("target", "gene").n_unique()).item() != len(f):
                raise ValueError(f"Duplicate target/gene evidence in {corpus}")
            frames.append(f)
        evidence = pl.concat(frames)
        self.aggregate = (evidence.group_by("target", "gene").agg(
            ((pl.col("log2_fold_change") * pl.col("weight")).sum()
             / pl.col("weight").sum()).alias("lfc"),
            pl.col("sig").any().alias("any_sig"), pl.len().alias("n_refs"),
            pl.col("log2_fold_change").sign().mean().abs().alias("sign_agreement"),
            pl.col("p_adj").min().alias("best_p_adj")))
        self.by_target = {k[0]: f for k, f in self.aggregate.partition_by("target", as_dict=True).items()}

    def target_scale(self, target, genes, ctrl_cpm, half_sat, *, cap=2.0):
        """Context-specific magnitude for one target, from its own expression.

        Every context currently receives the identical transferred effect vector, so our
        predictions differ across A/B/C only through which control cells the generator
        resamples - not through biology. But a CRISPRi knockdown can only provoke a
        response proportional to what was there to remove: on the challenge panel the same
        target's control expression varies more than 5x across contexts for 65 of 300
        genes. Scale each target's whole effect by a saturating function of its own
        expression here, normalized so the median target keeps full magnitude - this
        redistributes magnitude across targets rather than shrinking everything, which is
        already covered by `shrink`.
        """
        index = {g: i for i, g in enumerate(genes)}
        panel = [ctrl_cpm[index[t]] for t in self.by_target if t in index]
        if not panel or target not in index:
            return 1.0
        saturate = lambda c: c / (c + half_sat)
        reference = saturate(float(np.median(panel)))
        if reference <= 0:
            return 1.0
        return float(np.clip(saturate(float(ctrl_cpm[index[target]])) / reference, 0.0, cap))

    def predict(self, target, genes, ctrl_cpm, *, shrink=0.7, require_significance=True,
                max_genes=3000, cpm_gate=0.5, top_k=0, tail_damp=1.0, evidence_weight=0.0,
                target_half_sat=0.0):
        """Transferred log2 effects on the context axis.

        top_k splits the effect vector by transfer confidence rather than truncating it:
        the top_k most-trusted genes keep their full magnitude, so they clear the
        400-cell detection threshold and are called, while the remainder is scaled by
        tail_damp - small enough to stay under that threshold, nonzero so the profile
        geometry the expression and discrimination metrics read is preserved. Uniform
        shrinkage cannot separate those two roles.
        """
        lfc = np.zeros(len(genes), dtype=np.float64)
        f = self.by_target.get(target)
        if f is None:
            return lfc
        if require_significance:
            f = f.filter(pl.col("any_sig"))
        if top_k:
            # Agreement across independent references, and having reached significance
            # in any of them, both predict that an effect survives the context change.
            f = f.with_columns((pl.col("lfc").abs()
                                * (0.5 + 0.5 * pl.col("sign_agreement"))
                                * pl.when(pl.col("any_sig")).then(1.5).otherwise(1.0)
                                ).alias("confidence"))
            f = f.sort(["confidence", "gene"], descending=[True, False])
            weights = np.where(np.arange(len(f)) < top_k, 1.0, tail_damp)
        else:
            f = f.sort([pl.col("lfc").abs(), "gene"], descending=[True, False])
            if max_genes:
                f = f.head(max_genes)
            weights = np.ones(len(f))
        if evidence_weight:
            # A shallow screen's largest fold changes are also its least certain, so
            # ranking or scaling on magnitude alone rewards noise. Scale each effect by
            # the evidence behind it instead: confident effects keep their size, weakly
            # supported ones move toward zero. Continuous, so no gene is dropped and the
            # call volume that fid depends on is preserved.
            evidence = f["best_p_adj"].to_numpy().astype(float)
            if np.isnan(evidence).any():
                raise ValueError("evidence_weight requires p_adj in every reference corpus")
            support = (-np.log10(np.clip(evidence, 1e-300, 1.0)) / 3.0)
            moderation = np.clip(support, 0.0, 1.0)
            weights = weights * (1.0 - evidence_weight + evidence_weight * moderation)
        scale = self.target_scale(target, genes, ctrl_cpm, target_half_sat) if target_half_sat else 1.0
        index = {g: i for i, g in enumerate(genes)}
        for gene, effect, w in zip(f["gene"], f["lfc"], weights):
            i = index.get(gene)
            if i is not None and ctrl_cpm[i] >= cpm_gate:
                lfc[i] = shrink * scale * w * effect
        return lfc
