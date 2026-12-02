"""Import GSE249595 Jurkat CRISPRi counts as split-half sufficient statistics.

This is deliberately an importer, not a submission builder.  It never copies
source cells into a prediction and it does not touch delivery queues.

Important assay/schema distinction
-----------------------------------
The GEO archive's transcriptome matrices have a 20,606-row gene axis.  They are
raw sparse gene-count matrices, not the 374-row processed TAP-seq summaries that
are often cited for this study.  However, the experiment used a multiplexed
targeted-primer panel (374 intended transcripts in the preprint).  Consequently
the 20,606 rows include off-target/background alignments and must *not* be
described as an unbiased 20,606-gene whole-transcriptome assay.  This importer
preserves every raw count, reports the effective readout concentration, and
lets downstream code decide which genes have useful depth.

The source is high-MOI (the paper reports a median of 13 guides/cell).  A cell
can therefore contribute to several marginal target groups, and a cell bearing
a non-targeting guide is not literally unperturbed.  ``non-targeting`` below is
the randomized high-MOI marginal background used for source-effect estimation.

The two stored halves are intentionally strict: half A uses odd channels and
odd-numbered guides, half B even channels and even-numbered guides.  Calls with
the opposite guide parity are discarded.  Thus both channels and guide IDs are
disjoint across halves, at the price of using about half the eligible calls.
All seven hash labels retain separate target and non-targeting sufficient
statistics.  In particular, activated labels are never pooled before their own
condition-specific background is subtracted.

Primary sources:
  * GEO GSE249595 / GSM7951413--GSM7951428:
    https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE249595
  * Song et al., Nature Cell Biology 27, 493--504 (2025),
    DOI 10.1038/s41556-025-01626-9, PMID 40011559.

Output ``ROOT/<label>`` follows :mod:`vcc26.atlas` conventions:
``sums.npy`` (2 x 301 x challenge genes), ``targets.csv``,
``measured.npy``, and ``complete.json``.  Channel parts are sparse and resumable.
"""
from __future__ import annotations

from vcc26.paths import DATA_ROOT
import argparse
from contextlib import contextmanager
import gzip
import json
from pathlib import Path
import tarfile
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

from vcc26.challenge import axis, panel
from vcc26.provenance import atomic_json, cache_valid, complete, file_identity


GEO = "GSE249595"
GEO_URL = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE249595"
DOI = "10.1038/s41556-025-01626-9"
PMID = "40011559"
LABELS = tuple([f"activated{i}" for i in range(1, 7)] + ["untreated"])
CONTROL = "non-targeting"
ALL_CHANNELS = tuple(range(1, 17))


class Archive:
    """Read gzip members from either an extracted directory or the GEO tar."""

    def __init__(self, source: Path):
        self.source = Path(source)
        self.tar = None if self.source.is_dir() else tarfile.open(self.source, "r")
        names = ([p.name for p in self.source.iterdir()] if self.tar is None
                 else [m.name for m in self.tar.getmembers() if m.isfile()])
        self.names = set(names)

    @contextmanager
    def gzip(self, name: str):
        if name not in self.names:
            raise FileNotFoundError(f"Missing GEO member: {name}")
        if self.tar is None:
            with gzip.open(self.source / name, "rb") as stream:
                yield stream
        else:
            member = self.tar.extractfile(name)
            if member is None:
                raise FileNotFoundError(name)
            with member, gzip.GzipFile(fileobj=member, mode="rb") as stream:
                yield stream

    def close(self):
        if self.tar is not None:
            self.tar.close()


def prefix(channel: int) -> str:
    return f"GSM{7951412 + channel}_channel{channel}"


def read_features(archive: Archive, channel: int, kind: str) -> list[tuple[str, ...]]:
    name = f"{prefix(channel)}_{kind}_features.tsv.gz"
    with archive.gzip(name) as stream:
        return [tuple(line.decode("utf-8").rstrip("\n").split("\t")) for line in stream]


def read_mtx_header(stream) -> tuple[int, int, int]:
    banner = stream.readline().decode("ascii").strip()
    if not banner.startswith("%%MatrixMarket matrix coordinate integer"):
        raise ValueError(f"Expected integer coordinate MatrixMarket file, got {banner!r}")
    for line in stream:
        if not line.startswith(b"%"):
            values = tuple(map(int, line.split()))
            if len(values) != 3 or min(values) < 0:
                raise ValueError(f"Bad MatrixMarket dimensions: {line!r}")
            return values
    raise ValueError("MatrixMarket file has no dimensions")


def iter_mtx_chunks(stream, nnz: int, chunk_bytes: int = 32 << 20):
    """Yield zero-based (row, column, integer value) arrays without per-line Python."""
    residue = b""
    seen = 0
    while True:
        block = stream.read(chunk_bytes)
        if not block:
            payload, residue = residue, b""
        else:
            payload = residue + block
            cut = payload.rfind(b"\n")
            if cut < 0:
                residue = payload
                continue
            payload, residue = payload[:cut + 1], payload[cut + 1:]
        if payload.strip():
            values = np.fromstring(payload, dtype=np.int64, sep=" ")
            if len(values) % 3:
                raise ValueError("Incomplete MatrixMarket coordinate triple")
            triples = values.reshape(-1, 3)
            seen += len(triples)
            yield triples[:, 0] - 1, triples[:, 1] - 1, triples[:, 2]
        if not block:
            break
    if residue.strip():
        raise ValueError("Unparsed MatrixMarket tail")
    if seen != nnz:
        raise ValueError(f"MatrixMarket declared {nnz:,} entries but yielded {seen:,}")


def parse_guide(feature: str) -> tuple[str, int]:
    """Return (target, one-based guide number), preserving internal underscores."""
    try:
        target, suffix = feature.rsplit("_", 1)
        number = int(suffix)
    except (ValueError, AttributeError) as exc:
        raise ValueError(f"Guide feature lacks numeric suffix: {feature!r}") from exc
    if number < 1:
        raise ValueError(f"Guide number must be positive: {feature!r}")
    return target, number


def _load_labels(archive: Archive, channel: int, min_dominance: float):
    features = [row[1] for row in read_features(archive, channel, "labels")]
    # Hash feature names use the reference suffix in every Chromium channel.
    expected = [f"{label}_1" for label in LABELS]
    if features != expected:
        raise ValueError(f"Channel {channel}: unexpected hash labels {features}")
    name = f"{prefix(channel)}_labels_matrix.mtx.gz"
    with archive.gzip(name) as stream:
        nrow, ncol, nnz = read_mtx_header(stream)
        if nrow != len(LABELS):
            raise ValueError(f"Channel {channel}: {nrow} label rows, expected {len(LABELS)}")
        counts = np.zeros((nrow, ncol), dtype=np.uint32)
        for rows, cols, values in iter_mtx_chunks(stream, nnz):
            if rows.min(initial=0) < 0 or rows.max(initial=-1) >= nrow or cols.min(initial=0) < 0 or cols.max(initial=-1) >= ncol:
                raise ValueError("Hash-label coordinate outside matrix")
            if np.any(values <= 0) or np.any(values > np.iinfo(np.uint32).max):
                raise ValueError("Hash entries must be positive uint32 counts")
            counts[rows, cols] = values
    conditions = np.full(ncol, -1, dtype=np.int8)
    total = counts.sum(axis=0, dtype=np.uint32)
    top = counts.max(axis=0)
    winner = counts.argmax(axis=0)
    unique = (counts == top[None, :]).sum(axis=0) == 1
    assigned = (total > 0) & unique & (top >= min_dominance * total)
    conditions[assigned] = winner[assigned]
    by_label = np.bincount(conditions[assigned], minlength=len(LABELS))
    return conditions, dict(columns=ncol, raw_nonzero=nnz,
                            min_hash_dominance=min_dominance,
                            assigned=int(assigned.sum()), unassigned=int((~assigned).sum()),
                            assigned_by_label=dict(zip(LABELS, by_label.astype(int).tolist())))


def _load_memberships(archive: Archive, channel: int, conditions: np.ndarray,
                      targets: list[str], min_guide_umi: int):
    features = [row[1] for row in read_features(archive, channel, "guides")]
    target_index = {target: i for i, target in enumerate(targets)}
    mapped = np.full(len(features), -1, dtype=np.int32)
    parity = np.full(len(features), -1, dtype=np.int8)
    for i, feature in enumerate(features):
        target, guide = parse_guide(feature)
        if target in target_index:
            mapped[i] = target_index[target]
            parity[i] = (guide - 1) % 2
    half = (channel - 1) % 2
    selected_feature = (mapped >= 0) & (parity == half)
    name = f"{prefix(channel)}_guides_matrix.mtx.gz"
    packed = []
    all_calls = 0
    mapped_calls = 0
    with archive.gzip(name) as stream:
        nrow, ncol, nnz = read_mtx_header(stream)
        if nrow != len(features) or ncol != len(conditions):
            raise ValueError(f"Channel {channel}: guide/hash matrix dimensions disagree")
        for rows, cols, values in iter_mtx_chunks(stream, nnz):
            if np.any(values <= 0):
                raise ValueError("Guide entries must be positive counts")
            all_calls += len(rows)
            keep = selected_feature[rows] & (conditions[cols] >= 0) & (values >= min_guide_umi)
            mapped_calls += int(keep.sum())
            if keep.any():
                packed.append(cols[keep].astype(np.int64) * len(targets) + mapped[rows[keep]])
    if all_calls != nnz:
        raise AssertionError("Guide call counter mismatch")
    unique = np.unique(np.concatenate(packed)) if packed else np.empty(0, dtype=np.int64)
    pair_cells, pair_targets = np.divmod(unique, len(targets))
    cells, inverse = np.unique(pair_cells, return_inverse=True)
    cell_map = np.full(len(conditions), -1, dtype=np.int32)
    cell_map[cells] = np.arange(len(cells), dtype=np.int32)
    groups = conditions[pair_cells].astype(np.int64) * len(targets) + pair_targets
    indptr = np.r_[0, np.cumsum(np.bincount(inverse, minlength=len(cells)))].astype(np.int64)
    per_cell = np.diff(indptr)
    audit = dict(calls=nnz, panel_or_ntc_features=int((mapped >= 0).sum()),
                 parity_eligible_features=int(selected_feature.sum()),
                 min_guide_umi=min_guide_umi,
                 eligible_calls_before_dedup=mapped_calls,
                 marginal_memberships=len(unique), unique_cells=len(cells),
                 median_selected_memberships=float(np.median(per_cell)) if len(per_cell) else 0.0,
                 max_selected_memberships=int(per_cell.max(initial=0)))
    return dict(cell_map=cell_map, cells=cells, inverse=inverse, groups=groups,
                indptr=indptr, audit=audit)


def _load_rna(archive: Archive, channel: int, conditions: np.ndarray, memberships,
              genes: np.ndarray, n_targets: int, min_depth: int):
    features = read_features(archive, channel, "transcriptome")
    symbols = np.array([row[1] for row in features], dtype=object)
    gene_index = {gene: i for i, gene in enumerate(genes)}
    mapping = np.array([gene_index.get(symbol, -1) for symbol in symbols], dtype=np.int32)
    mapped_rows = mapping >= 0
    # Duplicate symbols are expected in broad GENCODE axes and are intentionally summed.
    selected_sid = []
    selected_gene = []
    selected_value = []
    source_gene_umi = np.zeros((len(LABELS), len(features)), dtype=np.int64)
    depth = np.zeros(len(memberships["cells"]), dtype=np.int64)
    name = f"{prefix(channel)}_transcriptome_matrix.mtx.gz"
    with archive.gzip(name) as stream:
        nrow, ncol, nnz = read_mtx_header(stream)
        if nrow != len(features) or ncol != len(conditions):
            raise ValueError(f"Channel {channel}: RNA/hash matrix dimensions disagree")
        for rows, cols, values in iter_mtx_chunks(stream, nnz):
            if np.any(values <= 0):
                raise ValueError("RNA sparse entries must be positive counts")
            label = conditions[cols]
            labelled = label >= 0
            if labelled.any():
                linear = label[labelled].astype(np.int64) * len(features) + rows[labelled]
                np.add.at(source_gene_umi.ravel(), linear, values[labelled])
            sid = memberships["cell_map"][cols]
            chosen = sid >= 0
            if chosen.any():
                s = sid[chosen]
                np.add.at(depth, s, values[chosen])
                mapped = mapped_rows[rows[chosen]]
                if mapped.any():
                    selected_sid.append(s[mapped])
                    selected_gene.append(mapping[rows[chosen][mapped]])
                    selected_value.append(values[chosen][mapped])
    ncell = len(depth)
    if selected_value:
        x = sp.coo_matrix((np.concatenate(selected_value),
                           (np.concatenate(selected_sid), np.concatenate(selected_gene))),
                          shape=(ncell, len(genes)), dtype=np.int64).tocsr()
        x.sum_duplicates()
    else:
        x = sp.csr_matrix((ncell, len(genes)), dtype=np.int64)
    keep_cell = depth >= min_depth
    keep_member = keep_cell[memberships["inverse"]]
    member_rows = memberships["inverse"][keep_member]
    member_groups = memberships["groups"][keep_member]
    member = sp.coo_matrix((np.ones(len(member_rows), dtype=np.int8),
                            (member_rows, member_groups)),
                           shape=(ncell, len(LABELS) * n_targets)).tocsr()
    sums = (member.T @ x).tocsr()
    cells = np.bincount(member_groups, minlength=len(LABELS) * n_targets).astype(np.int64)
    umis = np.asarray(member.T @ depth).ravel().astype(np.int64)
    readout_umi = np.zeros((len(LABELS), len(genes)), dtype=np.int64)
    for source_row, dest in enumerate(mapping):
        if dest >= 0:
            readout_umi[:, dest] += source_gene_umi[:, source_row]
    q = ([float(v) for v in np.quantile(depth, [0.1, 0.5, 0.9])]
         if len(depth) else [0.0, 0.0, 0.0])
    audit = dict(entries=nnz, source_features=len(features),
                 mapped_feature_rows=int(mapped_rows.sum()), mapped_axis_genes=int(len(np.unique(mapping[mapped_rows]))),
                 selected_cells_before_depth=ncell, selected_cells_after_depth=int(keep_cell.sum()),
                 min_rna_depth=min_depth, selected_depth_q10_median_q90=q,
                 mapped_selected_nonzero=int(x.nnz))
    return sums, cells, umis, readout_umi, source_gene_umi, symbols, audit


def import_channel(archive: Archive, channel: int, work: Path, genes: np.ndarray,
                   targets: list[str], min_depth: int, min_hash_dominance: float,
                   min_guide_umi: int):
    part = work / f"channel_{channel:02d}"
    marker = part / "complete.json"
    identity = dict(geo=GEO, channel=channel, min_rna_depth=min_depth,
                    min_hash_dominance=min_hash_dominance, min_guide_umi=min_guide_umi,
                    split="odd channel+odd guide versus even channel+even guide",
                    script=file_identity(__file__))
    if cache_valid(marker, identity):
        print(f"channel {channel}: cached", flush=True)
        return
    started = time.time()
    conditions, label_audit = _load_labels(archive, channel, min_hash_dominance)
    memberships = _load_memberships(archive, channel, conditions, targets, min_guide_umi)
    sums, cells, umis, readout, source_umi, symbols, rna_audit = _load_rna(
        archive, channel, conditions, memberships, genes, len(targets), min_depth)
    part.mkdir(parents=True, exist_ok=True)
    sp.save_npz(part / "sums.npz", sums, compressed=True)
    np.savez_compressed(part / "stats.npz", cells=cells, umis=umis,
                        readout_umi=readout, source_gene_umi=source_umi)
    if not (work / "source_gene_names.npy").exists():
        np.save(work / "source_gene_names.npy", symbols)
    audit = dict(channel=channel, half="a" if channel % 2 else "b",
                 guide_parity="odd" if channel % 2 else "even",
                 label_calls=label_audit, guide_calls=memberships["audit"], rna=rna_audit,
                 seconds=time.time() - started)
    atomic_json(part / "audit.json", audit)
    complete(marker, identity,
             [part / "sums.npz", part / "stats.npz", part / "audit.json"])
    print(json.dumps(audit, sort_keys=True), flush=True)


def _profile(counts):
    counts = np.asarray(counts, dtype=np.float64)
    return np.log1p(5e4 * counts / np.maximum(counts.sum(axis=-1, keepdims=True), 1.0))


def _reliability(sums: np.ndarray, table: pd.DataFrame, measured: np.ndarray,
                 panel_genes: np.ndarray, min_cells: int = 10):
    usable = ((table.cells_a.to_numpy() >= min_cells) &
              (table.cells_b.to_numpy() >= min_cells))
    usable[-1] = False
    rows = np.flatnonzero(usable)
    if not len(rows):
        return dict(targets=0, median_cosine=None, top1_retrieval=None)
    cols = measured & ~panel_genes
    control = len(table) - 1
    a = _profile(sums[0, rows][:, cols]) - _profile(sums[0, control][None, cols])
    b = _profile(sums[1, rows][:, cols]) - _profile(sums[1, control][None, cols])
    na = np.linalg.norm(a, axis=1)
    nb = np.linalg.norm(b, axis=1)
    valid = (na > 0) & (nb > 0)
    if not valid.any():
        return dict(targets=len(rows), nonzero=0, median_cosine=None, top1_retrieval=None)
    a, b, na, nb = a[valid], b[valid], na[valid], nb[valid]
    sim = (a / na[:, None]) @ (b / nb[:, None]).T
    return dict(targets=len(rows), nonzero=int(valid.sum()),
                median_cosine=float(np.median(np.diag(sim))),
                top1_retrieval=float(np.mean(np.argmax(sim, axis=1) == np.arange(len(sim)))))


def finalize(work: Path, out: Path, channels: tuple[int, ...], genes: np.ndarray,
             targets: list[str], source_identity: dict, min_depth: int,
             min_hash_dominance: float, min_guide_umi: int):
    if channels != ALL_CHANNELS:
        raise ValueError("Refusing to mark a partial channel set complete; use all channels 1-16")
    parts = [work / f"channel_{c:02d}" for c in channels]
    if not all((part / "complete.json").exists() for part in parts):
        raise FileNotFoundError("One or more channel parts are incomplete")
    source_symbols = np.load(work / "source_gene_names.npy", allow_pickle=True)
    source_umi = np.zeros((len(LABELS), len(source_symbols)), dtype=np.int64)
    panel_genes = np.isin(genes, targets[:-1])
    reports = {}
    out.mkdir(parents=True, exist_ok=True)
    for label_i, label in enumerate(LABELS):
        root = out / label
        root.mkdir(parents=True, exist_ok=True)
        sums = np.zeros((2, len(targets), len(genes)), dtype=np.int64)
        cells = np.zeros((2, len(targets)), dtype=np.int64)
        umis = np.zeros((2, len(targets)), dtype=np.int64)
        readout = np.zeros(len(genes), dtype=np.int64)
        source_label_umi = np.zeros(len(source_symbols), dtype=np.int64)
        for channel, part in zip(channels, parts):
            half = (channel - 1) % 2
            sparse = sp.load_npz(part / "sums.npz")
            block = sparse[label_i * len(targets):(label_i + 1) * len(targets)]
            sums[half] += block.toarray()
            stats = np.load(part / "stats.npz")
            cells[half] += stats["cells"].reshape(len(LABELS), len(targets))[label_i]
            umis[half] += stats["umis"].reshape(len(LABELS), len(targets))[label_i]
            readout += stats["readout_umi"][label_i]
            source_label_umi += stats["source_gene_umi"][label_i]
        source_umi[label_i] = source_label_umi
        measured = readout > 0
        np.save(root / "sums.npy", sums)
        np.save(root / "measured.npy", measured)
        np.save(root / "readout_umi.npy", readout)
        table = pd.DataFrame(dict(target=targets, cells_a=cells[0], cells_b=cells[1],
                                  umi_a=umis[0], umi_b=umis[1]))
        table.to_csv(root / "targets.csv", index=False)
        total = int(source_label_umi.sum())
        ordered = np.sort(source_label_umi)[::-1]
        cumulative = np.cumsum(ordered)
        effective = {str(p): int(np.searchsorted(cumulative, p * total) + 1) if total else 0
                     for p in (0.5, 0.9, 0.95, 0.99)}
        report = dict(label=label, total_marginal_memberships=int(cells.sum()),
                      unique_targets_both_halves=int(np.sum((cells[0, :-1] > 0) & (cells[1, :-1] > 0))),
                      cells_per_target_a=np.quantile(cells[0, :-1], [.1, .5, .9]).tolist(),
                      cells_per_target_b=np.quantile(cells[1, :-1], [.1, .5, .9]).tolist(),
                      control_cells_a=int(cells[0, -1]), control_cells_b=int(cells[1, -1]),
                      source_rna_umi=total, source_genes_nonzero=int(np.sum(source_label_umi > 0)),
                      genes_for_cumulative_umi=effective,
                      reliability=_reliability(sums, table, measured, panel_genes))
        reports[label] = report
        atomic_json(root / "audit.json", report)
        identity = dict(source=source_identity, geo=GEO, doi=DOI, pmid=PMID,
                        label=label, min_rna_depth=min_depth,
                        min_hash_dominance=min_hash_dominance, min_guide_umi=min_guide_umi,
                        split="half A odd channels+odd guides; half B even channels+even guides",
                        high_moi="marginal target-vs-NTC-carrier statistics; cells may appear in multiple target groups",
                        assay="20,606-row raw gene matrix from a 374-target TAP-seq primer-enriched assay; not unbiased whole transcriptome",
                        code=file_identity(__file__))
        complete(root / "complete.json", identity,
                 [root / "sums.npy", root / "targets.csv", root / "measured.npy",
                  root / "readout_umi.npy", root / "audit.json"], **report)
    np.save(out / "source_gene_names.npy", source_symbols)
    np.save(out / "source_gene_umi_by_label.npy", source_umi)
    summary = dict(source=source_identity, labels=reports,
                   state_match=dict(
                       context_A="identified locally as Jurkat, but the challenge manifest has no activation annotation",
                       primary="untreated",
                       reason="anti-TCR/CD28 activation for 24 h is a strong intervention absent from the challenge metadata",
                       activated_use="auxiliary/context-response prior only; subtract each activated hash's own NTC marginal background before averaging",
                       caveat="control-profile correlations are distorted by TAP-seq primer enrichment"),
                   schema=dict(transcriptome_feature_rows=len(source_symbols),
                               intended_targeted_primer_genes=374,
                               interpretation="raw broad-axis counts with enriched panel plus off-target/background reads; not unbiased whole transcriptome"))
    atomic_json(out / "benchmark.json", summary)
    print(json.dumps(summary, indent=2, sort_keys=True), flush=True)


def source_info(path: Path) -> dict:
    path = Path(path).resolve()
    if path.is_dir():
        # The extracted directory came from the sidecar-verified tar.  Avoid
        # hashing 144 members again; dimensions and entry counts are validated.
        tar = path.parent / "GSE249595_RAW.tar"
        md5 = path.parent / "GSE249595_RAW.tar.md5"
    else:
        tar = path
        md5 = path.with_name(path.name + ".md5")
    info = dict(path=str(path), geo=GEO, geo_url=GEO_URL, doi=DOI, pmid=PMID)
    if tar.exists():
        info.update(tar_path=str(tar.resolve()), tar_bytes=tar.stat().st_size)
    if md5.exists():
        info["tar_md5_sidecar"] = md5.read_text().strip().split()[0]
    return info


def parse_channels(value: str) -> tuple[int, ...]:
    channels = tuple(sorted({int(x) for x in value.split(",") if x.strip()}))
    if not channels or min(channels) < 1 or max(channels) > 16:
        raise argparse.ArgumentTypeError("channels must be comma-separated integers in 1..16")
    return channels


def main(args):
    started = time.time()
    genes = axis()
    targets = list(panel()) + [CONTROL]
    if len(targets) != 301 or len(set(targets)) != len(targets):
        raise ValueError("Expected 300 unique challenge targets plus non-targeting")
    args.work.mkdir(parents=True, exist_ok=True)
    archive = Archive(args.source)
    try:
        for channel in args.channels:
            import_channel(archive, channel, args.work, genes, targets, args.min_rna_depth,
                           args.min_hash_dominance, args.min_guide_umi)
    finally:
        archive.close()
    if args.channels == ALL_CHANNELS and not args.no_finalize:
        finalize(args.work, args.out, args.channels, genes, targets,
                 source_info(args.source), args.min_rna_depth,
                 args.min_hash_dominance, args.min_guide_umi)
    else:
        print(json.dumps(dict(status="parts_only", channels=args.channels,
                              work=str(args.work), seconds=time.time() - started)), flush=True)


if __name__ == "__main__":
    default_raw = DATA_ROOT / "raw/song2025_jurkat_gw"
    default_source = (default_raw / "extracted" if (default_raw / "extracted").is_dir()
                      else default_raw / "GSE249595_RAW.tar")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=default_source)
    parser.add_argument("--work", type=Path, default=DATA_ROOT / "work/song_jurkat_import")
    parser.add_argument("--out", type=Path, default=DATA_ROOT / "atlas/song_jurkat")
    parser.add_argument("--channels", type=parse_channels,
                        default=ALL_CHANNELS,
                        help="comma-separated 1..16; partial sets make resumable parts only")
    parser.add_argument("--min-rna-depth", type=int, default=500,
                        help="minimum total source RNA UMI for a selected cell")
    parser.add_argument("--min-hash-dominance", type=float, default=0.5,
                        help="minimum winning-hash share; unique top hash is also required")
    parser.add_argument("--min-guide-umi", type=int, default=5,
                        help="minimum raw guide-capture UMI for a marginal guide call")
    parser.add_argument("--no-finalize", action="store_true")
    main(parser.parse_args())
