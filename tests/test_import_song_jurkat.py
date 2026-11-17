"""Synthetic schema and aggregation checks for the GSE249595 importer."""
import gzip
import importlib.util
from pathlib import Path

import numpy as np


SPEC = importlib.util.spec_from_file_location(
    "import_song_jurkat", Path(__file__).parents[1] / "scripts/data/import_song_jurkat.py")
song = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(song)


def _write_gzip(path, text):
    with gzip.open(path, "wt") as stream:
        stream.write(text)


def _features(path, values):
    _write_gzip(path, "".join(f"{value}\t{value}\tGene Expression\n" for value in values))


def _matrix(path, rows, cols, entries):
    body = "".join(f"{r + 1} {c + 1} {v}\n" for r, c, v in entries)
    _write_gzip(path, f"%%MatrixMarket matrix coordinate integer general\n%\n{rows} {cols} {len(entries)}\n{body}")


def test_guide_parser_preserves_internal_underscores():
    assert song.parse_guide("non-targeting_250") == ("non-targeting", 250)
    assert song.parse_guide("HLA_DRA_7") == ("HLA_DRA", 7)


def test_raw_counts_condition_qc_and_marginal_aggregation(tmp_path):
    p = song.prefix(1)
    labels = [f"{label}_1" for label in song.LABELS]
    guides = ["A_1", "A_2", "B_1", "B_2", "non-targeting_1", "non-targeting_2"]
    rna = ["A", "X", "Y"]
    _features(tmp_path / f"{p}_labels_features.tsv.gz", labels)
    _features(tmp_path / f"{p}_guides_features.tsv.gz", guides)
    _features(tmp_path / f"{p}_transcriptome_features.tsv.gz", rna)
    # cell 3 is ambiguous (equal hashes), cell 4 has no hash.  Other hash
    # entries demonstrate that the archive contains raw counts, not binary calls.
    _matrix(tmp_path / f"{p}_labels_matrix.mtx.gz", 7, 6,
            [(0, 0, 8), (1, 1, 9), (6, 2, 12), (0, 3, 5), (1, 3, 5), (6, 5, 7)])
    # Channel 1 keeps odd guide IDs.  A_2 is discarded; B_1 count 4 is below QC.
    _matrix(tmp_path / f"{p}_guides_matrix.mtx.gz", 6, 6,
            [(0, 0, 8), (1, 1, 20), (2, 1, 4), (0, 2, 6),
             (0, 3, 20), (0, 4, 20), (4, 5, 9)])
    _matrix(tmp_path / f"{p}_transcriptome_matrix.mtx.gz", 3, 6,
            [(0, 0, 10), (1, 0, 2), (2, 0, 3),
             (1, 1, 7), (2, 1, 1),
             (0, 2, 5), (1, 2, 1),
             (1, 5, 4), (2, 5, 2)])

    archive = song.Archive(tmp_path)
    conditions, label_audit = song._load_labels(archive, 1, 0.5)
    assert conditions.tolist() == [0, 1, 6, -1, -1, 6]
    assert label_audit["assigned"] == 4
    memberships = song._load_memberships(
        archive, 1, conditions, ["A", "B", "non-targeting"], 5)
    assert memberships["audit"]["marginal_memberships"] == 3
    sums, cells, umis, _, _, _, rna_audit = song._load_rna(
        archive, 1, conditions, memberships, np.array(["X", "A", "Z"]), 3, 6)
    dense = sums.toarray().reshape(7, 3, 3)
    counts = cells.reshape(7, 3)
    totals = umis.reshape(7, 3)
    np.testing.assert_array_equal(dense[0, 0], [2, 10, 0])
    np.testing.assert_array_equal(dense[6, 0], [1, 5, 0])
    np.testing.assert_array_equal(dense[6, 2], [4, 0, 0])
    assert counts[0, 0] == counts[6, 0] == counts[6, 2] == 1
    assert totals[0, 0] == 15 and totals[6, 0] == totals[6, 2] == 6
    assert rna_audit["selected_cells_after_depth"] == 3
    archive.close()
