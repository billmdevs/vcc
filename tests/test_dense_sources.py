import numpy as np
import pytest

from vcc26.deep.sources import select_dense_screen
from vcc26.provenance import complete, file_identity


def artifact(tmp_path, suffix, source, value=1, *, include_axes=True):
    root = tmp_path / 'matrices' / ('screen-' + suffix)
    root.mkdir(parents=True)
    np.save(root / 'lfc.npy', np.array([[value]], dtype=np.float32))
    np.savez(root / 'axes.npz', targets=np.array(['T']), genes=np.array(['G']))
    outputs = [root / 'lfc.npy'] + ([root / 'axes.npz'] if include_axes else [])
    complete(root / 'complete.json', {'source': source, 'code': suffix}, outputs)
    return root


def source_file(tmp_path):
    source = tmp_path / 'screen.de.parquet'
    source.write_bytes(b'current source')
    return source


def test_selects_current_source_and_rejects_corrupt_outputs(tmp_path):
    source = source_file(tmp_path)
    old = file_identity(source)
    artifact(tmp_path, 'first-old', old)
    source.write_bytes(b'updated source')
    current = file_identity(source)
    corrupt = artifact(tmp_path, 'second-corrupt', current)
    (corrupt / 'lfc.npy').write_bytes(b'corrupted')
    expected = artifact(tmp_path, 'third-valid', current)
    assert select_dense_screen('screen', tmp_path, sig_dir=tmp_path) == expected


def test_requires_both_recorded_outputs(tmp_path):
    source = source_file(tmp_path)
    artifact(tmp_path, 'incomplete-manifest', file_identity(source), include_axes=False)
    with pytest.raises(FileNotFoundError, match='source-matched'):
        select_dense_screen('screen', tmp_path, sig_dir=tmp_path)


def test_rejects_distinct_source_matched_artifacts(tmp_path):
    source = source_file(tmp_path)
    artifact(tmp_path, 'one', file_identity(source), value=1)
    artifact(tmp_path, 'two', file_identity(source), value=2)
    with pytest.raises(ValueError, match='Ambiguous'):
        select_dense_screen('screen', tmp_path, sig_dir=tmp_path)


def test_accepts_identical_artifacts_from_older_builders(tmp_path):
    source = source_file(tmp_path)
    first = artifact(tmp_path, 'a', file_identity(source))
    artifact(tmp_path, 'b', file_identity(source))
    assert select_dense_screen('screen', tmp_path, sig_dir=tmp_path) == first
