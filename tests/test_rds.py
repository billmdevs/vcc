import gzip
import struct

import numpy as np
import pytest

from vcc26.signatures.rds import (ALTREP, CHAR, INT, LIST, NILVALUE, REAL, REF, S4, STR, SYM, VEC,
                                  Skipped, as_frame, read_rds)


def _int(value):
    return struct.pack('>i', value)


def _flags(t, *, attr=False, tag=False, obj=False):
    return _int(t | (obj << 8) | (attr << 9) | (tag << 10))


def _char(text):
    data = text.encode()
    return _flags(CHAR) + _int(len(data)) + data


def _strings(values, **flags):
    return _flags(STR, **flags) + _int(len(values)) + b''.join(_char(v) for v in values)


def _integers(values, **flags):
    return _flags(INT, **flags) + _int(len(values)) + np.asarray(values, dtype='>i4').tobytes()


def _reals(values, **flags):
    return _flags(REAL, **flags) + _int(len(values)) + np.asarray(values, dtype='>f8').tobytes()


class _Symbols:
    """Emit a symbol once, then back-references, in stream order as R does."""
    def __init__(self):
        self.table = []

    def __call__(self, name):
        if name in self.table:
            return _int(REF | ((self.table.index(name) + 1) << 8))
        self.table.append(name)
        return _flags(SYM) + _char(name)


def _attributes(symbols, pairs):
    """Tagged pairlist; values are thunks so symbols are numbered in stream order."""
    return b''.join(_flags(LIST, tag=True) + symbols(tag) + value() for tag, value in pairs) + _flags(NILVALUE)


def _seurat_like(path):
    s = _Symbols()

    def factor():
        return _integers([2, 1, -2**31, 2], attr=True, obj=True) + _attributes(s, [
            ('levels', lambda: _strings(['NT', 'STAT1'])), ('class', lambda: _strings(['factor']))])

    def frame():
        return (_flags(VEC, attr=True, obj=True) + _int(3) + factor() + _reals([1.5, 2.0, 3.0, 4.5])
                + _strings(['a', 'b', 'c', 'd'])
                + _attributes(s, [('names', lambda: _strings(['target', 'umi', 'line'])),
                                  ('class', lambda: _strings(['data.frame'])),
                                  ('row.names', lambda: _strings(['c1', 'c2', 'c3', 'c4']))]))

    def assays():
        matrix = _integers(list(range(1000)))
        sequence = (_flags(ALTREP) + _flags(LIST) + s('compact_intseq') + _flags(LIST) + s('base')
                    + _flags(LIST) + _integers([13]) + _flags(NILVALUE) + _reals([5.0, 1.0, 1.0]) + _flags(NILVALUE))
        return _flags(VEC) + _int(2) + matrix + sequence

    body = _flags(S4, attr=True, obj=True) + _attributes(s, [('assays', assays), ('meta.data', frame),
                                                            ('class', lambda: _strings(['Seurat']))])
    payload = b'X\n' + _int(3) + _int(0x040400) + _int(0x030500) + _int(5) + b'UTF-8' + body
    with gzip.open(path, 'wb') as stream:
        stream.write(payload)
    return payload


def test_reads_metadata_and_skips_large_payloads(tmp_path):
    path = tmp_path / 'object.rds'
    _seurat_like(path)
    obj = read_rds(path, max_elements=100)
    assert obj.type == S4
    matrix, sequence = obj.attributes['assays'].value
    assert matrix.value == Skipped(INT, 1000)
    assert sequence.value.tolist() == [1, 2, 3, 4, 5]
    frame = as_frame(obj.attributes['meta.data'])
    assert frame.index.tolist() == ['c1', 'c2', 'c3', 'c4']
    assert frame['target'].isna().tolist() == [False, False, True, False]
    assert frame['target'].dropna().tolist() == ['STAT1', 'NT', 'STAT1']
    assert frame['umi'].tolist() == [1.5, 2.0, 3.0, 4.5]
    assert frame['line'].tolist() == ['a', 'b', 'c', 'd']
    assert obj.attributes['class'].value == ['Seurat']


def test_truncated_stream_fails(tmp_path):
    path = tmp_path / 'object.rds'
    payload = _seurat_like(path)
    with gzip.open(path, 'wb') as stream:
        stream.write(payload[:len(payload) // 2])
    with pytest.raises(EOFError):
        read_rds(path, max_elements=100)


def test_large_vectors_spool_without_losing_values_or_metadata(tmp_path):
    path = tmp_path / 'object.rds'
    _seurat_like(path)
    obj = read_rds(path, max_elements=2, array_dir=tmp_path / 'arrays')
    matrix = obj.attributes['assays'].value[0].value
    assert isinstance(matrix, np.memmap)
    np.testing.assert_array_equal(matrix, np.arange(1000))
    frame = as_frame(obj.attributes['meta.data'])
    np.testing.assert_allclose(frame.umi, [1.5, 2.0, 3.0, 4.5])
    assert frame['target'].dropna().tolist() == ['STAT1', 'NT', 'STAT1']
    with pytest.raises(FileExistsError):
        read_rds(path, max_elements=2, array_dir=tmp_path / 'arrays')
