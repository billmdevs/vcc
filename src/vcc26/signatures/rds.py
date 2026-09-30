"""Stream R serialized (.rds) files without R, skipping large vector payloads.

Seurat objects hold multi-gigabyte count matrices beside small per-cell metadata.
This reader walks the gzip-compressed XDR serialization (format versions 2 and 3),
materializes vectors of at most ``max_elements`` and reads past longer numeric or
raw payloads, leaving a :class:`Skipped` placeholder. Memory therefore scales with
the metadata, not the matrices. Unsupported constructs raise instead of guessing.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import gzip
import struct
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SYM, LIST, CLO, ENV, PROM, LANG, SPECIAL, BUILTIN, CHAR = 1, 2, 3, 4, 5, 6, 7, 8, 9
LGL, INT, REAL, CPLX, STR, DOT, VEC, EXPR, BCODE = 10, 13, 14, 15, 16, 17, 19, 20, 21
EXTPTR, WEAKREF, RAW, S4 = 22, 23, 24, 25
ALTREP, ATTRLIST, ATTRLANG, BASEENV, EMPTYENV = 238, 239, 240, 241, 242
BCREPREF, BCREPDEF, GENERICREF, CLASSREF, PERSIST = 243, 244, 245, 246, 247
PACKAGE, NAMESPACE, BASENAMESPACE, MISSINGARG, UNBOUND = 248, 249, 250, 251, 252
GLOBALENV, NILVALUE, REF = 253, 254, 255
NA_INTEGER = -2**31
_VECTOR = {LGL: ('>i4', np.int32), INT: ('>i4', np.int32), REAL: ('>f8', np.float64),
           CPLX: ('>c16', np.complex128), RAW: ('u1', np.uint8)}
_LATIN1 = 1 << 2


@dataclass
class Skipped:
    """A vector longer than ``max_elements`` that was read past, not stored."""
    type: int
    length: int


@dataclass
class Symbol:
    name: str


@dataclass
class RObject:
    type: int
    value: object = None
    attributes: dict = field(default_factory=dict)


class _Reader:
    def __init__(self, stream, max_elements, array_dir=None):
        self.stream, self.max_elements, self.refs = stream, max_elements, []
        self.array_dir = None if array_dir is None else Path(array_dir)
        self.array_number = 0
        if self.array_dir is not None:
            self.array_dir.mkdir(parents=True, exist_ok=True)

    def read(self, n):
        data = self.stream.read(n)
        if len(data) != n:
            raise EOFError('Truncated R serialization')
        return data

    def skip(self, n):
        while n:
            step = min(n, 1 << 26)
            self.read(step)
            n -= step

    def int(self):
        return struct.unpack('>i', self.read(4))[0]

    def length(self):
        n = self.int()
        if n == -1:
            upper, lower = struct.unpack('>II', self.read(8))
            n = (upper << 32) + lower
        return n

    def item(self):
        return self.item_with_flags(self.int())

    def item_with_flags(self, flags):
        t = flags & 0xFF
        has_attr = flags & (1 << 9)
        if t == NILVALUE:
            return None
        if t in (EMPTYENV, BASEENV, GLOBALENV, UNBOUND, MISSINGARG, BASENAMESPACE):
            return RObject(t)
        if t == REF:
            index = flags >> 8
            return self.refs[(index or self.int()) - 1]
        if t in (PERSIST, PACKAGE, NAMESPACE):
            if self.int() != 0:
                raise ValueError('Unexpected persistent string header')
            value = RObject(t, [self.item() for _ in range(self.int())])
            self.refs.append(value)
            return value
        if t == SYM:
            value = Symbol(self.item())
            self.refs.append(value)
            return value
        if t == ENV:
            self.int()  # locked flag
            value = RObject(ENV)
            self.refs.append(value)
            enclos, frame, hashtab, attributes = self.item(), self.item(), self.item(), self.item()
            value.value = {'enclos': enclos, 'frame': frame, 'hashtab': hashtab}
            value.attributes = _attributes(attributes)
            return value
        if t in (LIST, LANG, CLO, PROM, DOT):
            return self.pairlist(flags)
        if t == ALTREP:
            info, state, attributes = self.item(), self.item(), self.item()
            return self.altrep(info, state, _attributes(attributes))
        if t == CHAR:
            value = self.chars(flags, self.int())
            if has_attr:
                self.item()
            return value
        if t == EXTPTR:
            value = RObject(t)
            self.refs.append(value)
            value.value = (self.item(), self.item())
        elif t == WEAKREF:
            value = RObject(t)
            self.refs.append(value)
        elif t in (SPECIAL, BUILTIN):
            value = RObject(t, self.read(self.int()).decode())
        elif t in _VECTOR:
            n = self.length()
            encoding, dtype = _VECTOR[t]
            width = np.dtype(encoding).itemsize
            if n > self.max_elements and self.array_dir is not None:
                # Stream into native-endian NPY files; never materialize the full vector.
                path = self.array_dir / f'vector_{self.array_number:04d}.npy'
                self.array_number += 1
                if path.exists():
                    raise FileExistsError(f'Refusing to overwrite RDS spool: {path}')
                arr = np.lib.format.open_memmap(path, mode='w+', dtype=dtype, shape=(n,))
                for start in range(0, n, 1_000_000):
                    count = min(1_000_000, n-start)
                    arr[start:start+count] = np.frombuffer(self.read(count*width), dtype=encoding)
                arr.flush()
                value = RObject(t, arr)
            elif n > self.max_elements:
                self.skip(n * width)
                value = RObject(t, Skipped(t, n))
            else:
                value = RObject(t, np.frombuffer(self.read(n * width), dtype=encoding).astype(dtype))
        elif t == STR:
            n = self.length()
            value = RObject(t, [self.string_element() for _ in range(n)])
        elif t in (VEC, EXPR):
            n = self.length()
            value = RObject(t, [self.item() for _ in range(n)])
        elif t == BCODE:
            value = RObject(t, self.bytecode([None] * self.int()))
        elif t == S4:
            value = RObject(t)
        else:
            raise ValueError(f'Unsupported R serialization type {t}')
        if has_attr:
            value.attributes = _attributes(self.item())
        return value

    def chars(self, flags, n):
        if n == -1:
            return None
        return self.read(n).decode('latin-1' if (flags >> 12) & _LATIN1 else 'utf-8', errors='replace')

    def string_element(self):
        flags, n = struct.unpack('>ii', self.read(8))
        if flags & 0xFF != CHAR:
            raise ValueError('String vector element is not a CHARSXP')
        value = self.chars(flags, n)
        if flags & (1 << 9):
            self.item()
        return value

    def pairlist(self, flags):
        t = flags & 0xFF
        if t in (CLO, PROM, DOT):
            attributes = self.item() if flags & (1 << 9) else None
            tag = self.item() if flags & (1 << 10) else None
            return RObject(t, (tag, self.item(), self.item()), _attributes(attributes))
        # Walk CDR chains iteratively: attribute and argument lists can be long.
        cells, first_attributes = [], None
        while True:
            attributes = self.item() if flags & (1 << 9) else None
            if not cells:
                first_attributes = attributes
            tag = self.item() if flags & (1 << 10) else None
            cells.append((tag.name if isinstance(tag, Symbol) else tag, self.item()))
            flags = self.int()
            if flags & 0xFF != LIST:
                tail = self.item_with_flags(flags)
                if tail is not None:
                    cells.append((None, tail))
                return RObject(t, cells, _attributes(first_attributes))

    def altrep(self, info, state, attributes):
        kind = info.value[0][1].name if isinstance(info, RObject) and info.value else None
        if kind in ('compact_intseq', 'compact_realseq'):
            n, start, step = state.value.tolist()
            t, dtype = (INT, np.int32) if kind == 'compact_intseq' else (REAL, np.float64)
            n = int(n)
            value = Skipped(t, n) if n > self.max_elements else (start + step * np.arange(n)).astype(dtype)
            return RObject(t, value, attributes)
        if kind is not None and kind.startswith('wrap_'):
            inner = state.value[0][1]
            return RObject(inner.type, inner.value, attributes or inner.attributes)
        if kind == 'deferred_string':
            source = state.value[0][1]
            if isinstance(source.value, Skipped):
                return RObject(STR, Skipped(STR, source.value.length), attributes)
            if source.type == INT:
                strings = [None if v == NA_INTEGER else str(int(v)) for v in source.value]
            else:
                strings = [None if np.isnan(v) else '%.15g' % v for v in source.value]
            return RObject(STR, strings, attributes)
        raise ValueError(f'Unsupported ALTREP class {kind}')

    def bytecode(self, reps):
        code = self.item()
        constants = []
        for _ in range(self.int()):
            t = self.int()
            if t == BCODE:
                constants.append(self.bytecode(reps))
            elif t in (LANG, LIST, BCREPDEF, BCREPREF, ATTRLANG, ATTRLIST):
                constants.append(self.bytecode_language(t, reps))
            else:
                constants.append(self.item())
        return code, constants

    def bytecode_language(self, t, reps):
        if t == BCREPREF:
            return reps[self.int()]
        if t not in (BCREPDEF, LANG, LIST, ATTRLANG, ATTRLIST):
            return self.item()
        position = -1
        if t == BCREPDEF:
            position, t = self.int(), self.int()
        cell = RObject(LANG if t in (LANG, ATTRLANG) else LIST)
        if position >= 0:
            reps[position] = cell
        attributes = self.item() if t in (ATTRLANG, ATTRLIST) else None
        tag = self.item()
        car = self.bytecode_language(self.int(), reps)
        cdr = self.bytecode_language(self.int(), reps)
        cell.value, cell.attributes = (tag, car, cdr), _attributes(attributes)
        return cell


def _attributes(value):
    if value is None:
        return {}
    if not isinstance(value, RObject) or value.type != LIST:
        raise ValueError('Attributes must be a pairlist')
    return dict(value.value)


def read_rds(path, *, max_elements=5_000_000, array_dir=None):
    """Read gzip XDR RDS; skip large vectors or spool them when array_dir is given.

    Spool directories must not contain prior vector files. A parse failure can
    leave incomplete files; callers must not treat them as a completed import.
    """
    sys.setrecursionlimit(max(sys.getrecursionlimit(), 20000))
    with gzip.open(path, 'rb') as stream:
        reader = _Reader(stream, max_elements, array_dir=array_dir)
        if reader.read(2) != b'X\n':
            raise ValueError('Only gzip-compressed XDR serialization is supported')
        version = reader.int()
        reader.int()
        reader.int()
        if version == 3:
            reader.read(reader.int())
        elif version != 2:
            raise ValueError(f'Unsupported serialization version {version}')
        return reader.item()


def strings(value):
    """Character vector content of an attribute such as names or class."""
    return list(value.value) if isinstance(value, RObject) and value.type == STR else []


def as_frame(frame):
    """Convert a serialized data.frame; factors become categoricals."""
    if not isinstance(frame, RObject) or frame.type != VEC or 'data.frame' not in strings(frame.attributes.get('class')):
        raise ValueError('Not a serialized data.frame')
    columns = {}
    for name, column in zip(strings(frame.attributes.get('names')), frame.value):
        if isinstance(column.value, Skipped):
            raise ValueError(f'Column {name} has {column.value.length} elements; raise max_elements')
        if 'factor' in strings(column.attributes.get('class')):
            codes = column.value.astype(np.int64)
            codes = np.where(codes == NA_INTEGER, 0, codes) - 1
            columns[name] = pd.Categorical.from_codes(codes, categories=strings(column.attributes['levels']))
        elif column.type in (INT, LGL):
            missing = column.value == NA_INTEGER
            dtype = 'boolean' if column.type == LGL else 'Int64'
            columns[name] = pd.array(np.where(missing, 0, column.value), dtype=dtype)
            columns[name][missing] = pd.NA
        elif column.type == STR:
            columns[name] = np.array(column.value, dtype=object)
        else:
            columns[name] = column.value
    row_names = frame.attributes.get('row.names')
    index = strings(row_names) or None
    return pd.DataFrame(columns, index=index)
