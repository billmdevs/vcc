"""Resolve completed dense screens against their current source content."""
from vcc26.paths import DATA_ROOT
from pathlib import Path
import json

from vcc26.provenance import cache_valid, file_identity


def select_dense_screen(corpus, work, *, sig_dir=None):
    """Return a source-matched, verified matrix; reject conflicting valid versions.

    Older matrix builders remain usable when their recorded source still matches.
    Byte-identical duplicates are interchangeable, but differing outputs require
    a work directory with one unambiguous version.
    """
    signatures = Path(sig_dir) if sig_dir is not None else DATA_ROOT / 'signatures'
    source = file_identity(signatures / f'{corpus}.de.parquet')
    matches = []
    for root in sorted((Path(work) / 'matrices').glob(corpus + '-*')):
        marker = root / 'complete.json'
        try:
            stored = json.loads(marker.read_text())
            identity = stored['identity']
            if identity.get('source') != source:
                continue
            required = [(root / name).resolve() for name in ['lfc.npy', 'axes.npz']]
            if any(str(p) not in stored['outputs'] for p in required):
                continue
            if not cache_valid(marker, identity):
                continue
            hashes = tuple(stored['outputs'][str(p)] for p in required)
        except (OSError, ValueError, KeyError, TypeError):
            continue
        matches.append((root, hashes))
    if not matches:
        raise FileNotFoundError(f'No completed, source-matched dense screen for {corpus} under {work}')
    if len({hashes for _, hashes in matches}) > 1:
        raise ValueError(f'Ambiguous validated dense screens for {corpus}: {[str(p) for p, _ in matches]}')
    return matches[0][0]
