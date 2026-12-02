"""Where the project lives on disk: one definition of the repo root and the data root.

All project data sits under ``<repo>/data`` (git-ignored). Until 2026-11-17 it sat in
``~/vcc-data``; a path written as ``~/vcc-data/X`` in older records is ``data/X`` now.

Set ``VCC_DATA_DIR`` to use a data root elsewhere (another disk, a test fixture).
"""
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = Path(os.environ.get('VCC_DATA_DIR') or REPO_ROOT / 'data')
