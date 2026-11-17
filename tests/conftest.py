"""Make every scripts/<group>/ module importable by its bare name, as the scripts themselves do."""
import sys
from pathlib import Path

_SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
sys.path[:0] = [str(d) for d in sorted(_SCRIPTS.iterdir()) if d.is_dir()]
