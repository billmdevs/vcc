"""Content identities, stable random streams, and completion manifests."""
from __future__ import annotations
import hashlib
import json
import os
from pathlib import Path
from functools import lru_cache


def canonical(value) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)


def digest(value) -> str:
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def stable_seed(seed: int, *parts: str) -> int:
    return int.from_bytes(hashlib.sha256(canonical([seed, *parts]).encode()).digest()[:8], "big")


@lru_cache(maxsize=256)
def _hash_file(path: str, size: int, mtime_ns: int, ctime_ns: int) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def file_identity(path: str | Path) -> dict:
    p = Path(path).resolve()
    stat = p.stat()
    return {"path": str(p), "bytes": stat.st_size,
            "sha256": _hash_file(str(p), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)}


def source_identity(paths) -> dict:
    return {str(Path(p).resolve()): file_identity(p)["sha256"] for p in sorted(map(str, paths))}


def atomic_json(path: str | Path, value) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    tmp = p.with_name(p.name + f".{os.getpid()}.partial")
    tmp.write_text(json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")
    tmp.replace(p)


def cache_valid(manifest_path: Path, identity: dict) -> bool:
    if not manifest_path.exists():
        return False
    try:
        stored = json.loads(manifest_path.read_text())
        if stored["identity"] != identity or stored["status"] != "complete":
            return False
        return all(file_identity(p)["sha256"] == h for p, h in stored["outputs"].items())
    except (OSError, ValueError, KeyError):
        return False


def complete(manifest_path: Path, identity: dict, outputs, **extra) -> None:
    atomic_json(manifest_path, {"status": "complete", "identity": identity,
                "outputs": {str(Path(p).resolve()): file_identity(p)["sha256"] for p in outputs}, **extra})
