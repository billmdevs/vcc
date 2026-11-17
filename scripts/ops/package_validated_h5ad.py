"""Disk-bounded `.vcc` packaging for an already VCC-validated H5AD.

Use only after ``vcc prep --dry-run`` succeeds. The official writer first
materializes another H5AD; this equivalent writer determines the zstd member
size in a no-output pass, then streams that member directly into the tar.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
import shutil
import tarfile
from pathlib import Path

import zstandard as zstd
from vcc import __version__
from vcc.vccfile import META_MEMBER, META_SCHEMA, PRED_MEMBER, validate_vcc


BUFFER = 8 << 20


class HashingReader:
    def __init__(self, handle):
        self.handle = handle
        self.digest = hashlib.sha256()

    def read(self, size: int = -1) -> bytes:
        block = self.handle.read(size)
        self.digest.update(block)
        return block


def compressor() -> zstd.ZstdCompressor:
    # One worker makes the two passes byte-deterministic. Thread count changes
    # only compressed bytes, not the H5AD recovered by the scorer.
    return zstd.ZstdCompressor(level=3, threads=1)


def size_and_source_sha(path: Path) -> tuple[int, str]:
    total = 0
    with path.open("rb") as raw:
        source = HashingReader(raw)
        with compressor().stream_reader(source) as reader:
            while block := reader.read(BUFFER):
                total += len(block)
        source_sha = source.digest.hexdigest()
    return total, source_sha


def tarinfo(name: str, size: int) -> tarfile.TarInfo:
    info = tarfile.TarInfo(name)
    info.size = size
    info.mode = 0o644
    info.uid = info.gid = 0
    info.uname = info.gname = ""
    info.mtime = 0
    return info


def decompressed_sha(path: Path) -> str:
    digest = hashlib.sha256()
    with tarfile.open(path, "r:*") as archive:
        member = archive.extractfile(PRED_MEMBER)
        if member is None:
            raise ValueError(f"Missing {PRED_MEMBER}")
        with zstd.ZstdDecompressor().stream_reader(member) as reader:
            while block := reader.read(BUFFER):
                digest.update(block)
    return digest.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--nnz", type=int, required=True)
    parser.add_argument("--n-obs", type=int, required=True)
    parser.add_argument("--n-vars", type=int, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)

    before = args.input.stat()
    compressed_size, source_sha = size_and_source_sha(args.input)
    after_count = args.input.stat()
    if (before.st_size, before.st_mtime_ns) != (after_count.st_size, after_count.st_mtime_ns):
        raise RuntimeError("Input changed during the sizing pass")
    free = shutil.disk_usage(args.output.parent).free
    if free < compressed_size + (128 << 20):
        raise OSError(
            f"Need {compressed_size + (128 << 20):,} bytes, have {free:,}"
        )

    meta = {
        "schema": META_SCHEMA,
        "nnz": args.nnz,
        "n_obs": args.n_obs,
        "n_vars": args.n_vars,
        "cli_version": __version__,
    }
    meta_bytes = json.dumps(meta, sort_keys=True).encode("utf-8")
    partial = args.output.with_suffix(args.output.suffix + ".partial")
    try:
        with tarfile.open(partial, "w") as archive:
            archive.addfile(tarinfo(META_MEMBER, len(meta_bytes)), io.BytesIO(meta_bytes))
            with args.input.open("rb") as source:
                with compressor().stream_reader(source) as compressed:
                    archive.addfile(
                        tarinfo(PRED_MEMBER, compressed_size), compressed
                    )
                    if compressed.read(1):
                        raise RuntimeError("Compressed payload exceeded the sizing pass")
        if args.input.stat().st_mtime_ns != before.st_mtime_ns:
            raise RuntimeError("Input changed during packaging")
        validate_vcc(partial)
        recovered_sha = decompressed_sha(partial)
        if recovered_sha != source_sha:
            raise RuntimeError("Packaged payload does not decompress to the input H5AD")
        partial.replace(args.output)
    except Exception:
        partial.unlink(missing_ok=True)
        raise

    report = {
        "input": str(args.input),
        "output": str(args.output),
        "input_bytes": before.st_size,
        "input_sha256": source_sha,
        "compressed_member_bytes": compressed_size,
        "archive_bytes": args.output.stat().st_size,
        "decompressed_sha256": recovered_sha,
        "meta": meta,
    }
    report_path = args.output.with_suffix(".package.json")
    report_path.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
