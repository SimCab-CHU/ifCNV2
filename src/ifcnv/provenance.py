"""Provenance records: which version, parameters and inputs produced an output."""

from __future__ import annotations

import dataclasses
import hashlib
import json
import math
import platform
from collections.abc import Mapping, Sequence
from datetime import UTC, datetime
from importlib import metadata
from pathlib import Path
from typing import Any

from ifcnv import __version__

DEPENDENCIES = ("numpy", "pandas", "pysam", "scikit-learn", "scipy")


def sha256(path: str | Path, chunk_size: int = 1 << 20) -> str:
    """Return the SHA-256 digest of a file, read in chunks."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def describe_file(path: str | Path, *, checksum: bool = False) -> dict[str, Any]:
    """Describe an input file: absolute path, size and, optionally, SHA-256.

    Checksums are meant for small inputs (BED, count matrices); hashing BAM or
    FASTA files would cost more time than the analysis itself.
    """
    path = Path(path)
    info: dict[str, Any] = {"path": str(path.resolve()), "size": path.stat().st_size}
    if checksum:
        info["sha256"] = sha256(path)
    return info


def _package_version(package: str) -> str | None:
    try:
        return metadata.version(package)
    except metadata.PackageNotFoundError:
        return None


def _as_json_value(value: Any) -> Any:
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return _as_json_value(dataclasses.asdict(value))
    if isinstance(value, Mapping):
        return {key: _as_json_value(val) for key, val in value.items()}
    if isinstance(value, (list, tuple)):
        return [_as_json_value(val) for val in value]
    if isinstance(value, float) and not math.isfinite(value):
        return str(value)  # JSON has no infinity or NaN
    return value


def build_record(
    command: str,
    argv: Sequence[str],
    *,
    parameters: Mapping[str, Any] | None = None,
    inputs: Mapping[str, Any] | None = None,
    results: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Build the provenance record of one command.

    Args:
        command: Name of the ifcnv command (``count``, ``call``...).
        argv: Command-line arguments, as given.
        parameters: Parameter objects (dataclasses are converted to dicts).
        inputs: Descriptions of the input files (see :func:`describe_file`).
        results: Summary values estimated from the data (numbers or strings).
    """
    return {
        "tool": "ifcnv",
        "version": __version__,
        "command": command,
        "argv": list(argv),
        "created": datetime.now(UTC).isoformat(timespec="seconds"),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "dependencies": {name: _package_version(name) for name in DEPENDENCIES},
        "parameters": {key: _as_json_value(val) for key, val in (parameters or {}).items()},
        "inputs": dict(inputs or {}),
        "results": {key: _as_json_value(val) for key, val in (results or {}).items()},
    }


def write_record(record: Mapping[str, Any], path: str | Path) -> None:
    """Write a provenance record as indented JSON."""
    text = json.dumps(record, indent=2, default=str)
    Path(path).write_text(text + "\n", encoding="utf-8")
