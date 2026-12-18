from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass

from ifcnv import __version__
from ifcnv.provenance import build_record, describe_file, write_record


@dataclass(frozen=True)
class _Params:
    threshold: float = 0.5
    name: str = "x"


def test_record_round_trip(tmp_path):
    bed = tmp_path / "targets.bed"
    bed.write_text("chr1\t0\t10\n")
    record = build_record(
        "count",
        ["count", "-b", str(bed)],
        parameters={"params": _Params()},
        inputs={"bed": describe_file(bed, checksum=True)},
    )
    path = tmp_path / "provenance.json"
    write_record(record, path)
    loaded = json.loads(path.read_text())

    assert loaded["version"] == __version__
    assert loaded["command"] == "count"
    assert loaded["parameters"]["params"] == {"threshold": 0.5, "name": "x"}
    assert loaded["inputs"]["bed"]["size"] == bed.stat().st_size
    assert loaded["inputs"]["bed"]["sha256"] == hashlib.sha256(bed.read_bytes()).hexdigest()
    assert set(loaded["dependencies"]) == {"numpy", "pandas", "pysam", "scikit-learn", "scipy"}


def test_describe_file_without_checksum(tmp_path):
    path = tmp_path / "x.txt"
    path.write_text("abc")
    assert "sha256" not in describe_file(path)


def test_results_are_valid_json(tmp_path):
    record = build_record("call", [], results={"prior_df": math.inf, "members": 13})
    path = tmp_path / "provenance.json"
    write_record(record, path)
    loaded = json.loads(path.read_text(), parse_constant=_reject)
    assert loaded["results"] == {"prior_df": "inf", "members": 13}


def _reject(constant: str) -> None:
    raise AssertionError(f"not valid JSON: {constant}")
