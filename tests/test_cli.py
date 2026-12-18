from __future__ import annotations

import json
import subprocess
import sys

import pandas as pd
import pytest

from ifcnv import __version__
from ifcnv.cli import main


def test_version(capsys):
    with pytest.raises(SystemExit) as exc:
        main(["--version"])
    assert exc.value.code == 0
    assert __version__ in capsys.readouterr().out


def test_module_entry_point():
    result = subprocess.run(
        [sys.executable, "-m", "ifcnv", "--version"],
        capture_output=True,
        text=True,
        check=True,
    )
    assert __version__ in result.stdout


def test_command_is_required(capsys):
    with pytest.raises(SystemExit) as exc:
        main([])
    assert exc.value.code == 2
    assert "COMMAND" in capsys.readouterr().err


def test_count_command(tmp_path, toy_bed, toy_bam):
    output = tmp_path / "out"
    status = main(["count", "-i", str(toy_bam.parent), "-b", str(toy_bed), "-o", str(output), "-q"])
    assert status == 0
    counts = pd.read_csv(output / "counts.tsv", sep="\t")
    assert counts.columns.tolist() == ["chrom", "start", "end", "name", "S1"]
    assert counts["S1"].tolist() == [2, 2, 2, 1, 1]
    statistics = pd.read_csv(output / "count_stats.tsv", sep="\t", index_col="sample")
    assert statistics.loc["S1", "fragments"] == 6
    record = json.loads((output / "provenance_count.json").read_text())
    assert record["parameters"]["count"]["min_mapq"] == 20
    assert record["argv"][0] == "count"


def test_input_errors_are_reported_without_traceback(tmp_path, toy_bam, capsys):
    status = main(
        ["count", "-i", str(toy_bam), "-b", str(tmp_path / "missing.bed"), "-o", str(tmp_path)]
    )
    assert status == 1
    error = capsys.readouterr().err
    assert "cannot read" in error
    assert "Traceback" not in error
