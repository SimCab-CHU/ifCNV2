from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
from importlib import resources

import numpy as np
import pandas as pd
import pytest

from ifcnv import report
from ifcnv.report import SCRIPT, _finite, _number, render_report, write_report

DATA_TAG = '<script type="application/json" id="ifcnv-data">'


def embedded(page: str) -> dict:
    start = page.index(DATA_TAG) + len(DATA_TAG)
    return json.loads(page[start : page.index("</script>", start)])


def minimal(run: str = "run1", sample: str = "S1") -> dict:
    return {"meta": {"run": run}, "samples": {"name": [sample]}}


def test_numbers_are_rounded_and_missing_values_are_null():
    assert _number(1.23456, digits=2) == 1.23
    assert _number(12345.6, digits=0) == 12346
    assert isinstance(_number(12345.6, digits=0), int)
    assert _number(0.000123456, significant=3) == 0.000123
    assert _number(np.float32(0.5)) == 0.5
    assert _number(np.True_) is True
    for missing in (None, np.nan, np.inf, -np.inf, "text"):
        assert _number(missing) is None


def test_infinite_values_of_the_record_become_strings():
    record = {"prior_df": math.inf, "values": [-math.inf, math.nan, 1.5], "name": "x"}
    assert _finite(record) == {"prior_df": "inf", "values": ["-inf", "nan", 1.5], "name": "x"}


def test_names_cannot_close_the_script_element():
    sample = "</script><script>alert(1)</script>"
    run = "<b>run & co</b>"
    page = render_report(minimal(run=run, sample=sample))
    assert sample not in page
    assert "<b>run" not in page
    assert "<title>ifCNV report: &lt;b&gt;run &amp; co&lt;/b&gt;</title>" in page
    data = embedded(page)
    assert data["samples"]["name"] == [sample]
    assert data["meta"]["run"] == run


def test_placeholders_in_the_data_are_not_expanded():
    page = render_report(minimal(sample="{{SCRIPT}}"))
    script = resources.files("ifcnv").joinpath("assets", SCRIPT).read_text(encoding="utf-8")
    assert page.count(script) == 1
    assert embedded(page)["samples"]["name"] == ["{{SCRIPT}}"]
    assert not re.search(r"\{\{(TITLE|STYLE|DATA|SCRIPT)\}\}", page.replace("{{SCRIPT}}", "", 1))


def test_report_is_self_contained(tmp_path):
    path = tmp_path / "report.html"
    size = write_report(path, minimal())
    page = path.read_text(encoding="utf-8")
    assert size == path.stat().st_size
    assert page.startswith("<!DOCTYPE html>")
    assert "<link" not in page
    assert "@import" not in page
    assert not re.search(r"""\b(src|href)\s*=\s*["']?(https?:)?//""", page)
    assert not re.search(r"https?://", page)


def test_a_large_table_of_limits_of_detection_is_left_to_lod_tsv(monkeypatch):
    lod = pd.DataFrame(
        {
            "sample": ["A", "B", "A", "B", "B"],
            "status_del": ["negative", "low_power", "call", "negative", "negative"],
            "status_dup": ["low_power", "low_power", "call", "suggestive", "ambiguous"],
        }
    )
    monkeypatch.setattr(report, "MAX_LOD_ROWS", 4)
    data = report._lod_data(lod, pd.DataFrame(), {"A": 0, "B": 1})
    assert data["omitted"] == 5
    counts = data["counts"]
    assert counts["exons"] == [2, 3]
    assert counts["del"] == {
        "call": [1, 0],
        "suggestive": [0, 0],
        "low_power": [0, 1],
        "ambiguous": [0, 0],
        "negative": [1, 2],
    }
    assert counts["dup"]["low_power"] == [1, 1]
    assert counts["dup"]["ambiguous"] == [0, 1]
    json.dumps(data, allow_nan=False)


def test_missing_numbers_must_be_converted_before_rendering():
    data = minimal()
    data["value"] = math.nan
    with pytest.raises(ValueError, match="JSON compliant"):
        render_report(data)


@pytest.mark.skipif(shutil.which("node") is None, reason="Node.js is not installed")
def test_script_syntax(tmp_path):
    script = resources.files("ifcnv").joinpath("assets", SCRIPT).read_text(encoding="utf-8")
    path = tmp_path / "report.js"
    path.write_text(script, encoding="utf-8")
    command = ["node", "--check", str(path)]
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    assert done.returncode == 0, done.stderr
