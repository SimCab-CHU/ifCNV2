"""Fixtures shared by the tests."""

from __future__ import annotations

from pathlib import Path

import pytest
from bamfactory import TOY_BED, toy_reads, write_bam


@pytest.fixture
def toy_bed(tmp_path: Path) -> Path:
    path = tmp_path / "toy.bed"
    path.write_text(TOY_BED)
    return path


@pytest.fixture
def toy_bam(tmp_path: Path) -> Path:
    return write_bam(tmp_path / "S1.bam", toy_reads())
