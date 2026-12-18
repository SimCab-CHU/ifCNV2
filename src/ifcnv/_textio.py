"""Opening text files, compressed or not."""

from __future__ import annotations

import gzip
from pathlib import Path
from typing import TextIO


def open_text(path: Path) -> TextIO:
    """Open a text file for reading; a name ending in ``.gz`` is decompressed.

    gzip also reads BGZF, the blocked gzip of bgzip and tabix.
    """
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")
