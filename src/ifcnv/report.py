"""Self-contained HTML report of one run of ``ifcnv call``.

One file, with no external resource: the data of the run are embedded in the
page as JSON, and the page draws its charts itself (HTML canvas). It opens
offline, from a disk or an attachment, and shows what the TSV files hold:

- a summary of the run and the table of calls, with their filters;
- the profile of each sample: log2 ratios of its targets against its baseline,
  its segments and its calls;
- the targets of a call (or of a gene) in every sample of the run;
- the limits of detection of the exons of each sample (germline profile);
- quality control: samples and targets left out, panel of normals, noise;
- provenance: version, command line, inputs and settings.

The rationale is in ``docs/design.md``, section 11.
"""

from __future__ import annotations

import html
import json
import logging
import math
import re
from collections.abc import Mapping, Sequence
from importlib import resources
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from ifcnv.call import FILTER_FLAGS, CallResult
from ifcnv.config import TargetConfig
from ifcnv.noise import NoiseModel
from ifcnv.pon import PonResult
from ifcnv.qc import QCResult
from ifcnv.segment import SegmentResult
from ifcnv.targets import exon_of

log = logging.getLogger(__name__)

#: Files of the page, in the ``assets`` folder of the package.
TEMPLATE = "report.html"
STYLE = "report.css"
SCRIPT = "report.js"

#: Decimals kept in the embedded matrices: log2 ratios and z-scores.
RATIO_DECIMALS = 3
Z_DECIMALS = 1

#: Most rows of the table of limits of detection that the page embeds (about
#: 12 MB). Past it, the page gives the number of exons of each sample in each
#: status, and the rows are in ``lod.tsv`` only.
MAX_LOD_ROWS = 100_000

#: Statuses of an exon in the table of limits of detection (``ifcnv.lod``).
LOD_STATUSES = ("call", "suggestive", "low_power", "ambiguous", "negative")

_PLACEHOLDER = re.compile(r"\{\{(TITLE|STYLE|DATA|SCRIPT)\}\}")


def _asset(name: str) -> str:
    return resources.files("ifcnv").joinpath("assets", name).read_text(encoding="utf-8")


def _number(value: Any, digits: int | None = None, significant: int | None = None) -> Any:
    """A JSON number, or None for a missing or infinite value."""
    if value is None or isinstance(value, bool | np.bool_):
        return None if value is None else bool(value)
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(number):
        return None
    if significant is not None:
        return float(f"{number:.{significant}g}")
    if digits is not None:
        number = round(number, digits)
        return int(number) if digits == 0 else number
    return number


def _numbers(values: Sequence[Any] | np.ndarray | pd.Series, **rounding: int) -> list[Any]:
    return [_number(value, **rounding) for value in np.asarray(values, dtype=object)]


def _texts(values: Sequence[Any] | np.ndarray | pd.Series) -> list[str]:
    """Strings, with "" for missing values."""
    out = []
    for value in np.asarray(values, dtype=object):
        if value is None or (isinstance(value, float) and math.isnan(value)):
            out.append("")
        else:
            out.append(str(value))
    return out


def _matrix(frame: pd.DataFrame, decimals: int) -> list[list[float | None]]:
    """One list per column (sample), values rounded, None where missing."""
    values = np.round(frame.to_numpy(dtype=float), decimals)
    rows = []
    for column in values.T:
        rows.append([None if not math.isfinite(v) else v for v in column.tolist()])
    return rows


def _finite(value: Any) -> Any:
    """A JSON-ready copy of ``value``: infinite and missing floats become the
    strings ``inf``, ``-inf`` and ``nan``, which strict JSON has no number for."""
    if isinstance(value, dict):
        return {key: _finite(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_finite(item) for item in value]
    if isinstance(value, float) and not math.isfinite(value):
        return "nan" if math.isnan(value) else ("inf" if value > 0 else "-inf")
    return value


def _flags(text: Any) -> list[str]:
    if text is None or (isinstance(text, float) and math.isnan(text)):
        return []
    return [flag for flag in str(text).split(",") if flag]


def report_data(
    *,
    targets: pd.DataFrame,
    qc: QCResult,
    pon: PonResult,
    noise: NoiseModel,
    segmentation: SegmentResult,
    result: CallResult,
    record: Mapping[str, Any],
    target_config: TargetConfig,
    run_name: str,
    lod: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Everything the page shows, as JSON-ready lists (columns, not rows).

    Args:
        targets: The targets analysed (those that passed quality control), in
            the order of the rows of ``pon.log2_ratio``.
        qc: Status of every target and sample of the count matrix.
        pon: Panel of normals and log2 ratios.
        noise: Noise model (z-scores, noise factors, hypervariable targets).
        segmentation: Segments, with their positions in ``targets``.
        result: Calls, with their positions in ``targets``, and the tests of
            the segments and samples.
        record: The provenance record of the run.
        target_config: How target names give genes and exons.
        run_name: Name of the run shown in the title.
        lod: Limits of detection of the exons (``ifcnv.lod``), if computed.
    """
    ratio = pon.log2_ratio
    samples = list(ratio.columns)
    position = {sample: k for k, sample in enumerate(samples)}
    names = targets["name"].astype(str).tolist()

    hypervariable = np.zeros(len(targets), dtype=bool)
    flagged = noise.targets.loc[noise.targets["hypervariable"].astype(bool), "target"]
    hypervariable[flagged.to_numpy(dtype=np.intp)] = True

    called = result.samples.reindex(samples)
    pon_table = pon.samples.reindex(samples)
    breakpoints = segmentation.samples.reindex(samples)["breakpoints"]
    features = [
        column
        for column in pon_table.columns
        if column not in ("anomaly_score", "in_pon", "x_group")
        and pd.api.types.is_numeric_dtype(pon_table[column])
    ]

    segment_table = result.segments
    segment_bounds = np.asarray(segmentation.bounds, dtype=np.intp).reshape(-1, 2)
    calls = result.calls
    call_bounds = np.asarray(result.bounds, dtype=np.intp).reshape(-1, 2)
    filters = [[flag for flag in _flags(text) if flag in FILTER_FLAGS] for text in calls["flags"]]

    qc_samples = qc.samples
    qc_targets = qc.targets
    left_out = qc_targets[qc_targets["status"] != "pass"]

    return {
        "meta": {
            "run": run_name,
            "version": record.get("version"),
            "created": record.get("created"),
            "argv": list(record.get("argv", [])),
            "profile": record.get("parameters", {}).get("call", {}).get("profile"),
            "alpha": record.get("parameters", {}).get("call", {}).get("alpha"),
            "lod_level": record.get("parameters", {}).get("call", {}).get("lod_level"),
            "thresholds": record.get("parameters", {}).get("call", {}).get("thresholds"),
            "filters": list(FILTER_FLAGS),
            "targets_total": len(qc_targets),
            "samples_total": len(qc_samples),
        },
        "targets": {
            "chrom": _texts(targets["chrom"]),
            "start": _numbers(targets["start"], digits=0),
            "end": _numbers(targets["end"], digits=0),
            "name": names,
            "gene": _texts(targets["region"]),
            "exon": [exon_of(name, target_config) for name in names],
            "hypervariable": hypervariable.tolist(),
        },
        "samples": {
            "name": samples,
            "in_pon": [bool(v) for v in pon_table["in_pon"]],
            "anomaly_score": _numbers(pon_table["anomaly_score"], digits=3),
            "noise_factor": _numbers(called["noise_factor"], digits=3),
            "baseline": _numbers(called["baseline"], digits=4),
            "baseline_se": _numbers(called["baseline_se"], digits=4),
            "purity": _numbers(called["purity"], digits=3),
            "breakpoints": _numbers(breakpoints, digits=0),
            "calls": _numbers(called["calls"], digits=0),
            "flags": [_flags(text) for text in called["flags"]],
            "features": {column: _numbers(pon_table[column], digits=4) for column in features},
        },
        "ratio": _matrix(ratio, RATIO_DECIMALS),
        "z": _matrix(noise.z.reindex(columns=samples), Z_DECIMALS),
        "segments": {
            "sample": [position[s] for s in segment_table["sample"]],
            "first": segment_bounds[:, 0].tolist(),
            "last": segment_bounds[:, 1].tolist(),
            "level": _numbers(segment_table["log2_recentred"], digits=4),
            "se": _numbers(segment_table["se_recentred"], digits=4),
            "p": _numbers(segment_table["p_adjusted"], significant=3),
            "significant": [bool(v) for v in segment_table["significant"]],
        },
        "calls": {
            "sample": [position[s] for s in calls["sample"]],
            "first": call_bounds[:, 0].tolist(),
            "last": call_bounds[:, 1].tolist(),
            "chrom": _texts(calls["chrom"]),
            "start": _numbers(calls["start"], digits=0),
            "end": _numbers(calls["end"], digits=0),
            "targets": _numbers(calls["targets"], digits=0),
            "genes": _texts(calls["genes"]),
            "arm": _texts(calls["arm"]),
            "exons": _texts(calls["exons"]),
            "annotation": _texts(calls["annotation"]),
            "source": _texts(calls["source"]),
            "log2": _numbers(calls["log2_ratio"], digits=4),
            "se": _numbers(calls["se"], digits=4),
            "t": _numbers(calls["t"], digits=2),
            "df": _numbers(calls["df"], significant=3),
            "p": _numbers(calls["p_adjusted"], significant=3),
            "type": _texts(calls["type"]),
            "copy_number": _numbers(calls["copy_number"], digits=2),
            "copy_number_low": _numbers(calls["copy_number_low"], digits=2),
            "copy_number_high": _numbers(calls["copy_number_high"], digits=2),
            "cn": _numbers(calls["cn"], digits=0),
            "class": _texts(calls["class"]),
            "flags": [_flags(text) for text in calls["flags"]],
            "filter": filters,
        },
        "qc": {
            "samples": {
                "name": [str(s) for s in qc_samples.index],
                "status": _texts(qc_samples["status"]),
                "median_count": _numbers(qc_samples["median_count"], digits=1),
                "total_count": _numbers(qc_samples["total_count"], digits=0),
            },
            "targets_left_out": {
                "name": _texts(left_out["name"]),
                "chrom": _texts(left_out["chrom"]),
                "start": _numbers(left_out["start"], digits=0),
                "end": _numbers(left_out["end"], digits=0),
                "status": _texts(left_out["status"]),
                "median_count": _numbers(left_out["median_count"], digits=1),
            },
        },
        "lod": None if lod is None else _lod_data(lod, targets, position),
        "record": _finite(json.loads(json.dumps(record, default=str))),
    }


def _lod_data(
    lod: pd.DataFrame, targets: pd.DataFrame, position: Mapping[str, int]
) -> dict[str, Any]:
    """Columns of the table of limits of detection, with the position of the
    first target of each exon in the target table; past ``MAX_LOD_ROWS``
    rows, the number of rows and the counts of each sample by status."""
    if len(lod) > MAX_LOD_ROWS:
        return {"omitted": len(lod), "counts": _lod_counts(lod, position)}
    keys = zip(
        targets["chrom"].astype(str), targets["start"], targets["name"].astype(str), strict=True
    )
    row_of = {key: row for row, key in reversed(list(enumerate(keys)))}
    first = [
        row_of[(str(c), s, str(n))]
        for c, s, n in zip(lod["chrom"], lod["start"], lod["first_target"], strict=True)
    ]
    return {
        "sample": [position[s] for s in lod["sample"]],
        "first": first,
        "gene": _texts(lod["gene"]),
        "exon": _texts(lod["exon"]),
        "targets": _numbers(lod["targets"], digits=0),
        "call": _texts(lod["call"]),
        "power_del": _numbers(lod["power_del"], digits=3),
        "power_dup": _numbers(lod["power_dup"], digits=3),
        "lod_del": _numbers(lod["lod_del"], digits=2),
        "lod_dup": _numbers(lod["lod_dup"], digits=2),
        "limit_del": _texts(lod["limit_del"]),
        "limit_dup": _texts(lod["limit_dup"]),
        "log2": _numbers(lod["log2_ratio"], digits=3),
        "se": _numbers(lod["se"], digits=3),
        "lr_del": _numbers(lod["log10_lr_del"], digits=2),
        "lr_dup": _numbers(lod["log10_lr_dup"], digits=2),
        "status_del": _texts(lod["status_del"]),
        "status_dup": _texts(lod["status_dup"]),
        "flags": [_flags(text) for text in lod["flags"]],
    }


def _lod_counts(lod: pd.DataFrame, position: Mapping[str, int]) -> dict[str, Any]:
    """Exons of each sample (by position) and their number in each status,
    for deletions and duplications."""
    index = np.array([position[s] for s in lod["sample"]], dtype=np.intp)
    n = len(position)
    counts: dict[str, Any] = {"exons": np.bincount(index, minlength=n).tolist()}
    for kind in ("del", "dup"):
        status = lod[f"status_{kind}"].astype(str).to_numpy()
        counts[kind] = {
            name: np.bincount(index[status == name], minlength=n).tolist() for name in LOD_STATUSES
        }
    return counts


def render_report(data: Mapping[str, Any]) -> str:
    """The HTML page, with ``data`` embedded as JSON.

    The JSON is written with ``<``, ``>`` and ``&`` escaped, so that no text of
    the run (a sample or target name) can close the script element that holds
    it.
    """
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False)
    payload = payload.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    title = f"ifCNV report: {data['meta']['run']}"
    parts = {
        "TITLE": html.escape(title),
        "STYLE": _asset(STYLE),
        "DATA": payload,
        "SCRIPT": _asset(SCRIPT),
    }
    return _PLACEHOLDER.sub(lambda match: parts[match.group(1)], _asset(TEMPLATE))


def write_report(path: str | Path, data: Mapping[str, Any]) -> int:
    """Write the report; return its size in bytes."""
    text = render_report(data)
    path = Path(path)
    path.write_text(text, encoding="utf-8")
    size = path.stat().st_size
    log.info("Wrote %s (%.1f MB)", path, size / 1e6)
    return size
