"""Limits of detection at the exons of the simulated changes of the germline panel.

For each true change of a series of ``germline_panel_simulation.py``, reads in ``lod.tsv``
the probability of a call that ifCNV 2 gives at the exons of the change, in the sample that
carries it: that of a deletion for a loss, of a duplication for a gain. This probability is
that of a change of one copy of the exon alone, computed on the run that holds the change.
Reports, by kind of change, the median over its exons, its median and quartiles over the
runs, the median of its largest value, the share of changes whose exons all reach 0.95,
and the share of changes found by a ``PASS`` call of ifCNV 2.

Usage:
    python benchmarks/lod_at_changes.py SERIES_DIR

Writes ``lod_at_changes.md`` in SERIES_DIR.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def per_change(series: Path) -> tuple[pd.DataFrame, list[str]]:
    changes = pd.read_csv(series / "changes.tsv", sep="\t")
    changes = changes[changes["tool"] == "ifCNV 2"]
    lod = pd.read_csv(
        series / "lod.tsv", sep="\t",
        usecols=["run", "sample", "first_target", "power_del", "power_dup"],
    )  # fmt: skip
    rows = []
    for run, sub in changes.groupby("run"):
        names = pd.read_csv(
            series / f"run{run:03d}" / "targets.bed", sep="\t", header=None, usecols=[3]
        )[3]
        table = lod[lod["run"] == run].set_index(["sample", "first_target"])
        for change in sub.itertuples():
            column = "power_del" if change.direction == "loss" else "power_dup"
            keys = [(change.sample, n) for n in names.iloc[change.first : change.last + 1]]
            power = pd.Series([table.loc[k, column] for k in keys if k in table.index])
            if power.empty:
                continue
            rows.append(
                {
                    "event": change.event,
                    "exons": len(power),
                    "median": power.median(),
                    "largest": power.max(),
                    "all_095": bool((power >= 0.95).all()),
                    "found": bool(change.found_pass),
                }
            )
    return pd.DataFrame(rows), list(dict.fromkeys(changes["event"]))


def report(series: Path) -> str:
    rows, order = per_change(series)
    lines = [
        "# Limits of detection at the simulated changes",
        "",
        f"`{series.name}`. For each change, the probability of a call that `lod.tsv` gives at "
        "its exons in its carrier (deletion for a loss, duplication for a gain), for a change "
        "of one copy of the exon alone (see the docstring of `lod_at_changes.py`).",
        "",
        "| Event | Changes | Exons | LoD, median (quartiles) | Largest, median | "
        "All exons ≥ 0.95 | Found |",
        "|---|---|---|---|---|---|---|",
    ]
    for event in order:
        sub = rows[rows["event"] == event]
        if sub.empty:
            continue
        m = sub["median"]
        lines.append(
            f"| {event} | {len(sub)} | {sub['exons'].median():.0f} | {m.median():.2f} "
            f"({m.quantile(0.25):.2f}-{m.quantile(0.75):.2f}) | {sub['largest'].median():.2f} "
            f"| {sub['all_095'].mean():.0%} | {sub['found'].mean():.0%} |"
        )
    lines += ["", "## Found, by the largest LoD of the change", ""]
    lines += ["| Largest LoD | Changes | Found |", "|---|---|---|"]
    bins = pd.cut(rows["largest"], [0, 0.2, 0.5, 0.8, 0.95, 1.0001], right=False)
    for interval, sub in rows.groupby(bins, observed=True):
        upper = min(interval.right, 1.0)
        lines.append(
            f"| {interval.left:.2f}-{upper:.2f} | {len(sub)} | {sub['found'].mean():.0%} |"
        )
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("series", type=Path, help="output directory of the germline benchmark")
    args = parser.parse_args()
    (args.series / "lod_at_changes.md").write_text(report(args.series))


if __name__ == "__main__":
    main()
