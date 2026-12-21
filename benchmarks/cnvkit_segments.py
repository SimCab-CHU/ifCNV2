"""The segments CNVkit gives to the simulated changes.

For each true change of a series on which ``cnvkit_tumour_panel.py`` or
``cnvkit_germline_panel.py`` was run, takes the segment of the CNVkit calls (``.call.cns``
of ``batch``) that covers most of the targets of the change, in its sample, and reports how
many targets that segment spans (a target that ``fix`` dropped counts when the segment
spans it), whether it has the exact bounds of the change, whether it is called (copy
number other than 2), its level, and, among the called segments that cover half of the
change, how many extend beyond it. Also reports the bins that CBS segments on each
chromosome: CNVkit segments chromosome arms, which it infers only for chromosomes of more
than 101 bins (``by_arm`` of ``skgenome``), so that each chromosome of a small panel is
segmented whole. Changes on chromosome X are left out.

Last, counts the false calls of CNVkit at its defaults (``.call.cns``, without ``bintest``)
on the autosomes, by chromosome: called segments that cover no true change of their
direction in their sample, and the share of them that hold every bin of their chromosome
(every target that ``fix`` kept).

Usage:
    python benchmarks/cnvkit_segments.py SERIES_DIR

Writes ``cnvkit_segments.md`` in SERIES_DIR.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def load_targets(directory: Path) -> pd.DataFrame:
    return pd.read_csv(
        directory / "targets.bed", sep="\t", header=None, usecols=[0, 1, 2, 3],
        names=["chrom", "start", "end", "name"],
    )  # fmt: skip


def segments_of(directory: Path) -> pd.DataFrame:
    targets = load_targets(directory)
    truth = pd.read_csv(directory / "truth.tsv", sep="\t")
    rows = []
    for change in truth.itertuples():
        changed = targets.iloc[change.first : change.last + 1]
        chrom = changed["chrom"].iloc[0]
        if chrom in ("chrX", "X"):
            continue
        calls = pd.read_csv(directory / "cnvkit" / f"{change.sample}.call.cns", sep="\t")
        calls = calls[calls["chromosome"] == chrom]
        best, cover = None, 0
        for segment in calls.itertuples():
            inside = int(
                ((changed["start"] >= segment.start) & (changed["end"] <= segment.end)).sum()
            )
            if inside > cover:
                best, cover = segment, inside
        if best is None:
            continue
        spanned = targets[
            (targets["chrom"] == chrom)
            & (targets["start"] >= best.start)
            & (targets["end"] <= best.end)
        ]
        rows.append(
            {
                "run": directory.name,
                "event": change.event,
                "changed": len(changed),
                "covered": cover,
                "spanned": len(spanned),
                "exact": len(spanned) == len(changed) and cover == len(changed),
                "called": int(best.cn) != 2,
                "log2": float(best.log2),
                "p_ttest": float(best.p_ttest),
                "probes": int(best.probes),
            }
        )
    return pd.DataFrame(rows)


def false_segments(directory: Path) -> pd.DataFrame:
    """Called segments of ``.call.cns`` on the autosomes that cover no true change of their
    direction in their sample."""
    targets = load_targets(directory)
    truth = pd.read_csv(directory / "truth.tsv", sep="\t")
    rows = []
    for path in sorted((directory / "cnvkit").glob("*.call.cns")):
        sample = path.name.split(".")[0]
        own = truth[truth["sample"] == sample]
        bins = (
            pd.read_csv(directory / "cnvkit" / f"{sample}.cnr", sep="\t", usecols=["chromosome"])
            .groupby("chromosome")
            .size()
        )
        for segment in pd.read_csv(path, sep="\t").itertuples():
            if segment.chromosome in ("chrX", "X", "chrY", "Y") or int(segment.cn) == 2:
                continue
            inside = np.flatnonzero(
                (targets["chrom"] == segment.chromosome).to_numpy()
                & (targets["end"].to_numpy() > segment.start)
                & (targets["start"].to_numpy() < segment.end)
            )
            if not len(inside):
                continue
            first, last = int(inside[0]), int(inside[-1])
            direction = "gain" if int(segment.cn) > 2 else "loss"
            hit = (
                (own["direction"] == direction) & (own["first"] <= last) & (own["last"] >= first)
            ).any()
            if not hit:
                rows.append(
                    {
                        "chrom": segment.chromosome,
                        "spanned": last - first + 1,
                        "whole": int(segment.probes) == bins[segment.chromosome],
                        "direction": direction,
                    }
                )
    return pd.DataFrame(rows, columns=["chrom", "spanned", "whole", "direction"])


def bins_by_chromosome(directory: Path) -> pd.DataFrame:
    targets = load_targets(directory)
    sample = sorted((directory / "cnvkit").glob("*.cnr"))[0]
    bins = pd.read_csv(sample, sep="\t", usecols=["chromosome"])
    table = pd.DataFrame(
        {
            "targets": targets.groupby("chrom").size(),
            "bins": bins.groupby("chromosome").size(),
        }
    ).fillna(0)
    return table.astype(int).loc[targets["chrom"].unique()]


def report(
    series: Path,
    table: pd.DataFrame,
    bins: pd.DataFrame,
    runs: int,
    false: pd.DataFrame,
    samples: int,
) -> str:
    lines = [
        "# The segments CNVkit gives to the simulated changes",
        "",
        f"{runs} runs of `{series.name}`. For each change, the CNVkit segment (`.call.cns`) "
        "that covers most of its targets, in its sample (see the docstring of "
        "`cnvkit_segments.py`). Beyond: share of the called segments that cover half of the "
        "change or more and span more targets than it.",
        "",
        "| Event | Targets | Changes | Targets of the segment, median (range) | "
        "Exact bounds | Called | Level, median | Called, covering half: n | Beyond |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for event, rows in table.groupby("event", sort=False):
        finding = rows[rows["called"] & (rows["covered"] >= rows["changed"] / 2)]
        beyond = (finding["spanned"] > finding["changed"]).mean() if len(finding) else np.nan
        lines.append(
            f"| {event} | {rows['changed'].iloc[0]} | {len(rows)} | "
            f"{rows['spanned'].median():.0f} ({rows['spanned'].min()}-{rows['spanned'].max()}) | "
            f"{rows['exact'].mean():.0%} | {rows['called'].mean():.0%} | "
            f"{rows['log2'].median():+.2f} | {len(finding)} | "
            + ("–" if np.isnan(beyond) else f"{beyond:.0%}")
            + " |"
        )
    lines += [
        "",
        "## Bins of each chromosome",
        "",
        "Targets of the panel and bins that CBS segments after `fix` (first sample of the "
        "first run); with 101 bins or fewer, a chromosome is segmented whole.",
        "",
        "| Chromosome | Targets | Bins |",
        "|---|---|---|",
    ]
    lines += [f"| {chrom} | {row.targets} | {row.bins} |" for chrom, row in bins.iterrows()]
    lines += [
        "",
        "## False calls on the autosomes",
        "",
        "Called segments of `.call.cns` (CNVkit at its defaults, without `bintest`) that cover "
        "no true change of their direction in their sample, per sample, by chromosome. Whole: "
        "share of them that hold every bin of their chromosome.",
        "",
        "| Chromosome | Targets | False calls per sample | Whole |",
        "|---|---|---|---|",
    ]
    autosomes = bins.drop(index=[c for c in ("chrX", "X", "chrY", "Y") if c in bins.index])
    for chrom, row in autosomes.iterrows():
        rows = false[false["chrom"] == chrom]
        whole = f"{rows['whole'].mean():.0%}" if len(rows) else "–"
        lines.append(f"| {chrom} | {row.targets} | {len(rows) / samples:.3f} | {whole} |")
    whole = f"{false['whole'].mean():.0%}" if len(false) else "–"
    lines += [
        f"| all | {autosomes['targets'].sum()} | {len(false) / samples:.3f} | {whole} |",
        "",
        f"Gains: {(false['direction'] == 'gain').sum()}; losses: "
        f"{(false['direction'] == 'loss').sum()}; over {samples} samples.",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("series", type=Path, help="series directory with CNVkit outputs")
    args = parser.parse_args(argv)
    directories = [
        d for d in sorted(args.series.glob("run[0-9][0-9][0-9]")) if (d / "cnvkit").is_dir()
    ]
    if not directories:
        parser.error(f"{args.series}: no run directories with CNVkit outputs")
    table = pd.concat([segments_of(d) for d in directories], ignore_index=True)
    false = pd.concat([false_segments(d) for d in directories], ignore_index=True)
    samples = sum(len(list((d / "cnvkit").glob("*.call.cns"))) for d in directories)
    text = report(
        args.series,
        table,
        bins_by_chromosome(directories[0]),
        len(directories),
        false,
        samples,
    )
    (args.series / "cnvkit_segments.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
