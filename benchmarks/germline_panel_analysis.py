"""Supplementary analyses of the simulated germline panel (``germline_panel_simulation.py``).

Reads the run directories of a series and writes ``germline_panel_analysis.md``:

1. Units. For each change, the unit of ifCNV 2 (row of ``segments.tsv``) that holds its
   first target in its sample: how often it has exactly the bounds of the change (the
   segmentation cut the change out), how often the change is found (PASS) when it does and
   when it does not, and the median test of the unit (level, standard error, t and degrees
   of freedom of the recentred test). A change that is not cut out can still be found by
   the test of single targets, which ``segments.tsv`` does not hold.
2. Shared deletion. The standard deviation that ifCNV 2 gives the targets of the deletion
   shared by three samples (``noise_targets.tsv``), against that of the other targets of
   its gene, by the number of carriers in the PoN: a carrier in the PoN puts its change in
   the variance that the others are tested against.
3. Genes of few targets. In the samples without a change and without raised noise, the
   recentred test of whole autosomal genes (units that are a whole gene): median standard error and
   degrees of freedom by number of targets of the gene, and the |t| that Bonferroni then
   needs.

Usage:
    python benchmarks/germline_panel_analysis.py SERIES_DIR
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import germline_panel_simulation as gp  # noqa: E402
import tumour_panel_simulation as tp  # noqa: E402

SHARED = "SETX deletion of 2 exons, in 3 samples"
SIZE_BINS = ((1, 1), (2, 3), (4, 5), (6, 15), (16, 99))


def run_dirs(series: Path) -> list[Path]:
    return sorted(d for d in series.glob("run[0-9][0-9][0-9]") if (d / "ifcnv2").is_dir())


def target_names(directory: Path) -> list[str]:
    return pd.read_csv(directory / "targets.bed", sep="\t", header=None)[3].tolist()


def units_of_changes(series: Path, changes: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for directory in run_dirs(series):
        run = int(directory.name[3:])
        own = changes[changes["run"] == run]
        if own.empty:
            continue
        position = {name: i for i, name in enumerate(target_names(directory))}
        segments = pd.read_csv(directory / "ifcnv2" / "segments.tsv", sep="\t")
        first = segments["first_target"].map(position)
        last = segments["last_target"].map(position)
        for change in own.itertuples():
            hold = segments[
                (segments["sample"] == change.sample)
                & (first <= change.first)
                & (last >= change.first)
            ]
            if hold.empty:
                continue
            unit = hold.iloc[0]
            rows.append(
                {
                    "event": change.event,
                    "found": bool(change.found_pass),
                    "isolated": int(first[unit.name]) == change.first
                    and int(last[unit.name]) == change.last,
                    "targets": int(unit["targets"]),
                    "level": unit["log2_recentred"],
                    "se": unit["se_recentred"],
                    "t": unit["t_recentred"],
                    "df": unit["df_recentred"],
                }
            )
    return pd.DataFrame(rows)


def units_table(units: pd.DataFrame) -> str:
    rows = []
    for event in gp.EVENTS:
        own = units[units["event"] == event.name]
        if own.empty:
            continue
        cut, kept = own[own["isolated"]], own[~own["isolated"]]
        rows.append(
            {
                "Event": event.name,
                "Changes": len(own),
                "Cut out": tp.cell(own["isolated"]),
                "Found, cut out": tp.cell(cut["found"]) if len(cut) else "–",
                "Found, not cut out": tp.cell(kept["found"]) if len(kept) else "–",
                "Targets of the unit": f"{own['targets'].median():.0f}",
                "Level": f"{own['level'].median():+.2f}",
                "SE": f"{own['se'].median():.2f}",
                "t": f"{own['t'].median():+.2f}",
                "df": f"{own['df'].median():.1f}",
            }
        )
    return tp.markdown(pd.DataFrame(rows))


def shared_deletion(series: Path, changes: pd.DataFrame) -> str:
    shared = changes[changes["event"] == SHARED]
    rows = []
    for run, own in shared.groupby("run"):
        directory = series / f"run{run:03d}"
        names = target_names(directory)
        noise = pd.read_csv(directory / "ifcnv2" / "noise_targets.tsv", sep="\t")
        noise = noise.set_index("name")
        deleted = names[own["first"].iloc[0] : own["last"].iloc[0] + 1]
        gene = deleted[0].split("_")[0]
        others = [n for n in names if n.split("_")[0] == gene and n not in deleted]
        rows.append(
            {
                "carriers_in_pon": int(own["in_pon"].sum()),
                "sd_deleted": noise.loc[deleted, "sd"].mean(),
                "sd_others": noise.loc[others, "sd"].median(),
                "hypervariable": noise.loc[deleted, "hypervariable"].any(),
                "found": own["found_pass"].mean(),
                "found_any": own["found_any"].mean(),
            }
        )
    table = pd.DataFrame(rows)
    lines = []
    for n, own in table.groupby("carriers_in_pon"):
        lines.append(
            {
                "Carriers in the PoN": n,
                "Runs": len(own),
                "SD, deleted targets": f"{own['sd_deleted'].median():.3f}",
                "SD, other targets of the gene": f"{own['sd_others'].median():.3f}",
                "Hypervariable": tp.cell(own["hypervariable"]),
                "Found (PASS)": f"{100 * own['found'].mean():.0f} %",
                "Found (any flag)": f"{100 * own['found_any'].mean():.0f} %",
            }
        )
    lines.append(
        {
            "Carriers in the PoN": "all",
            "Runs": len(table),
            "SD, deleted targets": f"{table['sd_deleted'].median():.3f}",
            "SD, other targets of the gene": f"{table['sd_others'].median():.3f}",
            "Hypervariable": tp.cell(table["hypervariable"]),
            "Found (PASS)": f"{100 * table['found'].mean():.0f} %",
            "Found (any flag)": f"{100 * table['found_any'].mean():.0f} %",
        }
    )
    return tp.markdown(pd.DataFrame(lines))


def small_genes(series: Path, false: pd.DataFrame, alpha: float) -> str:
    quiet = false[(false["tool"] == "ifCNV 2") & ~false["carrier"] & (false["k"] < 2)]
    quiet = set(zip(quiet["run"], quiet["sample"], strict=True))
    rows = []
    for directory in run_dirs(series):
        run = int(directory.name[3:])
        names = target_names(directory)
        size = pd.Series([n.split("_")[0] for n in names]).value_counts()
        segments = pd.read_csv(directory / "ifcnv2" / "segments.tsv", sep="\t")
        kept = segments["sample"].isin([s for r, s in quiet if r == run])
        segments = segments[kept & (segments["chrom"] != "chrX")]
        units = segments.groupby("sample").size()
        whole = segments[segments["targets"] == segments["gene"].map(size)]
        for unit in whole.itertuples():
            rows.append(
                {
                    "targets": int(unit.targets),
                    "se": unit.se_recentred,
                    "df": unit.df_recentred,
                    "units": int(units[unit.sample]),
                }
            )
    table = pd.DataFrame(rows)
    parts = 3  # the panel covers no chromosome arm: breakpoints, units, single targets
    lines = []
    for low, high in SIZE_BINS:
        own = table[(table["targets"] >= low) & (table["targets"] <= high)]
        if own.empty:
            continue
        df = own["df"].median()
        level = alpha / parts / own["units"].median()
        needed = stats.t.isf(level / 2, df)
        lines.append(
            {
                "Targets of the gene": f"{low}" if low == high else f"{low}-{high}",
                "Gene tests": len(own),
                "SE, median": f"{own['se'].median():.3f}",
                "df, median": f"{df:.1f}",
                "df, 10th percentile": f"{own['df'].quantile(0.1):.1f}",
                "\\|t\\| needed at the median df": f"{needed:.1f}",
                "\\|z\\| needed, known variances": f"{stats.norm.isf(level / 2):.1f}",
                "Shift of a loss of one copy / SE": f"{1 / own['se'].median():.1f}",
            }
        )
    return tp.markdown(pd.DataFrame(lines))


def pon_sizes(series: Path) -> str:
    sizes = pd.Series(
        [
            int(pd.read_csv(d / "ifcnv2" / "pon.tsv", sep="\t")["in_pon"].sum())
            for d in run_dirs(series)
        ]
    )
    return f"PoN members per run: median {sizes.median():.0f} ({sizes.min()}-{sizes.max()})."


def analyse(series: Path, alpha: float) -> str:
    changes = pd.read_csv(series / "changes.tsv", sep="\t")
    changes = changes[changes["tool"] == "ifCNV 2"]
    false = pd.read_csv(series / "false_calls.tsv", sep="\t")
    units = units_of_changes(series, changes)
    lines = [
        "# Simulated germline panel: supplementary analyses",
        "",
        f"`{series.name}`: {len(run_dirs(series))} runs. See the docstring of "
        "`germline_panel_analysis.py`.",
        "",
        "## 1. The units that hold the changes",
        "",
        "Unit of ifCNV 2 that holds the first target of each change, in its sample. Cut out: "
        "the unit has exactly the bounds of the change. Found: PASS calls (any unit, or "
        "single targets). Level, SE, t, df: medians of the recentred test of the unit.",
        "",
        units_table(units),
        "",
        "## 2. The deletion shared by three samples",
        "",
        "SD that ifCNV 2 gives the deleted targets (mean of the two) and the other targets "
        "of the gene (median), median over runs, by number of the three carriers in the PoN; "
        "hypervariable: share of the runs in which a deleted target is flagged "
        "`hypervariable`; found: share of the carriers.",
        "",
        shared_deletion(series, changes),
        "",
        "## 3. Tests of genes of few targets",
        "",
        f"Whole autosomal genes in the samples without a change and without raised noise. "
        f"|t| needed: "
        f"Bonferroni over the units of the sample (median) at alpha/3, alpha = {alpha:g}, "
        "two-sided, at the median degrees of freedom.",
        "",
        small_genes(series, false, alpha),
        "",
        pon_sizes(series),
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("series", type=Path)
    parser.add_argument("--alpha", type=float, default=0.05)
    args = parser.parse_args(argv)
    text = analyse(args.series, args.alpha)
    (args.series / "germline_panel_analysis.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
