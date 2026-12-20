"""Supplementary analyses of the simulated tumour panel.

Reads the output directory of ``tumour_panel_simulation.py`` (one series) and writes, in
markdown, what its report does not show:

1. what became of each event (found, filtered, missed), by whether its sample has a raised
   noise, and how often its carrier is in the PoN;
2. the detection of each event in samples without raised noise, by purity;
3. focal changes and the segmentation: the deletions of CDKN2A missed above a purity of
   0.54, and the segment that holds the amplification of MET (the segment of the sample that
   covers the most targets of MET);
4. what tests of gene levels (``genes.tsv``, Bonferroni over the genes) would add;
5. the false ``PASS`` calls: source, size, class, level, purity, noise factor, PoN status,
   and the interval of copy number of the calls classed ``deep_deletion``;
6. where the false segments of 15 targets or more come from: each run is simulated again
   from its seed, and the level of these segments is compared with the hidden parts of the
   simulation (gene offsets and noise, GC bias);
7. the calls behind the ``recurrent`` flags of the EGFR amplifications;
8. with ``--no-gc DIR``, the same runs made without GC correction (``tumour_panel_simulation.py
   --no-fasta``, same seed): changes found with and without the correction, and the share of
   the expected shift of each change that its targets keep in the carrier.

The analyses use the calls made with the exact purity, except where a table says
otherwise; the segmentation does not depend on the purity.

Usage:
    python benchmarks/tumour_panel_analysis.py OUTPUT_DIR [--seed 1] [--noise-scale 1]
        [--alpha 0.05] [--no-gc NO_GC_DIR]

``--seed`` and ``--noise-scale`` must be those of the series. The text is written to
``OUTPUT_DIR/tumour_panel_analysis.md`` and printed.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tumour_panel_simulation as tp  # noqa: E402

CONDITION = "exact"
DIRECTORIES = {"no purity": "no_purity", "pathologist": "pathologist", "exact": "exact"}
BIN_LABELS = ["0.20-0.37", "0.37-0.54", "0.54-0.70"]
NOISY_K = 2.0
LARGE = 15
EVENT_NAMES = [e.name for e in tp.EVENTS]


def percent(value: float) -> str:
    return "–" if not np.isfinite(value) else f"{100 * value:.0f} %"


def runs_of(out: Path) -> list[tuple[int, Path]]:
    return [(int(d.name[3:]), d) for d in sorted(out.glob("run*")) if d.is_dir()]


def read_calls(directory: Path) -> pd.DataFrame:
    return pd.read_csv(directory / "calls.tsv", sep="\t", keep_default_na=False)


def load_changes(out: Path) -> pd.DataFrame:
    changes = pd.read_csv(out / "changes.tsv", sep="\t")
    changes["flags"] = changes["flags"].fillna("")
    changes["in_pon"] = changes["in_pon"].astype(str) == "True"
    changes["noisy"] = changes["k"] >= NOISY_K
    changes["purity bin"] = pd.cut(
        changes["purity"], tp.BINS, labels=BIN_LABELS, include_lowest=True
    )
    return changes


# --- 1, 2: outcome of the events --------------------------------------------------------


def outcomes(changes: pd.DataFrame) -> str:
    ex = changes[changes["condition"] == CONDITION]
    rows = []
    for event in EVENT_NAMES:
        sub = ex[ex["event"] == event]
        row: dict[str, object] = {"Event": event}
        for label, part in (("other", sub[~sub["noisy"]]), ("noisy", sub[sub["noisy"]])):
            found = int(part["found_pass"].sum())
            filtered = int((part["found_any"] & ~part["found_pass"]).sum())
            row[f"{label}: n"] = len(part)
            row[f"{label}: found"] = found
            row[f"{label}: filtered"] = filtered
            row[f"{label}: missed"] = len(part) - found - filtered
        row["carrier in the PoN"] = percent(sub["in_pon"].mean())
        rows.append(row)
    return tp.markdown(pd.DataFrame(rows))


def by_purity(changes: pd.DataFrame, condition: str) -> str:
    sub = changes[(changes["condition"] == condition) & ~changes["noisy"]]
    rows = []
    for event in EVENT_NAMES:
        part = sub[sub["event"] == event]
        row: dict[str, object] = {"Event": event}
        for label in BIN_LABELS:
            cell = part[part["purity bin"] == label]["found_pass"]
            row[label] = f"{percent(cell.mean() if len(cell) else np.nan)} ({len(cell)})"
        rows.append(row)
    return tp.markdown(pd.DataFrame(rows))


# --- 3: focal changes and the segmentation ----------------------------------------------


def cdkn2a_misses(out: Path, changes: pd.DataFrame, panel: pd.DataFrame) -> str:
    ex = changes[(changes["condition"] == CONDITION) & ~changes["noisy"]]
    high = ex[(ex["event"] == "CDKN2A homozygous deletion") & (ex["purity"] > 0.54)]
    missed = high[~high["found_pass"]]
    names = panel["name"].to_numpy()
    rows_cdkn2a = np.flatnonzero(panel["gene"].to_numpy() == "CDKN2A")
    rows = []
    for record in missed.to_dict("records"):
        directory = out / f"run{record['run']:03d}" / CONDITION
        sample = record["sample"]
        log2 = pd.read_csv(directory / "log2_ratio.tsv", sep="\t").set_index("name")[sample]
        levels = log2.loc[names[rows_cdkn2a]]
        genes = pd.read_csv(directory / "genes.tsv", sep="\t", keep_default_na=False)
        gene = genes[(genes["sample"] == sample) & (genes["gene"] == "CDKN2A")].iloc[0]
        segments = pd.read_csv(directory / "segments.tsv", sep="\t")
        chr9 = segments[(segments["sample"] == sample) & (segments["chrom"] == "chr9")]
        described = "; ".join(
            f"{s.first_target}-{s.last_target} ({s.targets}): {s.log2_ratio:+.2f}, "
            f"t {s.t:+.1f}{', significant' if s.significant else ''}"
            for s in chr9.itertuples()
        )
        rows.append(
            {
                "Run": record["run"],
                "Sample": sample,
                "Purity": f"{record['purity']:.2f}",
                "CDKN2A targets (log2)": " ".join(f"{v:+.2f}" for v in levels),
                "Gene t": f"{float(gene['t']):+.2f}",
                "Segments of chromosome 9": described,
            }
        )
    head = (
        f"CDKN2A homozygous deletions in samples without raised noise and of purity above "
        f"0.54: {len(high)}, missed: {len(missed)}."
    )
    return head + ("\n\n" + tp.markdown(pd.DataFrame(rows)) if rows else "")


def met_segments(out: Path, changes: pd.DataFrame, panel: pd.DataFrame) -> str:
    index = pd.Series(np.arange(len(panel)), index=panel["name"])
    genes = panel["gene"].to_numpy()
    met = set(np.flatnonzero(genes == "MET"))
    chr7 = set(np.flatnonzero(panel["chrom"].to_numpy() == "chr7"))
    ex = changes[
        (changes["condition"] == CONDITION) & (changes["event"] == "MET amplification, 6 copies")
    ]
    rows = []
    for record in ex.to_dict("records"):
        segments = pd.read_csv(
            out / f"run{record['run']:03d}" / CONDITION / "segments.tsv", sep="\t"
        )
        own = segments[segments["sample"] == record["sample"]]
        first = index.loc[own["first_target"]].to_numpy()
        last = index.loc[own["last_target"]].to_numpy()
        spans = [set(range(a, b + 1)) for a, b in zip(first, last, strict=True)]
        main = max((s for s in spans if s & met), key=lambda s: len(s & met))
        rows.append(
            {
                **record,
                "beyond": not main <= met,
                "three_genes": {"BRAF", "EGFR", "MET"} <= set(genes[sorted(main)]),
                "whole_chr7": main >= chr7,
            }
        )
    frame = pd.DataFrame(rows)
    merged, alone = frame[frame["beyond"]], frame[~frame["beyond"]]
    lines = [
        f"Runs: {len(frame)}. The segment that covers the most targets of MET goes beyond MET "
        f"in {len(merged)} (it reaches BRAF and EGFR in {int(frame['three_genes'].sum())}, "
        f"and covers every target of chromosome 7 in {int(frame['whole_chr7'].sum())}); MET is "
        f"then found in {percent(merged['found_pass'].mean() if len(merged) else np.nan)} of "
        f"these runs, and in {percent(alone['found_pass'].mean() if len(alone) else np.nan)} of "
        f"the {len(alone)} others.",
        "",
    ]
    table = (
        frame.groupby("purity bin", observed=False)
        .agg(runs=("beyond", "size"), beyond=("beyond", "mean"), found=("found_pass", "mean"))
        .reset_index()
    )
    table["beyond"] = table["beyond"].map(percent)
    table["found"] = table["found"].map(percent)
    table.columns = ["Purity", "Runs", "Segment beyond MET", "MET found"]
    lines.append(tp.markdown(table))
    return "\n".join(lines)


# --- 4: tests of gene levels ------------------------------------------------------------


def gene_route(out: Path, changes: pd.DataFrame, panel: pd.DataFrame, alpha: float) -> str:
    gene_rows = {g: set(r) for g, r in panel.groupby("gene").indices.items()}
    threshold = alpha / 4 / len(gene_rows)
    ex = changes[changes["condition"] == CONDITION]
    found_by_gene, false_calls = [], []
    samples = 0
    for run, directory in runs_of(out):
        genes = pd.read_csv(directory / CONDITION / "genes.tsv", sep="\t", keep_default_na=False)
        pon = pd.read_csv(directory / CONDITION / "pon.tsv", sep="\t").set_index("sample")
        truth = pd.read_csv(directory / "truth.tsv", sep="\t")
        t = genes["t"].astype(float).to_numpy()
        df = genes["df"].astype(float).to_numpy()
        genes["hit"] = 2 * stats.t.sf(np.abs(t), df) < threshold
        genes["noisy"] = genes["sample"].map(pon["noise_factor"]) > 2
        samples += genes.loc[~genes["noisy"], "sample"].nunique()
        for row in genes[genes["hit"] & ~genes["noisy"]].to_dict("records"):
            rows = gene_rows[row["gene"]]
            own = truth[truth["sample"] == row["sample"]]
            changed = [
                c
                for c in own.to_dict("records")
                if len(rows & set(range(c["first"], c["last"] + 1))) >= 0.5 * len(rows)
            ]
            if not changed:
                false_calls.append((run, row["sample"], row["gene"], float(row["t"])))
        for change in truth.to_dict("records"):
            targets = set(range(change["first"], change["last"] + 1))
            gain = change["direction"] == "gain"
            hits = genes[(genes["sample"] == change["sample"]) & genes["hit"] & ~genes["noisy"]]
            covered = set()
            for row in hits.to_dict("records"):
                if (float(row["t"]) > 0) == gain:
                    covered |= gene_rows[row["gene"]] & targets
            found_by_gene.append(
                {
                    "run": run,
                    "sample": change["sample"],
                    "event": change["event"],
                    "first": change["first"],
                    "gene_found": len(covered) >= 0.5 * len(targets),
                }
            )
    merged = ex.merge(pd.DataFrame(found_by_gene), on=["run", "sample", "event", "first"])
    merged["either"] = merged["found_pass"] | merged["gene_found"]
    table = merged.groupby("event", sort=False)[["found_pass", "gene_found", "either"]].mean()
    table = table.reindex(EVENT_NAMES).reset_index()
    for column in ("found_pass", "gene_found", "either"):
        table[column] = table[column].map(percent)
    table.columns = ["Event", "Calls (PASS)", "Gene tests", "Either"]
    lines = [
        f"Gene tests: two-sided *p* of the *t* of `genes.tsv` below {alpha:g}/4/"
        f"{len(gene_rows)} = {threshold:.2e}, in samples whose estimated noise factor is 2 "
        f"or less. False gene calls (no true change over at least half of the gene): "
        f"{len(false_calls)} in {samples} samples, {len(false_calls) / samples:.3f} per "
        "sample.",
        "",
        tp.markdown(table),
    ]
    return "\n".join(lines)


# --- 5: false calls ---------------------------------------------------------------------


def classify_calls(out: Path, panel: pd.DataFrame) -> pd.DataFrame:
    """Every PASS call of ifCNV 2, in the three conditions, true or false."""
    rows = []
    for run, directory in runs_of(out):
        truth = pd.read_csv(directory / "truth.tsv", sep="\t").to_dict("records")
        purity = pd.read_csv(directory / "purity_exact.tsv", sep="\t")
        purity = dict(zip(purity["sample"], purity["purity"], strict=True))
        for condition, name in DIRECTORIES.items():
            calls = read_calls(directory / name)
            if calls.empty:
                continue
            spans = tp.ifcnv_spans(calls, panel)
            for i, call in enumerate(spans.to_dict("records")):
                if not call["pass"]:
                    continue
                true = any(
                    t["sample"] == call["sample"]
                    and t["direction"] == call["direction"]
                    and t["first"] <= call["last"]
                    and t["last"] >= call["first"]
                    for t in truth
                )
                high = calls["copy_number_high"].iloc[i]
                rows.append(
                    {
                        "condition": condition,
                        "run": run,
                        "sample": call["sample"],
                        "first": call["first"],
                        "last": call["last"],
                        "source": calls["source"].iloc[i],
                        "targets": int(calls["targets"].iloc[i]),
                        "genes": calls["genes"].iloc[i],
                        "direction": call["direction"],
                        "class": call["class"],
                        "log2": float(calls["log2_ratio"].iloc[i]),
                        "copy_number_high": float(high) if high != "" else np.nan,
                        "purity": purity[call["sample"]],
                        "true": true,
                    }
                )
    return pd.DataFrame(rows)


def false_calls(out: Path, calls: pd.DataFrame) -> str:
    false = calls[~calls["true"]]
    lines = []
    rows = []
    for condition in DIRECTORIES:
        part = false[false["condition"] == condition]
        segments = part[part["source"].isin(["gene", "segment", "arm"])]
        extreme = part["class"].isin(["deep_deletion", "amplification"]).mean()
        rows.append(
            {
                "Condition": condition,
                "False PASS calls": len(part),
                "Single targets": int((part["source"] == "target").sum()),
                "Genes or segments": len(segments),
                "Targets of the genes or segments (median, max)": (
                    f"{segments['targets'].median():.0f}, {segments['targets'].max()}"
                    if len(segments)
                    else "–"
                ),
                "deep_deletion or amplification": percent(extreme),
            }
        )
    lines += ["False `PASS` calls, by condition:", "", tp.markdown(pd.DataFrame(rows)), ""]

    classes = pd.crosstab(false["condition"], false["class"]).reindex(list(DIRECTORIES))
    classes = classes.reindex(columns=[c for c in tp.CLASSES if c in classes.columns])
    lines += ["Classes of the false calls:", "", tp.markdown(classes.reset_index()), ""]

    exact = false[false["condition"] == CONDITION].copy()
    exact["|log2|"] = exact["log2"].abs()
    summary = (
        exact.groupby("class")
        .agg(calls=("log2", "size"), level=("|log2|", "median"), purity=("purity", "median"))
        .reindex([c for c in tp.CLASSES if c in set(exact["class"])])
        .reset_index()
    )
    summary["level"] = summary["level"].map("{:.2f}".format)
    summary["purity"] = summary["purity"].map("{:.2f}".format)
    summary.columns = ["Class", "False calls", "Median absolute log2", "Median purity"]
    lines += ["False calls with the exact purity:", "", tp.markdown(summary), ""]

    per_sample = pd.read_csv(out / "false_calls.tsv", sep="\t")
    per_sample = per_sample[per_sample["condition"] == CONDITION]
    per_sample["in_pon"] = per_sample["in_pon"].astype(str) == "True"
    k_bins = pd.cut(
        per_sample["k"], [0, 0.9, 1.1, 2, 4], labels=["< 0.9", "0.9-1.1", "1.1-2", "≥ 2"]
    )
    factor_bins = pd.cut(
        per_sample["noise_factor"],
        [0, 0.9, 1.1, 1.5, 2, 10],
        labels=["< 0.9", "0.9-1.1", "1.1-1.5", "1.5-2", "> 2"],
    )
    for title, groups in (
        ("simulated noise factor", k_bins),
        ("estimated noise factor", factor_bins),
        ("PoN membership", per_sample["in_pon"].map({True: "member", False: "outside"})),
    ):
        table = (
            per_sample.groupby(groups, observed=True)["false_calls"]
            .agg(["mean", "size"])
            .reset_index()
        )
        table["mean"] = table["mean"].map("{:.3f}".format)
        table.columns = [title[0].upper() + title[1:], "False calls per sample", "Samples"]
        lines += [f"False calls per sample (exact purity), by {title}:", "", tp.markdown(table), ""]

    exact_all = calls[calls["condition"] == CONDITION]
    rows = []
    for label in ("deep_deletion", "amplification"):
        part = exact_all[exact_all["class"] == label]
        row = {"Class": label, "PASS calls": len(part), "False": int((~part["true"]).sum())}
        if label == "deep_deletion":
            for status, sub in (("false", part[~part["true"]]), ("true", part[part["true"]])):
                row[f"upper bound < 1 copy, {status}"] = percent(
                    (sub["copy_number_high"] < 1).mean()
                )
        rows.append(row)
    lines += [
        "PASS calls classed `deep_deletion` or `amplification` (exact purity), and the share of "
        "the `deep_deletion` calls whose 95 % interval of copy number ends below 1 copy:",
        "",
        tp.markdown(pd.DataFrame(rows).fillna("")),
    ]
    return "\n".join(lines)


# --- 6: large false segments ------------------------------------------------------------


def large_false_segments(
    out: Path, calls: pd.DataFrame, panel: pd.DataFrame, seed: int, noise_scale: float
) -> str:
    large = calls[
        (calls["condition"] == CONDITION)
        & ~calls["true"]
        & calls["source"].isin(["gene", "segment", "arm"])
        & (calls["targets"] >= LARGE)
    ]
    if large.empty:
        return f"No false segment of {LARGE} targets or more."
    chrom = panel["chrom"].to_numpy()
    rows, matched = [], True
    for run, part in large.groupby("run"):
        directory = out / f"run{run:03d}"
        sim = tp.simulate(panel, np.random.default_rng([seed, run]), noise_scale)
        stored = pd.read_csv(directory / "counts.tsv", sep="\t", index_col=0)
        matched &= np.array_equal(sim["counts"].to_numpy(), stored.to_numpy())
        pon = pd.read_csv(directory / CONDITION / "pon.tsv", sep="\t").set_index("sample")
        for call in part.to_dict("records"):
            j = sim["names"].index(call["sample"])
            a, b = call["first"], call["last"]
            chroms = sorted(
                set(chrom[a : b + 1]), key=lambda c: int(c[3:]) if c[3:].isdigit() else 99
            )
            whole = all(
                a <= np.flatnonzero(chrom == c).min() and b >= np.flatnonzero(chrom == c).max()
                for c in chroms
            )
            gc = sim["gc_bias"][:, j]
            rows.append(
                {
                    "Run": run,
                    "Sample": call["sample"],
                    "Targets": call["targets"],
                    "Genes": call["genes"],
                    "Chromosomes": ",".join(chroms) + (" (whole)" if whole else ""),
                    "Level": call["log2"],
                    "Offsets and noise": sim["offsets_and_noise"][a : b + 1, j].mean(),
                    "GC bias": gc[a : b + 1].mean() - np.median(gc),
                    "k simulated": float(sim["k"].iloc[j]),
                    "k estimated": float(pon.loc[call["sample"], "noise_factor"]),
                }
            )
    frame = pd.DataFrame(rows)
    r_hidden = np.corrcoef(frame["Level"], frame["Offsets and noise"])[0, 1]
    r_gc = np.corrcoef(frame["Level"], frame["GC bias"])[0, 1]
    hidden_noisy = int(((frame["k simulated"] >= NOISY_K) & (frame["k estimated"] <= 2)).sum())
    shown = frame.copy()
    for column in ("Level", "Offsets and noise", "GC bias"):
        shown[column] = shown[column].map("{:+.2f}".format)
    for column in ("k simulated", "k estimated"):
        shown[column] = shown[column].map("{:.2f}".format)
    lines = [
        f"False `PASS` segments of {LARGE} targets or more (exact purity): {len(frame)}, at "
        f"absolute levels of {frame['Level'].abs().min():.2f} to "
        f"{frame['Level'].abs().max():.2f}. Each "
        f"run was simulated again from its seed (counts identical to those stored: "
        f"{'yes' if matched else 'NO'}). Offsets and noise: mean over the segment of the "
        "simulated gene offsets and correlated noise, times the noise factor; GC bias: mean "
        "over the segment of the simulated GC bias of the sample, minus its median over the "
        "panel.",
        "",
        f"Correlation of the level with the offsets and noise: {r_hidden:.2f}; with the GC "
        f"bias: {r_gc:.2f}. Segments in samples simulated with a noise factor of 2 or more "
        f"whose estimated factor stayed at 2 or less: {hidden_noisy}.",
        "",
        tp.markdown(shown),
    ]
    return "\n".join(lines)


# --- 7: recurrent flags of EGFR ---------------------------------------------------------


def recurrent_egfr(out: Path, changes: pd.DataFrame, panel: pd.DataFrame) -> str:
    ex = changes[(changes["condition"] == CONDITION) & changes["event"].str.startswith("EGFR")]
    flagged = ex[ex["flags"].str.contains("recurrent")]
    if flagged.empty:
        return "No EGFR amplification has a `recurrent` flag."
    egfr = set(np.flatnonzero(panel["gene"].to_numpy() == "EGFR"))
    rows = []
    for record in flagged.to_dict("records"):
        directory = out / f"run{record['run']:03d}"
        truth = pd.read_csv(directory / "truth.tsv", sep="\t")
        calls = read_calls(directory / CONDITION)
        spans = tp.ifcnv_spans(calls, panel)
        touches = np.array(
            [
                bool(egfr & set(range(a, b + 1)))
                for a, b in zip(spans["first"], spans["last"], strict=True)
            ],
            dtype=bool,
        )
        over = spans[(spans["direction"] == "gain").to_numpy() & touches]
        others = []
        for i in over.index:
            sample = calls.loc[i, "sample"]
            if sample == record["sample"]:
                continue
            events = truth.loc[truth["sample"] == sample, "event"].tolist()
            others.append(
                f"{sample}: {calls.loc[i, 'genes']} ({calls.loc[i, 'targets']} targets, "
                f"{calls.loc[i, 'flags'] or 'no flag'}; event: {', '.join(events) or 'none'})"
            )
        rows.append(
            {
                "Run": record["run"],
                "Event": record["event"],
                "Found (PASS)": record["found_pass"],
                "Gain calls over EGFR in the other samples": "; ".join(others),
            }
        )
    return tp.markdown(pd.DataFrame(rows))


# --- main -------------------------------------------------------------------------------


# --- 8: GC correction -------------------------------------------------------------------


def expected_level(origin: str, copies: float, purity: float) -> float:
    if origin == "germline":
        return float(np.log2(copies / 2))
    return float(np.log2(1 + purity * (copies - 2) / 2))


def gc_comparison(out: Path, no_gc: Path, changes: pd.DataFrame) -> str:
    found = {}
    for label, directory in (("with", out), ("without", no_gc)):
        other = changes if directory == out else load_changes(directory)
        ex = other[other["condition"] == CONDITION]
        found[label] = ex.groupby("event")["found_pass"].mean()
    levels = []
    for run, directory in runs_of(out):
        truth = pd.read_csv(directory / "truth.tsv", sep="\t")
        purity = pd.read_csv(directory / "purity_exact.tsv", sep="\t").set_index("sample")
        with_gc = pd.read_csv(directory / CONDITION / "log2_ratio.tsv", sep="\t")
        without = pd.read_csv(no_gc / directory.name / CONDITION / "log2_ratio.tsv", sep="\t")
        if not with_gc["name"].equals(without["name"]):
            raise ValueError(f"run {run}: the targets of the two series differ")
        for change in truth.to_dict("records"):
            rows = np.arange(change["first"], change["last"] + 1)
            others = [c for c in with_gc.columns[4:] if c != change["sample"]]
            levels.append(
                {
                    "event": change["event"],
                    "expected": expected_level(
                        change["origin"],
                        change["copy_number"],
                        float(purity.loc[change["sample"], "purity"]),
                    ),
                    "with": with_gc.loc[rows, change["sample"]].mean(),
                    "without": without.loc[rows, change["sample"]].mean(),
                    "others": (
                        without.loc[rows, others].to_numpy() - with_gc.loc[rows, others].to_numpy()
                    ).mean(),
                }
            )
    frame = pd.DataFrame(levels).groupby("event").mean()
    table = pd.DataFrame(
        {
            "Event": EVENT_NAMES,
            "Found, with": [percent(found["with"].get(e, np.nan)) for e in EVENT_NAMES],
            "Found, without": [percent(found["without"].get(e, np.nan)) for e in EVENT_NAMES],
            "Expected shift": [f"{frame.loc[e, 'expected']:+.2f}" for e in EVENT_NAMES],
            "Kept, with": [
                percent(frame.loc[e, "with"] / frame.loc[e, "expected"]) for e in EVENT_NAMES
            ],
            "Kept, without": [
                percent(frame.loc[e, "without"] / frame.loc[e, "expected"]) for e in EVENT_NAMES
            ],
            "Removed in the carrier": [
                f"{frame.loc[e, 'without'] - frame.loc[e, 'with']:+.3f}" for e in EVENT_NAMES
            ],
            "Removed in the others": [f"{frame.loc[e, 'others']:+.3f}" for e in EVENT_NAMES],
        }
    )
    viii = "EGFR amplification with EGFRvIII"
    table.loc[table["Event"] == viii, ["Expected shift", "Kept, with", "Kept, without"]] = "–"
    return "\n".join(
        [
            "Exact purity. *Found*: share of the runs (`PASS` calls), with and without the GC "
            "correction. *Expected shift*: mean over the runs of the level that the change gives "
            "in its sample (log2(1 + p(C − 2)/2) for a somatic change to C copies at purity p, "
            "log2(C/2) for a germline one; not given for EGFRvIII, whose targets have two copy "
            "numbers). *Kept*: mean log2 ratio of the targets of the change in its sample, over "
            "the expected shift. *Removed*: mean of the level without the correction minus the "
            "level with it, over the targets of the change, in its sample and in the 23 others.",
            "",
            tp.markdown(table),
        ]
    )


def analyse(
    out: Path, seed: int, noise_scale: float, alpha: float, no_gc: Path | None = None
) -> str:
    panel = tp.load_panel()
    changes = load_changes(out)
    calls = classify_calls(out, panel)
    runs = len(runs_of(out))
    sections = [
        f"# Simulated tumour panel: supplementary analyses ({runs} runs, seed {seed}, "
        f"noise scale {noise_scale:g})",
        "",
        "## 1. What became of each event (exact purity)",
        "",
        "Counts over runs. *other*: samples simulated with a noise factor below 2; *noisy*: "
        "2 or more. *filtered*: found only by calls with a flag that becomes a VCF filter.",
        "",
        outcomes(changes),
        "",
        "## 2. Detection in samples without raised noise, by purity",
        "",
        "Share found by `PASS` calls (number of samples in brackets).",
        "",
    ]
    for condition in DIRECTORIES:
        sections += [f"### {condition}", "", by_purity(changes, condition), ""]
    sections += [
        "## 3. Focal changes and the segmentation",
        "",
        "### CDKN2A deletions missed above a purity of 0.54",
        "",
        cdkn2a_misses(out, changes, panel),
        "",
        "### The segment that holds the MET amplification",
        "",
        met_segments(out, changes, panel),
        "",
        "## 4. Tests of gene levels (diagnostic, not part of ifCNV 2)",
        "",
        gene_route(out, changes, panel, alpha),
        "",
        "## 5. False PASS calls",
        "",
        false_calls(out, calls),
        "",
        "## 6. Where the large false segments come from",
        "",
        large_false_segments(out, calls, panel, seed, noise_scale),
        "",
        "## 7. Calls behind the `recurrent` flags of EGFR amplifications (exact purity)",
        "",
        recurrent_egfr(out, changes, panel),
        "",
    ]
    if no_gc is not None:
        sections += [
            "## 8. GC correction",
            "",
            f"Same runs without GC correction: `{no_gc.name}`.",
            "",
            gc_comparison(out, no_gc, changes),
            "",
        ]
    return "\n".join(sections)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--noise-scale", type=float, default=1.0)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument(
        "--no-gc", type=Path, default=None, help="the same runs made with --no-fasta"
    )
    args = parser.parse_args(argv)
    text = analyse(args.output, args.seed, args.noise_scale, args.alpha, args.no_gc)
    (args.output / "tumour_panel_analysis.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
