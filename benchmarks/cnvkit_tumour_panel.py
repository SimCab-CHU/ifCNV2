"""CNVkit on the simulated tumour panel, beside ifCNV 2 and ifCNV 0.2.

Runs CNVkit 0.9.14 (Talevich et al. 2016) on the run directories that
``tumour_panel_simulation.py`` wrote, sample by sample as ``cnvkit.py batch -m amplicon``
does (``batch_run_sample`` of ``cnvlib/batch.py``):

1. Coverage: one bin per target, of depth count x 150 / length, the mean depth given by
   reads of 150 bases (any factor that is the same for a target in all samples cancels in
   the ratio to the reference). No target is split into smaller bins, as with a
   ``--target-avg-size`` larger than the largest target, so that CNVkit sees the 438 values
   ifCNV sees; and there are no off-target bins, since the simulated runs have no
   off-target reads (the amplicon protocol of CNVkit).
2. Reference: pooled from the 24 tumours of the run, with GC content from the simulated
   genome and no edge correction (amplicon protocol). As with ``batch -n`` given the same
   BAM files, each sample is in the reference it is compared with.
3. ``fix`` (GC correction; bins whose GC is outside 0.3-0.7, whose reference log2 is
   beyond +-5 or whose reference spread is above 1 are dropped), CBS (DNAcopy, alpha
   1e-4) per chromosome arm as CNVkit infers them (``by_arm`` of ``skgenome``: the largest
   gap between bins, when a chromosome has more than 101 bins; on this panel, which has at
   most 66 targets on a chromosome, each chromosome is segmented whole), bootstrap
   confidence intervals of the segment means (50 %, smoothed), the ``ci`` filter,
   ``p_ttest``, median centring and the threshold calls (-1.1, -0.25, 0.2, 0.7): the
   ``.call.cns`` of ``batch``, the "no purity" condition.
4. With a purity (the pathologist's or the exact one), ``call -m clonal --purity`` on the
   same segments, the call its documentation gives for a known purity: log2 ratios are
   rescaled to those of a pure tumour, then rounded to the nearest copy number.
5. ``bintest`` (alpha 0.005) on the segments of the ``ci`` filter, as ``batch`` runs it:
   its significant bins outside the segments called in step 3 are added to them as calls
   of one target ("no purity + bintest").

A segment whose copy number is not 2 is a call, and every call passes: CNVkit puts no
filter on them. Scoring is that of ``tumour_panel_simulation.py``. The smoothed bootstrap
of step 3 draws from an unseeded generator; it is seeded here, per sample, so that a series
gives the same results twice.

Usage:
    python benchmarks/cnvkit_tumour_panel.py SERIES_DIR [--workers 4] [--rscript Rscript]

SERIES_DIR is the output directory of ``tumour_panel_simulation.py``: its run
directories, ``panel_gc.fa.gz``, and the ``changes.tsv`` and ``false_calls.tsv`` of ifCNV 2
and ifCNV 0.2, which the report compares with. CNVkit must be importable (``pip install
cnvkit==0.9.14``) and CBS needs R with DNAcopy. Writes ``cnvkit_changes.tsv``,
``cnvkit_false_calls.tsv``, ``cnvkit_dropped.tsv`` and ``cnvkit.md`` in SERIES_DIR, and the
CNVkit files of each run in its ``cnvkit`` subdirectory.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import logging
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tumour_panel_simulation as tp  # noqa: E402

CONDITIONS = ("no purity", "pathologist", "exact", "no purity + bintest")
SPAN_COLUMNS = ("sample", "first", "last", "direction", "class", "copy_number", "flags", "pass",
                "pon_member")  # fmt: skip
COPY_CLASSES = ("deep_deletion", "loss", "neutral", "gain")
TOOLS = {
    "ifCNV 2|pathologist": "ifCNV 2",
    "ifCNV 2|exact": "ifCNV 2, exact purity",
    "ifCNV 0.2|ifCNV 0.2": "ifCNV 0.2",
    "CNVkit|no purity": "CNVkit, no purity",
    "CNVkit|pathologist": "CNVkit, pathologist's purity",
    "CNVkit|exact": "CNVkit, exact purity",
    "CNVkit|no purity + bintest": "CNVkit + bintest",
}


def copy_class(cn: int) -> str:
    return COPY_CLASSES[cn] if cn < len(COPY_CLASSES) else "amplification"


# --- CNVkit -----------------------------------------------------------------------------


def write_coverages(panel: pd.DataFrame, counts: pd.DataFrame, work: Path):
    """The .targetcoverage.cnn and (empty) .antitargetcoverage.cnn of each sample."""
    from cnvlib import params
    from cnvlib.cnary import CopyNumArray
    from skgenome import tabio

    length = (panel["end"] - panel["start"]).to_numpy()
    targets, antitargets = [], []
    for sample in counts.columns:
        depth = counts[sample].to_numpy(float) * tp.READ_LENGTH / length
        log2 = np.full(len(depth), params.NULL_LOG2_COVERAGE)
        log2[depth > 0] = np.log2(depth[depth > 0])
        table = pd.DataFrame(
            {
                "chromosome": panel["chrom"].to_numpy(),
                "start": panel["start"].to_numpy(),
                "end": panel["end"].to_numpy(),
                "gene": panel["gene"].to_numpy(),
                "log2": log2,
                "depth": depth,
            }
        )
        for path, rows in (
            (work / f"{sample}.targetcoverage.cnn", table),
            (work / f"{sample}.antitargetcoverage.cnn", table.iloc[:0]),
        ):
            tabio.write(CopyNumArray(rows, {"sample_id": sample}), str(path))
        targets.append(str(work / f"{sample}.targetcoverage.cnn"))
        antitargets.append(str(work / f"{sample}.antitargetcoverage.cnn"))
    return targets, antitargets


_DEFAULT_RNG = np.random.default_rng


def seed_bootstrap(seed) -> None:
    """Seed the generator that CNVkit's smoothed bootstrap creates without a seed
    (``_smooth_samples_by_weight`` in ``cnvlib/segmetrics.py``). Generators created with a
    seed are unchanged. Applies to the worker process, which runs only CNVkit."""
    source = _DEFAULT_RNG(seed)

    def default_rng(value=None):
        return _DEFAULT_RNG(source.integers(2**63) if value is None else value)

    np.random.default_rng = default_rng


def run_sample(
    target: str, antitarget: str, ref, work: Path, sample: str, rscript: str, seed,
    thresholds: tuple[float, float, float, float] | None = None,
):  # fmt: skip
    """Steps 3 and 5 of the module docstring for one sample: the fixed bins, the
    segments before calling, the batch calls and the bintest hits. ``thresholds``:
    those of the threshold calls, CNVkit's defaults when None."""
    from cnvlib import bintest, call, fix, segmentation, segmetrics
    from cnvlib.cmdutil import read_cna, verify_sample_sex
    from skgenome import tabio

    seed_bootstrap(seed)
    cnarr = fix.do_fix(
        read_cna(target),
        read_cna(antitarget),
        ref,
        None,
        do_gc=True,
        do_edge=False,
        do_rmask=True,
        do_cluster=False,
    )
    tabio.write(cnarr, str(work / f"{sample}.cnr"))
    female = verify_sample_sex(cnarr, None, False, None)
    segments = segmentation.do_segmentation(
        cnarr, "cbs", None, rscript_path=rscript, skip_low=False, processes=1
    )
    metrics = segmetrics.do_segmetrics(
        cnarr, segments, interval_stats=["ci"], alpha=0.5, smoothed=True, skip_low=False
    )
    tabio.write(metrics, str(work / f"{sample}.cns"))
    sex = {"is_haploid_x_reference": False, "is_sample_female": female}
    filtered = call.do_call(metrics, method="none", filters=["ci"], **sex)
    tested = segmetrics.do_segmetrics(cnarr, filtered, location_stats=["p_ttest"])
    tested.center_all("median")
    extra = {} if thresholds is None else {"thresholds": thresholds}
    final = call.do_call(tested, method="threshold", **sex, **extra)
    tabio.write(final, str(work / f"{sample}.call.cns"))
    hits = bintest.do_bintest(cnarr, filtered, target_only=True)
    tabio.write(hits, str(work / f"{sample}.bintest.cns"))
    return cnarr, tested, final, hits, sex


def target_ranges(segments, panel: pd.DataFrame) -> list[tuple[int, int] | None]:
    """First and last panel target of each segment (None when it holds no target)."""
    chrom = panel["chrom"].to_numpy()
    start = panel["start"].to_numpy()
    end = panel["end"].to_numpy()
    ranges = []
    for row in segments.data.itertuples():
        rows = np.flatnonzero((chrom == row.chromosome) & (start >= row.start) & (end <= row.end))
        ranges.append((int(rows[0]), int(rows[-1])) if len(rows) else None)
    return ranges


def call_spans(called, panel: pd.DataFrame, sample: str, female: bool = True) -> list[dict]:
    """Segments whose copy number is not the normal one: 2, or 1 on the X of a sample
    that CNVkit takes for a man (``female`` False)."""
    spans = []
    for row, bounds in zip(called.data.itertuples(), target_ranges(called, panel), strict=True):
        cn = int(row.cn)
        normal = 1 if row.chromosome in ("chrX", "X") and not female else 2
        if cn == normal or bounds is None:
            continue
        spans.append(
            {
                "sample": sample,
                "first": bounds[0],
                "last": bounds[1],
                "direction": "gain" if cn > normal else "loss",
                "class": copy_class(cn),
                "copy_number": float(2 * 2**row.log2),
                "flags": "",
                "pass": True,
                "pon_member": False,
            }
        )
    return spans


def bintest_spans(
    hits, calls: list[dict], panel: pd.DataFrame, sample: str, classify=tp.somatic_class
) -> list[dict]:
    """Significant bins outside the called segments, as calls of one target, with the
    class that ``classify`` gives to their log2 ratio."""
    called = set()
    for span in calls:
        called.update(range(span["first"], span["last"] + 1))
    spans = []
    for row, bounds in zip(hits.data.itertuples(), target_ranges(hits, panel), strict=True):
        if bounds is None or bounds[0] in called:
            continue
        spans.append(
            {
                "sample": sample,
                "first": bounds[0],
                "last": bounds[0],
                "direction": "gain" if row.log2 > 0 else "loss",
                "class": classify(float(row.log2)),
                "copy_number": float(2 * 2**row.log2),
                "flags": "",
                "pass": True,
                "pon_member": False,
            }
        )
    return spans


def run_one(task: tuple) -> dict:
    directory, fasta, rscript, replicate = task
    logging.getLogger().setLevel(logging.ERROR)
    from cnvlib import call, fix, reference

    panel = tp.load_panel()
    counts = pd.read_csv(directory / "counts.tsv", sep="\t", index_col=0)
    if list(counts.index) != list(panel["name"]):
        raise ValueError(f"{directory}: the counts are not in the order of the panel")
    truth = pd.read_csv(directory / "truth.tsv", sep="\t")
    purity = {
        label: pd.read_csv(directory / f"purity_{label}.tsv", sep="\t").set_index("sample")[
            "purity"
        ]
        for label in ("pathologist", "exact")
    }
    work = directory / "cnvkit"
    work.mkdir(exist_ok=True)
    began = time.perf_counter()
    targets, antitargets = write_coverages(panel, counts, work)
    ref = reference.do_reference(
        targets, antitargets, str(fasta), False, None, None,
        do_gc=True, do_edge=False, do_rmask=True, do_cluster=False,
    )  # fmt: skip
    from skgenome import tabio

    tabio.write(ref, str(work / "reference.cnn"))
    dropped = panel.loc[fix.mask_bad_bins(ref).to_numpy(), "name"].tolist()
    spans: dict[str, list[dict]] = {condition: [] for condition in CONDITIONS}
    for i, sample in enumerate(counts.columns):
        _, tested, final, hits, sex = run_sample(
            targets[i], antitargets[i], ref, work, sample, rscript, [replicate, i]
        )
        plain = call_spans(final, panel, sample)
        spans["no purity"] += plain
        spans["no purity + bintest"] += plain + bintest_spans(hits, plain, panel, sample)
        for label in ("pathologist", "exact"):
            value = float(purity[label][sample])
            rescaled = call.do_call(tested, method="clonal", purity=value, **sex)
            tabio.write(rescaled, str(work / f"{sample}.call_{label}.cns"))
            spans[label] += call_spans(rescaled, panel, sample)
    seconds = time.perf_counter() - began
    changes, false = [], []
    for condition in CONDITIONS:
        table = pd.DataFrame(spans[condition], columns=list(SPAN_COLUMNS))
        found, wrong = tp.score(truth, table, list(counts.columns))
        found["condition"] = wrong["condition"] = condition
        changes.append(found)
        false.append(wrong)
    changes_table = pd.concat(changes, ignore_index=True)
    false_table = pd.concat(false, ignore_index=True)
    for table in (changes_table, false_table):
        table["run"] = replicate
        table["tool"] = "CNVkit"
    return {"changes": changes_table, "false": false_table, "seconds": seconds,
            "dropped": pd.DataFrame({"run": replicate, "target": dropped})}  # fmt: skip


# --- report -----------------------------------------------------------------------------


def label_rows(table: pd.DataFrame) -> pd.Series:
    return (table["tool"] + "|" + table["condition"]).map(TOOLS)


def report(changes: pd.DataFrame, false: pd.DataFrame, dropped: pd.Series, runs: int,
           seconds: pd.Series) -> str:  # fmt: skip
    changes = changes.assign(label=label_rows(changes)).dropna(subset=["label"])
    false = false.assign(label=label_rows(false)).dropna(subset=["label"])
    labels = [label for label in TOOLS.values() if label in set(changes["label"])]
    detection = [label for label in labels if label != "ifCNV 2, exact purity"]
    events = [e.name for e in tp.EVENTS]
    truth = changes[changes["label"] == labels[0]]
    lines = [
        "# CNVkit on the simulated tumour panel",
        "",
        f"{runs} runs of {tp.SAMPLES} samples, the runs of the ifCNV 2 benchmark "
        "(`tumour_panel_simulation.py`). CNVkit 0.9.14 as `cnvkit.py batch -m amplicon`, "
        "with a reference pooled from the run's tumours (see the docstring of "
        "`cnvkit_tumour_panel.py`). ifCNV 2 with the pathologist's purity in the tables of "
        "detection and false calls: its calls hardly depend on the purity, only their class "
        "and copy number do. Percentages are over runs.",
        "",
        "## Changes found",
        "",
        "PASS calls of the right direction cover at least half of the change. Every CNVkit "
        "call passes.",
        "",
    ]
    rows = []
    for event in events:
        own = changes[changes["event"] == event]
        row = {"Event": event, "Targets": int(own["targets"].median())}
        for label in detection:
            row[label] = tp.cell(own.loc[own["label"] == label, "found_pass"])
        rows.append(row)
    lines += [tp.markdown(pd.DataFrame(rows)), ""]

    bins = ["0.20-0.37", "0.37-0.54", "0.54-0.70"]
    changes["purity bin"] = pd.cut(changes["purity"], tp.BINS, labels=bins, include_lowest=True)
    pair = [label for label in ("ifCNV 2", "CNVkit, pathologist's purity") if label in labels]
    lines += ["## Changes found, by purity", ""]
    rows = []
    for event in events:
        own = changes[changes["event"] == event]
        row = {"Event": event}
        for label in pair:
            part = own[own["label"] == label]
            for name in bins:
                values = part.loc[part["purity bin"] == name, "found_pass"]
                row[f"{label}, {name}"] = tp.cell(values)
        rows.append(row)
    lines += [tp.markdown(pd.DataFrame(rows)), ""]

    found = changes[changes["found_pass"]]
    lines += [
        "## Class of the changes found",
        "",
        "Share of the changes found whose class is that of their true copy number in the "
        "tumour cells (germline changes: loss for one copy, gain for three); number found in "
        "brackets. CNVkit: class of the copy number it calls (0, 1, 3, 4 or more).",
        "",
    ]
    rows = []
    for event in events:
        own = found[found["event"] == event]
        expected = truth.loc[truth["event"] == event, "expected_class"].iloc[0]
        row = {"Event": event, "True class": expected}
        for label in labels:
            if label in ("ifCNV 0.2", "CNVkit + bintest"):
                continue
            part = own[own["label"] == label]
            right = part["class"] == part["expected_class"]
            row[label] = "–" if part.empty else f"{tp.cell(right)} ({len(part)})"
        rows.append(row)
    lines += [tp.markdown(pd.DataFrame(rows)), ""]

    lines += [
        "## Copy number of the changes found",
        "",
        "Median absolute error of the copy number of the call that covers most of the change, "
        "against that of the tumour cells (of all cells for germline changes). CNVkit: "
        "2 x 2^log2 of the segment, after rescaling for purity.",
        "",
    ]
    rows = []
    for event in events:
        own = found[found["event"] == event]
        copies = truth.loc[truth["event"] == event, "copy_number"].median()
        row = {"Event": event, "True copy number": f"{copies:g}"}
        for label in labels:
            if label in ("ifCNV 0.2", "CNVkit + bintest", "CNVkit, no purity"):
                continue
            part = own[own["label"] == label]
            error = (part["called_copy_number"].astype(float) - part["copy_number"]).abs()
            row[label] = "–" if part.empty else f"{error.median():.2f}"
        rows.append(row)
    lines += [tp.markdown(pd.DataFrame(rows)), ""]

    lines += [
        "## False calls (PASS)",
        "",
        "Calls that cover no true change of their direction, per sample. Noisy samples: "
        "simulated noise factor of 2 or more.",
        "",
    ]
    false["noisy"] = false["k"] >= 2
    rows = []
    for label in detection:
        own = false[false["label"] == label]
        rows.append(
            {
                "Condition": label,
                "Per sample": f"{own['false_calls'].mean():.3f}",
                "Samples with any": tp.cell(own["false_calls"] > 0),
                "Other samples": f"{own.loc[~own['noisy'], 'false_calls'].mean():.3f}",
                "Noisy samples": f"{own.loc[own['noisy'], 'false_calls'].mean():.3f}",
            }
        )
    lines += [tp.markdown(pd.DataFrame(rows)), ""]

    counts = dropped.value_counts()
    always = sorted(counts.index[counts == runs])
    sometimes = counts[counts < runs]
    lines += [
        "## Targets CNVkit drops",
        "",
        f"`fix` drops {len(always)} targets in every run (GC outside 0.3-0.7): "
        + ", ".join(always)
        + "."
        + (
            " Others, in some runs: "
            + ", ".join(f"{name} ({n})" for name, n in sometimes.items())
            + "."
            if len(sometimes)
            else ""
        ),
        "",
        "## Time",
        "",
        f"CNVkit: median {seconds.median():.0f} s per run of {tp.SAMPLES} samples (reference "
        "and the four conditions), most of it in CBS (R is started once per chromosome of "
        "each sample).",
        "",
    ]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("series", type=Path, help="output directory of the ifCNV 2 benchmark")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--runs", type=int, default=None, help="only the first runs")
    args = parser.parse_args(argv)
    fasta = args.series / "panel_gc.fa.gz"
    directories = sorted(args.series.glob("run[0-9][0-9][0-9]"))[: args.runs]
    if not directories or not fasta.exists():
        parser.error(f"{args.series}: no run directories or no panel_gc.fa.gz")
    tasks = [(d, fasta, args.rscript, int(d.name[3:])) for d in directories]
    with concurrent.futures.ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(run_one, tasks))
    changes = pd.concat([r["changes"] for r in results], ignore_index=True)
    false = pd.concat([r["false"] for r in results], ignore_index=True)
    ifcnv_changes = pd.read_csv(args.series / "changes.tsv", sep="\t")
    ifcnv_false = pd.read_csv(args.series / "false_calls.tsv", sep="\t")
    done = {int(d.name[3:]) for d in directories}
    ifcnv_changes = ifcnv_changes[ifcnv_changes["run"].isin(done)]
    ifcnv_false = ifcnv_false[ifcnv_false["run"].isin(done)]
    samples = ifcnv_false.loc[
        ifcnv_false["condition"] == "no purity", ["run", "sample", "purity", "estimate", "k"]
    ]
    changes = changes.merge(samples, on=["run", "sample"])
    false = false.merge(samples, on=["run", "sample"])
    changes.to_csv(args.series / "cnvkit_changes.tsv", sep="\t", index=False)
    false.to_csv(args.series / "cnvkit_false_calls.tsv", sep="\t", index=False)
    dropped = pd.concat([r["dropped"] for r in results], ignore_index=True)
    dropped.to_csv(args.series / "cnvkit_dropped.tsv", sep="\t", index=False)
    for table in (ifcnv_changes, ifcnv_false):
        table["tool"] = np.where(table["condition"] == "ifCNV 0.2", "ifCNV 0.2", "ifCNV 2")
    text = report(
        pd.concat([ifcnv_changes, changes], ignore_index=True),
        pd.concat([ifcnv_false, false], ignore_index=True),
        dropped["target"],
        len(directories),
        pd.Series([r["seconds"] for r in results]),
    )
    (args.series / "cnvkit.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
