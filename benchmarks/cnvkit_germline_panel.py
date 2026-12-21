"""CNVkit on the simulated germline panel, beside ifCNV 2 and ifCNV 0.2.

Runs CNVkit 0.9.14 (Talevich et al. 2016) on the run directories that
``germline_panel_simulation.py`` wrote, as ``cnvkit_tumour_panel.py`` does on the tumour
panel (coverage of one bin per target, no off-target bins, a reference pooled from the 24
samples of the run, ``fix``, CBS, the ``ci`` filter, median centring, threshold calls and
``bintest``), with two changes for germline samples:

- the thresholds of the calls are those that CNVkit's documentation gives for germline
  samples, -1.1, -0.4, 0.3 and 0.7 (``call -m threshold -t=-1.1,-0.4,0.3,0.7``), in place
  of the defaults for tumours (-1.1, -0.25, 0.2, 0.7);
- the samples are of both sexes. As ``reference`` does without ``--male-reference``,
  CNVkit infers the sex of each sample from its X target and shifts the X of men by +1 in
  the reference; each sample is then called with the sex CNVkit infers for it. A segment
  is a call when its copy number is not the normal one: 2, or 1 on the X of a sample that
  CNVkit takes for a man.

Conditions: "CNVkit" (the calls of ``batch`` with the germline thresholds) and "CNVkit +
bintest" (with, as calls of one target, the significant bins of ``bintest`` outside the
called segments). Every call passes. Scoring is that of ``germline_panel_simulation.py``.

Usage:
    python benchmarks/cnvkit_germline_panel.py SERIES_DIR [--workers 4] [--rscript Rscript]

SERIES_DIR is the output directory of ``germline_panel_simulation.py``: its run
directories, ``panel_gc.fa.gz``, and the ``changes.tsv`` and ``false_calls.tsv`` of ifCNV 2
and ifCNV 0.2. CNVkit must be importable (``pip install cnvkit==0.9.14``) and CBS needs R
with DNAcopy. Writes ``cnvkit_changes.tsv``, ``cnvkit_false_calls.tsv`` and ``cnvkit.md``
in SERIES_DIR, and the CNVkit files of each run in its ``cnvkit`` subdirectory.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import logging
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cnvkit_tumour_panel as ck  # noqa: E402
import germline_panel_simulation as gp  # noqa: E402
import tumour_panel_simulation as tp  # noqa: E402

THRESHOLDS = (-1.1, -0.4, 0.3, 0.7)
CONDITIONS = ("CNVkit", "CNVkit + bintest")


def direction_class(log2: float) -> str:
    return "gain" if log2 > 0 else "loss"


def run_one(task: tuple) -> dict:
    directory, fasta, rscript, replicate = task
    logging.getLogger().setLevel(logging.ERROR)
    from cnvlib import fix, reference
    from skgenome import tabio

    panel = gp.load_panel()
    counts = pd.read_csv(directory / "counts.tsv", sep="\t", index_col=0)
    if list(counts.index) != list(panel["name"]):
        raise ValueError(f"{directory}: the counts are not in the order of the panel")
    truth = pd.read_csv(directory / "truth.tsv", sep="\t")
    samples = pd.read_csv(directory / "samples.tsv", sep="\t")
    names = list(counts.columns)
    work = directory / "cnvkit"
    work.mkdir(exist_ok=True)
    began = time.perf_counter()
    targets, antitargets = ck.write_coverages(panel, counts, work)
    ref = reference.do_reference(
        targets, antitargets, str(fasta), False, None, None,
        do_gc=True, do_edge=False, do_rmask=True, do_cluster=False,
    )  # fmt: skip
    tabio.write(ref, str(work / "reference.cnn"))
    dropped = panel.loc[fix.mask_bad_bins(ref).to_numpy(), "name"].tolist()
    spans: dict[str, list[dict]] = {condition: [] for condition in CONDITIONS}
    female = {}
    for i, sample in enumerate(names):
        _, _, final, hits, sex = ck.run_sample(
            targets[i], antitargets[i], ref, work, sample, rscript, [replicate, i], THRESHOLDS
        )
        female[sample] = bool(sex["is_sample_female"])
        plain = ck.call_spans(final, panel, sample, female[sample])
        spans["CNVkit"] += plain
        spans["CNVkit + bintest"] += plain + ck.bintest_spans(
            hits, plain, panel, sample, direction_class
        )
    seconds = time.perf_counter() - began
    on_x = (panel["chrom"] == "chrX").to_numpy()
    changes, false = [], []
    for condition in CONDITIONS:
        table = pd.DataFrame(spans[condition], columns=list(ck.SPAN_COLUMNS))
        found, _ = tp.score(truth, table, names)
        wrong = gp.false_calls(truth, table, names, on_x)
        found["tool"] = wrong["tool"] = condition
        changes.append(found)
        false.append(wrong)
    samples["inferred_sex"] = samples["sample"].map(lambda s: "woman" if female[s] else "man")
    changes_table = pd.concat(changes, ignore_index=True).merge(samples, on="sample")
    false_table = pd.concat(false, ignore_index=True).merge(samples, on="sample")
    for table in (changes_table, false_table):
        table["run"] = replicate
    return {"changes": changes_table, "false": false_table, "seconds": seconds,
            "dropped": dropped}  # fmt: skip


def report(changes: pd.DataFrame, false: pd.DataFrame, dropped: pd.Series, runs: int,
           seconds: pd.Series) -> str:  # fmt: skip
    lines = [
        "# CNVkit on the simulated germline panel",
        "",
        f"{runs} runs of {gp.SAMPLES} samples, the runs of the ifCNV 2 benchmark "
        "(`germline_panel_simulation.py`). CNVkit 0.9.14 as `cnvkit.py batch -m amplicon`, "
        "with a reference pooled from the run's samples and the germline thresholds of its "
        "documentation (see the docstring of `cnvkit_germline_panel.py`). Percentages are "
        "over changes.",
        "",
        "## Changes found",
        "",
        "PASS calls of the right direction cover at least half of the change. Every CNVkit "
        "call passes.",
        "",
    ]
    columns = {
        "ifCNV 2": ("ifCNV 2", "found_pass"),
        "ifCNV 2, any flag": ("ifCNV 2", "found_any"),
        "ifCNV 0.2": ("ifCNV 0.2", "found_pass"),
        "CNVkit": ("CNVkit", "found_pass"),
        "CNVkit + bintest": ("CNVkit + bintest", "found_pass"),
    }
    columns = {k: v for k, v in columns.items() if v[0] in set(changes["tool"])}
    lines += [tp.markdown(pd.DataFrame(gp.detection_rows(changes, columns))), ""]

    found = changes[changes["found_pass"] & (changes["tool"] == "CNVkit")]
    lines += [
        "## Copy number of the changes found by CNVkit",
        "",
        "Share of the changes found whose call has the true integer copy number (1 for a "
        "deletion, 3 for a duplication; the mosaic deletion of 1.5 copies is counted right "
        "with 1), and share with the exact bounds of the change.",
        "",
    ]
    rows = []
    for event in gp.EVENTS:
        own = found[found["event"] == event.name]
        expected = 1 if event.copies < 2 else 3
        right = own["class"] == ck.copy_class(expected)
        rows.append({"Event": event.name, "Found": len(own), "Copy number": tp.cell(right),
                     "Exact bounds": gp.share(own["exact"])})  # fmt: skip
    lines += [tp.markdown(pd.DataFrame(rows)), ""]
    lines += gp.false_tables(false)

    cnvkit = false[false["tool"] == "CNVkit"].drop_duplicates(["run", "sample"])
    agree = cnvkit["inferred_sex"] == cnvkit["sex"]
    by_sex = cnvkit.groupby("sex")["inferred_sex"].value_counts().unstack(fill_value=0)
    lines += [
        "## Sex that CNVkit infers",
        "",
        f"Right for {tp.cell(agree)} of the samples, from the X target alone (no Y target, "
        "no off-target bins). True sex in rows, inferred sex in columns:",
        "",
        tp.markdown(by_sex.reset_index().rename(columns={"sex": "True sex"})),
        "",
    ]
    counts = dropped.value_counts()
    always = sorted(counts.index[counts == runs])
    lines += [
        "## Targets CNVkit drops",
        "",
        f"`fix` drops {len(always)} targets in every run (GC outside 0.3-0.7): "
        + ", ".join(always)
        + ".",
        "",
        "## Time",
        "",
        f"CNVkit: median {seconds.median():.0f} s per run of {gp.SAMPLES} samples.",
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
    changes.to_csv(args.series / "cnvkit_changes.tsv", sep="\t", index=False)
    false.to_csv(args.series / "cnvkit_false_calls.tsv", sep="\t", index=False)
    done = {int(d.name[3:]) for d in directories}
    ifcnv_changes = pd.read_csv(args.series / "changes.tsv", sep="\t")
    ifcnv_false = pd.read_csv(args.series / "false_calls.tsv", sep="\t")
    text = report(
        pd.concat([ifcnv_changes[ifcnv_changes["run"].isin(done)], changes], ignore_index=True),
        pd.concat([ifcnv_false[ifcnv_false["run"].isin(done)], false], ignore_index=True),
        pd.Series([name for r in results for name in r["dropped"]]),
        len(directories),
        pd.Series([r["seconds"] for r in results]),
    )
    (args.series / "cnvkit.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
