"""CNVkit at the false-call rate of ifCNV 2, on the simulated panels.

At its defaults, CNVkit makes far more false calls than ifCNV 2 (``cnvkit_tumour_panel.py``,
``cnvkit_germline_panel.py``), so that their detection rates are not read at the same error.
This script keeps a CNVkit call (the ``.call.cns`` of ``batch``; "no purity" for the tumour
panel) only when a score of its segment reaches a threshold, for two scores:

- ``p_ttest``: the p-value of the one-sample t-test of the log2 ratios of the segment's bins
  against 0 (``segmetrics --t-test``), as −log10 p. It is undefined for a segment of one
  bin, which is then kept only without a threshold. It favours long segments.
- ``|log2|``: the absolute log2 ratio of the segment, as raising the thresholds of
  ``call`` would. It favours large changes, whatever their length.

For each score, two readings:

- a grid of thresholds;
- the matched threshold: the weakest that leaves CNVkit no more false calls per sample
  than ifCNV 2 (with the pathologist's purity for the tumour panel). A call is false when
  it covers no true change of its direction in its sample, whatever the other calls, so
  that the false calls kept by a threshold are those whose score reaches it.

Scoring is that of ``tumour_panel_simulation.py``. The matched threshold is chosen on the
runs it is evaluated on, which favours CNVkit a little. On the germline panel, the target of
chromosome X is left out (its calls, its changes and the false calls of ifCNV 2 on it): its
normal copy number depends on the sex that CNVkit infers.

Usage:
    python benchmarks/cnvkit_operating_point.py SERIES_DIR [SERIES_DIR ...]

SERIES_DIR is a directory on which ``tumour_panel_simulation.py`` and
``cnvkit_tumour_panel.py``, or ``germline_panel_simulation.py`` and
``cnvkit_germline_panel.py``, were run. Writes ``cnvkit_operating_point.md`` in it.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tumour_panel_simulation as tp  # noqa: E402

# Grids of thresholds on each score (larger is stronger); 0 keeps every call.
GRIDS = {
    "p_ttest": (0.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0, 20.0),
    "|log2|": (0.0, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0),
}


def spans(path: Path, panel: pd.DataFrame, sample: str) -> list[dict]:
    """Calls of one ``.call.cns``: segments whose copy number is not 2, with their scores
    (``p_ttest`` as −log10 p, −inf for a segment of one bin)."""
    table = pd.read_csv(path, sep="\t")
    chrom = panel["chrom"].to_numpy()
    start = panel["start"].to_numpy()
    end = panel["end"].to_numpy()
    rows = []
    for row in table.itertuples():
        if int(row.cn) == 2:
            continue
        inside = np.flatnonzero((chrom == row.chromosome) & (start >= row.start) & (end <= row.end))
        if not len(inside) or row.chromosome in ("chrX", "X"):
            continue
        p = float(row.p_ttest)
        rows.append(
            {
                "sample": sample,
                "first": int(inside[0]),
                "last": int(inside[-1]),
                "direction": "gain" if int(row.cn) > 2 else "loss",
                "class": "",
                "copy_number": float(2 * 2**row.log2),
                "flags": "",
                "pass": True,
                "pon_member": False,
                "p_ttest": -math.log10(max(p, 1e-300)) if np.isfinite(p) else -math.inf,
                "|log2|": abs(float(row.log2)),
            }
        )
    return rows


def is_false(call: dict, truth: pd.DataFrame) -> bool:
    """The rule of ``tp.score``: no true change of the call's direction, in its sample,
    overlaps it."""
    own = truth[(truth["sample"] == call["sample"]) & (truth["direction"] == call["direction"])]
    return not ((own["first"] <= call["last"]) & (own["last"] >= call["first"])).any()


def load(series: Path) -> list[tuple[str, pd.DataFrame, list[str], pd.DataFrame]]:
    """Per run: its name, truth, samples and CNVkit calls (with their scores and
    ``false``)."""
    runs = []
    for directory in sorted(series.glob("run*")):
        panel = pd.read_csv(
            directory / "targets.bed", sep="\t", header=None, usecols=[0, 1, 2, 3],
            names=["chrom", "start", "end", "name"],
        )  # fmt: skip
        on_x = set(np.flatnonzero(panel["chrom"].isin(["chrX", "X"]).to_numpy()))
        truth = pd.read_csv(directory / "truth.tsv", sep="\t")
        truth = truth[~truth["first"].isin(on_x)]
        samples = list(pd.read_csv(directory / "counts.tsv", sep="\t", index_col=0, nrows=0))
        calls = []
        for sample in samples:
            calls += spans(directory / "cnvkit" / f"{sample}.call.cns", panel, sample)
        table = pd.DataFrame(calls)
        table["false"] = [is_false(c, truth) for c in calls]
        runs.append((directory.name, truth, samples, table))
    return runs


def evaluate(runs, score: str, threshold: float) -> tuple[pd.DataFrame, pd.DataFrame]:
    changes, false = [], []
    for name, truth, samples, table in runs:
        kept = table if threshold <= 0 else table[table[score] >= threshold]
        found, wrong = tp.score(truth, kept.drop(columns=[*GRIDS, "false"]), samples)
        found["run"] = wrong["run"] = name
        changes.append(found)
        false.append(wrong)
    return pd.concat(changes, ignore_index=True), pd.concat(false, ignore_index=True)


def matched_threshold(runs, score: str, rate: float) -> float:
    """Weakest threshold on ``score`` that keeps at most ``rate`` false calls per sample."""
    samples = sum(len(s) for _, _, s, _ in runs)
    values = np.concatenate([t.loc[t["false"], score].to_numpy() for _, _, _, t in runs])
    values = np.sort(values[np.isfinite(values)])[::-1]
    allowed = math.floor(rate * samples)
    if allowed >= len(values):
        return 0.0
    if allowed == 0:
        return float(np.nextafter(values[0], math.inf))
    # Keep the `allowed` strongest false calls, and none that ties with the next one.
    edge = values[allowed - 1]
    return float(edge if edge > values[allowed] else np.nextafter(edge, math.inf))


def label(score: str, threshold: float, matched: bool = False) -> str:
    if threshold <= 0:
        text = "none"
    elif score == "p_ttest":
        text = f"p ≤ {10**-threshold:.1e}"
    else:
        bound = f"{threshold:.3f}" if matched else f"{threshold:.2f}"
        text = f"\\|log2\\| ≥ {bound}"  # escaped: the label goes in table cells
    return text + (" (matched)" if matched and threshold > 0 else "")


def reference(table: pd.DataFrame) -> tuple[pd.DataFrame, str]:
    """Rows of ifCNV 2 to compare with: the pathologist's purity (tumour panel), or the
    tool ifCNV 2 (germline panel)."""
    if "condition" in table and (table["condition"] == "pathologist").any():
        return table[table["condition"] == "pathologist"], "ifCNV 2, pathologist's purity"
    return table[table["tool"] == "ifCNV 2"], "ifCNV 2"


def report(series: Path, runs) -> str:
    ifcnv_changes, _ = reference(pd.read_csv(series / "changes.tsv", sep="\t"))
    own, name = reference(pd.read_csv(series / "false_calls.tsv", sep="\t"))
    column = "false_autosomes" if "false_autosomes" in own else "false_calls"
    rate = own[column].mean()
    kept = {e for _, truth, _, _ in runs for e in truth["event"]}
    ref = ifcnv_changes[ifcnv_changes["event"].isin(kept)]
    events = list(dict.fromkeys(ref["event"]))
    matched = {score: matched_threshold(runs, score, rate) for score in GRIDS}
    results = {
        score: {t: evaluate(runs, score, t) for t in sorted({*grid, matched[score]})}
        for score, grid in GRIDS.items()
    }
    lines = [
        "# CNVkit at the false-call rate of ifCNV 2",
        "",
        f"{len(runs)} simulated runs. CNVkit calls are kept when a score of their segment "
        "reaches a threshold (see the docstring of `cnvkit_operating_point.py`). "
        f"{name}: {rate:.3f} false calls per sample ({(own[column] > 0).mean():.0%} of the "
        "samples with any).",
        "",
        "## Changes found at the matched thresholds",
        "",
        "Share of the runs. Matched: the weakest threshold that leaves CNVkit no more false "
        "calls per sample than ifCNV 2.",
        "",
        "| Event | ifCNV 2 | CNVkit, no threshold | "
        + " | ".join(f"CNVkit, {label(s, matched[s], True)}" for s in GRIDS)
        + " |",
        "|---|---|---|" + "---|" * len(GRIDS),
    ]
    for event in events:
        values = [ref.loc[ref["event"] == event, "found_pass"].mean()]
        found = results["p_ttest"][0.0][0]
        values.append(found.loc[found["event"] == event, "found_pass"].mean())
        for score in GRIDS:
            found = results[score][matched[score]][0]
            values.append(found.loc[found["event"] == event, "found_pass"].mean())
        lines.append(f"| {event} | " + " | ".join(f"{v:.0%}" for v in values) + " |")
    for score in GRIDS:
        grid = sorted(results[score])
        lines += [
            "",
            f"## Threshold on {score}",
            "",
            "| | " + " | ".join(label(score, t, t == matched[score]) for t in grid) + " |",
            "|---|" + "---|" * len(grid),
        ]
        wrong = [results[score][t][1]["false_calls"] for t in grid]
        lines.append(
            "| False calls per sample | " + " | ".join(f"{w.mean():.3f}" for w in wrong) + " |"
        )
        lines.append(
            "| Samples with any | " + " | ".join(f"{(w > 0).mean():.0%}" for w in wrong) + " |"
        )
        for event in events:
            cells = []
            for t in grid:
                found = results[score][t][0]
                cells.append(f"{found.loc[found['event'] == event, 'found_pass'].mean():.0%}")
            lines.append(f"| {event} | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("series", nargs="+", type=Path)
    args = parser.parse_args(argv)
    for series in args.series:
        text = report(series, load(series))
        (series / "cnvkit_operating_point.md").write_text(text)
        print(text)


if __name__ == "__main__":
    main()
