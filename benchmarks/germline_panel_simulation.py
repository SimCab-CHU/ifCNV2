"""Simulated germline panel: 24 samples, 31 ALS genes, one target per coding exon.

Each run of the simulation is a sequencing run of 24 samples (12 women and 12 men) on the
445 targets of ``data/als_panel_hg38.tsv``, of which 5 to 7 samples carry a known
copy-number change. ``ifcnv call`` (germline profile, with its limits of detection) is run
on it, and ifCNV 0.2 on the same counts when its source is given (``--v1``).

Counts. Those of ``tumour_panel_simulation.py``: Poisson-lognormal, with the noise
parameters measured on the example run of ifCNV 0.2 (target noise, its correlation along
genes, gene offsets, capture efficiencies, depths, GC curves, and three samples of each run
with a noise factor between 2 and 3); ``--noise-scale`` multiplies the noise of targets
and the SD of gene offsets, as in ``tumour_panel_simulation.py``: that of the example run,
an amplicon panel, may be higher than that of a capture panel. The mean count of a target
is proportional to its copy number: 2 on autosomes and on the X of women, 1 on the X of
men. A change present in a share f of the cells (a mosaic) gives f c + (1 - f) n copies,
c being the copy number of the cells that carry it and n the normal one.

Events. Fourteen kinds of change (``EVENTS``), most of them hard to call: whole small
genes, single exons, duplications (log2 ratio 0.58 against -1 for a deletion), an exon at
the end of a gene, the exon of highest GC of the panel, a mosaic, a change in a noisy
sample, a deletion shared by three samples of the run (relatives, or a founder variant),
and a deletion of the only X gene in a woman. Each run has five kinds, in turn (run r has
kinds 5r to 5r + 4, modulo 14), so that each kind is in 5 runs of 14; each is in one
sample, except the shared deletion, in three. The carrier of the change in a noisy sample
is one of the three noisy samples of the run, with a noise factor of 2.5.

Scoring. That of ``tumour_panel_simulation.py``: a true change is found when calls of its
direction, from its sample, cover at least half of its targets; ``PASS`` calls have no
flag that becomes a VCF filter; a call that covers no true change of its direction is a
false call. False calls on the X target are counted apart: men and women are compared on
it unless ifCNV 2 forms X dosage groups, which it does from three X targets (section 7 of
``docs/design.md``); the panel has one.

Limits of detection. For changes of one exon, the probability of a call that ``lod.tsv``
gives at the changed exon of the carrier (``power_del`` or ``power_dup``) is set against
how often the change was called. In the samples without a change, the share of exons whose
probability reaches 95 % (``--lod-level``) and the share whose status is ``negative``.

Usage:
    python benchmarks/germline_panel_simulation.py OUTPUT_DIR [--runs 140] [--seed 1]
        [--workers 4] [--v1 PATH_TO_IFCNV_0.2] [--noise-scale 1]
"""

from __future__ import annotations

import argparse
import concurrent.futures
import math
import os
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tumour_panel_simulation as tp  # noqa: E402

PANEL = Path(__file__).with_name("data") / "als_panel_hg38.tsv"
SAMPLES = 24
KINDS_PER_RUN = 5
LOD_LEVEL = 0.95
LOD_KEPT = ("run", "sample", "carrier", "k", "gene", "chrom", "first_target", "power_del",
            "power_dup", "status_del", "status_dup")  # fmt: skip


@dataclass(frozen=True)
class Event:
    """A kind of copy-number change. ``selector`` is one of those of
    ``tumour_panel_simulation.select``; the same targets change in every carrier."""

    name: str
    selector: str
    copies: int
    fraction: float = 1.0
    carriers: int = 1
    woman: bool = False
    noise_factor: float | None = None


EVENTS = (
    Event("ALS2 deletion of 10 exons", "random:ALS2:10", 1),
    Event("SOD1 deletion, whole gene", "gene:SOD1", 1),
    Event("SOD1 duplication, whole gene", "gene:SOD1", 3),
    Event("PFN1 duplication, whole gene", "gene:PFN1", 3),
    Event("ANG deletion, gene of one exon", "gene:ANG", 1),
    Event("TBK1 deletion of 1 exon", "random:TBK1:1", 1),
    Event("OPTN duplication of 1 exon", "random:OPTN:1", 3),
    Event("SPG11 duplication of 2 exons", "random:SPG11:2", 3),
    Event("KIF5A deletion of its last 2 exons", "exons:KIF5A:E27-E28", 1),
    Event("CHCHD10 deletion of exon 1 (GC 0.78)", "exons:CHCHD10:E1-E1", 1),
    Event("TARDBP deletion in 50 % of cells", "gene:TARDBP", 1, fraction=0.5),
    Event("VCP deletion of 3 exons, noisy sample", "random:VCP:3", 1, noise_factor=2.5),
    Event("SETX deletion of 2 exons, in 3 samples", "random:SETX:2", 1, carriers=3),
    Event("UBQLN2 deletion in a woman (X)", "gene:UBQLN2", 1, woman=True),
)


def load_panel() -> pd.DataFrame:
    return tp.load_panel(PANEL)


def kinds_of_run(replicate: int) -> list[int]:
    return [(KINDS_PER_RUN * replicate + i) % len(EVENTS) for i in range(KINDS_PER_RUN)]


def germline_class(copies: float, normal: float) -> str:
    """The state ifCNV 2 should give: that of the nearest integer copy number, a change
    that rounds to the normal one (a mosaic) taking the direction of its change."""
    cn = math.floor(copies + 0.5)
    if cn == 0:
        return "deep_deletion"
    if cn < normal or (cn == normal and copies < normal):
        return "loss"
    if cn < 2 * normal or cn == normal:
        return "gain"
    return "amplification"


def simulate(
    panel: pd.DataFrame, rng: np.random.Generator, kinds: list[int], noise_scale: float = 1.0
) -> dict:
    """One run: counts and the true changes. The carriers are drawn first, those of the
    kinds with a constraint (noise, sex, several carriers) before the others."""
    n = len(panel)
    names = [f"S{j + 1:02d}" for j in range(SAMPLES)]
    woman = np.zeros(SAMPLES, dtype=bool)
    woman[rng.permutation(SAMPLES)[: SAMPLES // 2]] = True
    k = np.exp(rng.normal(0, tp.K_LOG_SD, SAMPLES))
    noisy = rng.choice(SAMPLES, tp.NOISY_SAMPLES, replace=False)
    k[noisy] = rng.uniform(*tp.NOISY_K, tp.NOISY_SAMPLES)

    on_x = (panel["chrom"] == "chrX").to_numpy()
    normal = np.where(on_x[:, None] & ~woman[None, :], 1.0, 2.0)
    copies = normal.copy()
    free = [int(j) for j in rng.permutation(SAMPLES)]
    order = sorted(
        kinds,
        key=lambda i: (
            -((EVENTS[i].noise_factor is not None) + EVENTS[i].woman + (EVENTS[i].carriers > 1))
        ),
    )
    truth = []
    for kind in order:
        event = EVENTS[kind]
        rows = tp.select(panel, event.selector, rng)
        eligible = [
            j
            for j in free
            if (woman[j] or not event.woman) and (event.noise_factor is None or j in noisy)
        ]
        if len(eligible) < event.carriers:
            raise RuntimeError(f"no carrier for {event.name}")
        for j in eligible[: event.carriers]:
            free.remove(j)
            if event.noise_factor is not None:
                k[j] = event.noise_factor
            copies[rows, j] = event.fraction * event.copies + (1 - event.fraction) * normal[rows, j]
            level, base = float(copies[rows[0], j]), float(normal[rows[0], j])
            truth.append(
                {
                    "sample": names[j],
                    "event": event.name,
                    "kind": kind,
                    "first": int(rows[0]),
                    "last": int(rows[-1]),
                    "targets": len(rows),
                    "direction": "gain" if level > base else "loss",
                    "copy_number": level,
                    "normal_copies": base,
                    "expected_class": germline_class(level, base),
                }
            )

    length = (panel["end"] - panel["start"]).to_numpy(dtype=float)
    weight = (length + tp.READ_LENGTH) * np.exp(rng.normal(0, tp.CAPTURE_LOG_SD, n))
    weight /= weight.sum()
    depth = tp.READS_PER_TARGET * n * np.exp(rng.normal(0, tp.DEPTH_LOG_SD, SAMPLES))
    sigma = noise_scale * tp.NOISE_MEDIAN * np.exp(rng.normal(0, tp.NOISE_LOG_SD, n))
    signal = np.zeros((n, SAMPLES))
    for _, rows in panel.groupby("gene", sort=False).indices.items():
        tau = noise_scale * tp.TAU_MEDIAN * math.exp(rng.normal(0, tp.TAU_LOG_SD))
        offset = rng.normal(0, tau, SAMPLES)
        signal[rows] = offset + sigma[rows, None] * tp.ar1(rng, len(rows), SAMPLES, tp.RHO)
    signal *= k
    gc = panel["gc"].to_numpy()
    curvature = rng.uniform(*tp.GC_CURVATURE, SAMPLES)
    mode = rng.uniform(*tp.GC_MODE, SAMPLES)
    signal += -curvature * (gc[:, None] - mode) ** 2
    mean = depth * weight[:, None] * np.exp2(signal) * copies / 2
    counts = rng.poisson(mean)
    samples = pd.DataFrame({"sample": names, "sex": np.where(woman, "woman", "man"), "k": k})
    carriers = {t["sample"] for t in truth}
    samples["carrier"] = samples["sample"].isin(carriers)
    return {
        "names": names,
        "counts": pd.DataFrame(counts, index=panel["name"], columns=names),
        "samples": samples,
        "truth": pd.DataFrame(truth),
    }


# --- tools ------------------------------------------------------------------------------


def write_inputs(directory: Path, panel: pd.DataFrame, run: dict) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    run["counts"].rename_axis(None).to_csv(directory / "counts.tsv", sep="\t")
    panel[["chrom", "start", "end", "name"]].to_csv(
        directory / "targets.bed", sep="\t", header=False, index=False
    )
    run["truth"].to_csv(directory / "truth.tsv", sep="\t", index=False)
    run["samples"].to_csv(directory / "samples.tsv", sep="\t", index=False)


def run_ifcnv(directory: Path, fasta: Path, seed: int):
    out = directory / "ifcnv2"
    command = [
        sys.executable, "-m", "ifcnv", "call",
        "-c", str(directory / "counts.tsv"),
        "-b", str(directory / "targets.bed"),
        "-o", str(out),
        "--exon-field", "1",
        "--genome", "hg38",
        "--profile", "germline",
        "--fasta", str(fasta),
        "--lod-level", str(LOD_LEVEL),
        "--seed", str(seed),
        "--no-vcf", "--no-report", "-q",
    ]  # fmt: skip
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    began = time.perf_counter()
    subprocess.run(command, check=True, env=env, capture_output=True, text=True)
    seconds = time.perf_counter() - began
    calls = pd.read_csv(out / "calls.tsv", sep="\t", keep_default_na=False)
    pon = pd.read_csv(out / "pon.tsv", sep="\t")[["sample", "in_pon", "noise_factor", "x_group"]]
    status = pd.read_csv(out / "qc_samples.tsv", sep="\t")[["sample", "status"]]
    lod = pd.read_csv(out / "lod.tsv", sep="\t", keep_default_na=False, na_values=[""])
    noise = pd.read_csv(out / "noise_targets.tsv", sep="\t")
    on_x = noise["chrom"] == "chrX"
    x_noise = noise.loc[on_x, ["name", "group", "sd", "hypervariable"]].assign(
        autosome_sd=noise.loc[~on_x, "sd"].median()
    )
    return calls, seconds, status.merge(pon, on="sample", how="left"), lod, x_noise


def false_calls(truth: pd.DataFrame, spans: pd.DataFrame, samples: list[str], on_x):
    """PASS calls that cover no true change of their direction, per sample, on the
    autosomes and on X."""
    changes = truth.to_dict("records")
    counts = {sample: [0, 0] for sample in samples}
    for call in spans.to_dict("records"):
        if not call["pass"]:
            continue
        hit = any(
            t["sample"] == call["sample"]
            and t["direction"] == call["direction"]
            and t["first"] <= call["last"]
            and t["last"] >= call["first"]
            for t in changes
        )
        if not hit:
            counts[call["sample"]][int(on_x[call["first"]])] += 1
    return pd.DataFrame(
        [
            {"sample": s, "false_calls": a + x, "false_autosomes": a, "false_x": x}
            for s, (a, x) in counts.items()
        ]
    )


def predicted_power(truth: pd.DataFrame, lod: pd.DataFrame, panel: pd.DataFrame) -> np.ndarray:
    """For each true change of one exon, the probability of a call that lod.tsv gives at
    the exon of its sample; NaN for the others."""
    names = panel["name"].to_numpy()
    table = lod.set_index(["sample", "first_target"])
    values = []
    for change in truth.itertuples():
        key = (change.sample, names[change.first])
        if change.first != change.last or key not in table.index:
            values.append(np.nan)
            continue
        column = "power_del" if change.direction == "loss" else "power_dup"
        values.append(float(table.loc[key, column]))
    return np.array(values, dtype=float)


def run_one(task: tuple) -> dict:
    replicate, seed, output, fasta, v1_path, noise_scale = task
    panel = load_panel()
    rng = np.random.default_rng([seed, replicate])
    run = simulate(panel, rng, kinds_of_run(replicate), noise_scale)
    directory = output / f"run{replicate:03d}"
    write_inputs(directory, panel, run)
    truth, samples = run["truth"], run["samples"]
    on_x = (panel["chrom"] == "chrX").to_numpy()
    calls, seconds, pon, lod, x_noise = run_ifcnv(directory, fasta, seed + replicate)
    times = {"ifCNV 2": seconds}
    found, _ = tp.score(truth, tp.ifcnv_spans(calls, panel), run["names"])
    found["predicted"] = predicted_power(truth, lod, panel)
    found["intermediate"] = [
        "intermediate" in flags.split(",") for flags in found["flags"].fillna("")
    ]
    wrong = false_calls(truth, tp.ifcnv_spans(calls, panel), run["names"], on_x)
    found["tool"] = wrong["tool"] = "ifCNV 2"
    changes, false = [found], [wrong]
    if v1_path is not None:
        began = time.perf_counter()
        found_v1 = tp.run_v1(tp.load_v1(v1_path), run["counts"], seed * 1000 + replicate)
        times["ifCNV 0.2"] = time.perf_counter() - began
        spans = tp.v1_spans(found_v1, panel)
        found, _ = tp.score(truth, spans, run["names"])
        wrong = false_calls(truth, spans, run["names"], on_x)
        found["tool"] = wrong["tool"] = "ifCNV 0.2"
        changes.append(found)
        false.append(wrong)
    lod = lod.merge(samples[["sample", "carrier", "k"]], on="sample")
    lod["run"] = replicate
    changes_table = pd.concat(changes, ignore_index=True)
    false_table = pd.concat(false, ignore_index=True)
    for table in (changes_table, false_table):
        table["run"] = replicate
    samples = samples.merge(pon, on="sample", how="left")
    return {
        "changes": changes_table.merge(samples, on="sample"),
        "false": false_table.merge(samples, on="sample"),
        "lod": lod[list(LOD_KEPT)],
        "x_noise": x_noise.assign(run=replicate),
        "seconds": times,
    }


# --- report -----------------------------------------------------------------------------


def share(values: pd.Series) -> str:
    return tp.cell(values.astype(bool))


def report(results: list[dict], runs: int, seed: int, seconds: float, noise_scale: float) -> str:
    changes = pd.concat([r["changes"] for r in results], ignore_index=True)
    false = pd.concat([r["false"] for r in results], ignore_index=True)
    lod = pd.concat([r["lod"] for r in results], ignore_index=True)
    times = pd.DataFrame([r["seconds"] for r in results])
    x_noise = pd.concat([r["x_noise"] for r in results], ignore_index=True)
    return report_tables(changes, false, lod, x_noise, runs, seed, seconds, times, noise_scale)


def detection_rows(changes: pd.DataFrame, columns: dict[str, tuple[str, str]]) -> list[dict]:
    """One row per kind of change: its targets, how many changes, and for each column a
    tool and a measure (``found_pass`` or ``found_any``)."""
    rows = []
    for event in EVENTS:
        own = changes[changes["event"] == event.name]
        first = own[own["tool"] == own["tool"].iloc[0]]
        row = {"Event": event.name, "Targets": int(first["targets"].median()),
               "Changes": len(first)}  # fmt: skip
        for label, (tool, measure) in columns.items():
            row[label] = tp.cell(own.loc[own["tool"] == tool, measure])
        rows.append(row)
    return rows


def report_tables(changes, false, lod, x_noise, runs, seed, seconds, times, noise_scale) -> str:
    ifcnv = changes[changes["tool"] == "ifCNV 2"]
    panel = load_panel()
    lines = [
        "# Simulated germline panel (ALS)",
        "",
        f"{runs} runs of {SAMPLES} samples (12 women, 12 men) on {len(panel)} targets "
        f"(31 genes; seed {seed}, noise scale {noise_scale:g}), {seconds / 60:.1f} min. "
        f"Each run has {KINDS_PER_RUN} "
        f"of the {len(EVENTS)} kinds of change, in turn: each kind is in "
        f"{runs * KINDS_PER_RUN / len(EVENTS):.0f} runs or so, in one sample (three for "
        "the shared deletion). Percentages are over changes.",
        "",
        "## Changes found",
        "",
        "Calls of the right direction cover at least half of the change: PASS calls, or "
        "calls with any flag.",
        "",
    ]
    columns = {"ifCNV 2": ("ifCNV 2", "found_pass"), "ifCNV 2, any flag": ("ifCNV 2", "found_any")}
    if "ifCNV 0.2" in set(changes["tool"]):
        columns["ifCNV 0.2"] = ("ifCNV 0.2", "found_pass")
    lines += [tp.markdown(pd.DataFrame(detection_rows(changes, columns))), ""]

    found = ifcnv[ifcnv["found_pass"]]
    lines += [
        "## State and copy number of the changes found (ifCNV 2)",
        "",
        "Share of the changes found (PASS) with the expected state (that of the nearest "
        "integer copy number; loss for the mosaic deletion of 1.5 copies) and with the flag "
        "`intermediate`; median absolute error of the copy number; share with the exact "
        "bounds of the change.",
        "",
    ]
    rows = []
    for event in EVENTS:
        own = found[found["event"] == event.name]
        error = (own["called_copy_number"].astype(float) - own["copy_number"]).abs()
        rows.append(
            {
                "Event": event.name,
                "Copies": f"{ifcnv.loc[ifcnv['event'] == event.name, 'copy_number'].median():g}",
                "Found": len(own),
                "Expected state": tp.cell(own["class"] == own["expected_class"]),
                "Intermediate": share(own["intermediate"]),
                "Copy number error": "–" if own.empty else f"{error.median():.2f}",
                "Exact bounds": share(own["exact"]),
            }
        )
    lines += [tp.markdown(pd.DataFrame(rows)), ""]

    lines += [
        "## Changes lost to filters (ifCNV 2)",
        "",
        "Changes found by calls with a flag but not by PASS calls, with the flags of the "
        "calls over them.",
        "",
    ]
    lost = ifcnv[ifcnv["found_any"] & ~ifcnv["found_pass"]]
    table = lost.groupby(["event", "flags"]).size().rename("changes").reset_index()
    lines += [tp.markdown(table) if len(table) else "None.", ""]

    lines += lod_tables(ifcnv, lod)
    lines += false_tables(false)
    lines += x_section(false, x_noise, panel)
    medians = ", ".join(f"{c} {times[c].median():.1f} s" for c in times.columns)
    lines += ["## Time", "", f"Median time per run: {medians}.", ""]
    return "\n".join(lines)


def x_section(false: pd.DataFrame, x_noise: pd.DataFrame, panel: pd.DataFrame) -> list[str]:
    """How ifCNV 2 compared the samples on X: its X dosage groups and the noise it gave
    the X targets."""
    groups = false.loc[false["tool"] == "ifCNV 2", "x_group"].value_counts()
    names = panel.loc[panel["chrom"] == "chrX", "name"].tolist()
    text = (
        f"The panel has {len(names)} X target{'' if len(names) == 1 else 's'} "
        f"({', '.join(names)}). X dosage groups of "
        f"ifCNV 2 (`x_group` of `pon.tsv`), over the {groups.sum()} samples: "
        + ", ".join(f"`{g}` {n}" for g, n in groups.items())
        + "."
    )
    if list(groups.index) == ["all"]:
        text += (
            " Men and women are then compared on X: the SD that ifCNV 2 gives an X target "
            f"is {x_noise['sd'].median():.2f} (median over runs; "
            f"{x_noise['sd'].min():.2f}-{x_noise['sd'].max():.2f}), that of a mixture of one "
            "and two copies, against "
            f"{x_noise['autosome_sd'].median():.2f} for the targets of the autosomes; "
            f"flagged hypervariable in {share(x_noise['hypervariable'])} of the runs."
        )
    return ["## X chromosome", "", text, ""]


def lod_tables(ifcnv: pd.DataFrame, lod: pd.DataFrame) -> list[str]:
    single = ifcnv[ifcnv["predicted"].notna()].copy()
    lines = [
        "## Limits of detection: predicted against observed (ifCNV 2)",
        "",
        "Changes of one exon: mean probability of a call that `lod.tsv` gives at the exon "
        "of the carrier, against the share of changes found (calls with any flag, which is "
        "what the probability is of; PASS in brackets).",
        "",
    ]
    rows = []
    for event in EVENTS:
        own = single[single["event"] == event.name]
        if own.empty:
            continue
        rows.append(
            {
                "Event": event.name,
                "Changes": len(own),
                "Predicted": f"{100 * own['predicted'].mean():.0f} %",
                "Found": f"{tp.cell(own['found_any'])} ({tp.cell(own['found_pass'])})",
            }
        )
    lines += [tp.markdown(pd.DataFrame(rows)), ""]
    edges = [0, 0.2, 0.5, 0.8, 0.95, 1.0001]
    labels = ["< 0.2", "0.2-0.5", "0.5-0.8", "0.8-0.95", ">= 0.95"]
    single["bin"] = pd.cut(single["predicted"], edges, labels=labels, right=False)
    rows = []
    for label in labels:
        own = single[single["bin"] == label]
        rows.append(
            {
                "Predicted": label,
                "Changes": len(own),
                "Mean predicted": "–" if own.empty else f"{own['predicted'].mean():.2f}",
                "Found": tp.cell(own["found_any"]),
            }
        )
    lines += ["All changes of one exon, by predicted probability:", "",
              tp.markdown(pd.DataFrame(rows)), ""]  # fmt: skip

    null = lod[~lod["carrier"] & (lod["chrom"] != "chrX")].copy()
    null["noisy"] = null["k"] >= 2
    lines += [
        "## Limits of detection in the samples without a change (ifCNV 2)",
        "",
        "Exons of the autosomes: share whose probability of a call reaches "
        f"{100 * LOD_LEVEL:.0f} % for a deletion and a duplication of one copy, and share "
        "whose status is `negative` (no call, normal copy number favoured 10 to 1, "
        "probability reached). Noisy: simulated noise factor of 2 or more.",
        "",
    ]
    rows = []
    for label, part in (("All", null), ("Not noisy", null[~null["noisy"]]),
                        ("Noisy", null[null["noisy"]])):  # fmt: skip
        rows.append(
            {
                "Samples": label,
                "Exons": len(part),
                "Deletion reached": share(part["power_del"] >= LOD_LEVEL),
                "Duplication reached": share(part["power_dup"] >= LOD_LEVEL),
                "Deletion negative": share(part["status_del"] == "negative"),
                "Duplication negative": share(part["status_dup"] == "negative"),
                "Suggestive": share(
                    (part["status_del"] == "suggestive") | (part["status_dup"] == "suggestive")
                ),
            }
        )
    lines += [tp.markdown(pd.DataFrame(rows)), ""]
    quiet = null[~null["noisy"]]
    rows = []
    for gene, part in quiet.groupby("gene", sort=False):
        rows.append(
            {
                "Gene": gene,
                "Exons": part["first_target"].nunique(),
                "Deletion reached": share(part["power_del"] >= LOD_LEVEL),
                "Duplication reached": share(part["power_dup"] >= LOD_LEVEL),
                "Median, deletion": f"{part['power_del'].median():.2f}",
                "Median, duplication": f"{part['power_dup'].median():.2f}",
            }
        )
    lines += ["By gene, samples that are not noisy:", "", tp.markdown(pd.DataFrame(rows)), ""]
    return lines


def false_tables(false: pd.DataFrame) -> list[str]:
    false = false.assign(noisy=false["k"] >= 2)
    lines = [
        "## False calls (PASS)",
        "",
        "Calls that cover no true change of their direction, per sample: on the autosomes "
        "(all samples, carriers of a change or not; samples that are not noisy; noisy "
        "samples), and on the X target (women, men).",
        "",
    ]
    rows = []
    for tool in dict.fromkeys(false["tool"]):
        own = false[false["tool"] == tool]
        rows.append(
            {
                "Tool": tool,
                "Autosomes": f"{own['false_autosomes'].mean():.3f}",
                "Samples with any": tp.cell(own["false_autosomes"] > 0),
                "Not noisy": f"{own.loc[~own['noisy'], 'false_autosomes'].mean():.3f}",
                "Noisy": f"{own.loc[own['noisy'], 'false_autosomes'].mean():.3f}",
                "X, women": f"{own.loc[own['sex'] == 'woman', 'false_x'].mean():.3f}",
                "X, men": f"{own.loc[own['sex'] == 'man', 'false_x'].mean():.3f}",
            }
        )
    return [*lines, tp.markdown(pd.DataFrame(rows)), ""]


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", type=Path)
    parser.add_argument("--runs", type=int, default=140)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--v1", type=Path, default=None, help="source of ifCNV 0.2")
    parser.add_argument(
        "--noise-scale", type=float, default=1.0, help="factor on the noise of targets and genes"
    )
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    fasta = args.output / "panel_gc.fa.gz"
    if not Path(f"{fasta}.fai").exists():
        tp.write_fasta(load_panel(), fasta)
    tasks = [
        (r, args.seed, args.output, fasta, args.v1, args.noise_scale) for r in range(args.runs)
    ]
    began = time.perf_counter()
    with concurrent.futures.ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(run_one, tasks))
    pd.concat([r["changes"] for r in results]).to_csv(
        args.output / "changes.tsv", sep="\t", index=False
    )
    pd.concat([r["false"] for r in results]).to_csv(
        args.output / "false_calls.tsv", sep="\t", index=False
    )
    pd.concat([r["lod"] for r in results]).to_csv(args.output / "lod.tsv", sep="\t", index=False)
    text = report(results, args.runs, args.seed, time.perf_counter() - began, args.noise_scale)
    (args.output / "germline_panel.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
