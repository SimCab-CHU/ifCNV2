"""Simulated tumour panel: 24 tumour samples, 30 genes, one target per coding exon.

Each run of the simulation is a sequencing run of 24 tumour samples on the 438 targets of
``data/tumour_panel_hg38.tsv``, with known copy-number changes. ``ifcnv call`` (somatic
profile) is run on it three times, with no purity, with a purity estimated as a
pathologist would, and with the exact purity (a reference, not a use case); ifCNV 0.2 is
run on the same counts when its source is given (``--v1``).

Counts. Poisson-lognormal (Aitchison and Ho 1989): the count of target t in sample j is
Poisson with mean D_j w_t 2^(s_tj) R_tj / sum_t w_t, where

- D_j is the number of reads of the sample, lognormal;
- w_t = (length_t + 150) exp(e_t), e_t ~ N(0, 0.65^2), the capture efficiency of the target;
- s_tj = k_j (o_gj + sigma_t u_tj) + b_j(gc_t) in log2 units, with o_gj ~ N(0, tau_g^2) the
  offset of gene g in sample j, u_tj a Gaussian AR(1) series of unit variance along the
  targets of a gene (correlation rho between neighbours), sigma_t the noise of the target,
  k_j the noise factor of the sample, and b_j(gc) = -c_j (gc - m_j)^2 a GC curve of the
  sample, unimodal and different from one sample to the next (Benjamini and Speed 2012);
- R_tj = ((1 - p_j) C_normal + p_j C_tumour) / 2 is the ratio given by the copy numbers of
  the normal and tumour cells, and p_j the purity of the sample.

The noise parameters are those measured on the example run of ifCNV 0.2 (22 samples,
359 targets): 5,253 reads per target (median), total reads with a coefficient of
variation of 1.03, a log-SD of target means of 0.68, a target noise of 0.237 log2 (median;
10th-90th centiles 0.17-0.37), a correlation of 0.64 between neighbouring targets, gene
offsets of SD 0.072, and noise factors from 0.84 to 3.08 (10th-90th centiles). Three
samples of each run get a noise factor between 2 and 3, the others about 1.

Purity. The 24 purities are evenly spaced from 0.20 to 0.70 and shuffled at each run. The
pathologist's estimate is the purity plus a Gaussian error of SD 0.30, rounded to a
multiple of 10 % and kept within 10-90 %. Smits et al. (2014) had nine pathologists
estimate the tumour cell percentage of 47 lung tumours in classes of 0-5 %, 6-10 %,
11-20 % and so on: the mean absolute deviation from the count was 2.0 classes, and 33 %
of the estimates were off by at least 3 classes. An SD of 0.30 gives 2.0 classes and
33 % on the purities of this simulation (0.25 gives 1.8 classes and 26 %).

Events. Thirteen, each in its own sample (see ``EVENTS``), so that 11 samples of each run
carry no change. Germline events are present in all cells, somatic ones in tumour cells
only; the subclonal amplification of ERBB2 is in half of the tumour cells.

Scoring. A true change (a run of consecutive targets with one direction) is found when
calls of the same direction, from the same sample, cover at least half of its targets.
``PASS`` calls are those without a flag that becomes a VCF filter. Its class and copy
number are those of the call that covers most of it. A call that covers no true change
of its direction is a false call. For ifCNV 0.2, a call covers every target of its gene.

ifCNV 0.2 is imported from its source with its plotting modules (plotly, pybedtools)
replaced by empty ones, which its detection functions do not use, and with np.in1d
mapped to np.isin, removed from recent NumPy. It is run as its command line does by
default: contamination "auto" for samples, 0.05 for targets, score threshold 10, mode
"fast".

``--noise-scale`` multiplies the noise of targets and the SD of gene offsets, to see
what a less noisy panel would give. ``--no-fasta`` runs ifCNV 2 without ``--fasta``, hence
without GC correction, to see what the correction does.

Usage:
    python benchmarks/tumour_panel_simulation.py OUTPUT_DIR [--runs 50] [--seed 1]
        [--workers 4] [--v1 PATH_TO_IFCNV_0.2] [--noise-scale 1] [--no-fasta]
"""

from __future__ import annotations

import argparse
import concurrent.futures
import math
import os
import subprocess
import sys
import time
import types
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

PANEL = Path(__file__).with_name("data") / "tumour_panel_hg38.tsv"
SAMPLES = 24
READS_PER_TARGET = 5253
DEPTH_LOG_SD = math.sqrt(math.log(1 + 1.03**2))
CAPTURE_LOG_SD = 0.65
READ_LENGTH = 150
NOISE_MEDIAN = 0.237
NOISE_LOG_SD = 0.29
RHO = 0.64
TAU_MEDIAN = 0.072
TAU_LOG_SD = 0.4
K_LOG_SD = 0.1
NOISY_SAMPLES = 3
NOISY_K = (2.0, 3.0)
GC_CURVATURE = (1.0, 6.0)
GC_MODE = (0.40, 0.55)
PATHOLOGIST_SD = 0.30
THRESHOLDS = (-1.1, -0.25, 0.2, 0.7)
CLASSES = ("deep_deletion", "loss", "neutral", "gain", "amplification")
FILTERS = {"noisy", "hypervariable", "recurrent", "baseline", "unstable", "uncentred"}
CONDITIONS = ("no purity", "pathologist", "exact")


@dataclass(frozen=True)
class Event:
    """A copy-number change put in one sample of each run.

    ``changes`` are applied in order: a selector and the copy number of the cells that
    carry the change. Selectors: ``gene:G``, ``chrom:C``, ``exons:G:E2-E7`` (from one
    exon to another) and ``random:G:n`` (n consecutive exons of G, drawn at each run).
    """

    name: str
    origin: str
    changes: tuple[tuple[str, int], ...]
    fraction: float = 1.0


EVENTS = (
    Event("CDKN2A homozygous deletion", "somatic", (("gene:CDKN2A", 0),)),
    Event(
        "MTAP + CDKN2A + CDKN2B homozygous deletion",
        "somatic",
        (("gene:MTAP", 0), ("gene:CDKN2A", 0), ("gene:CDKN2B", 0)),
    ),
    Event("EGFR amplification, 10 copies", "somatic", (("gene:EGFR", 10),)),
    Event("MET amplification, 6 copies", "somatic", (("gene:MET", 6),)),
    Event("BRCA2 deletion of 2 exons, germline", "germline", (("random:BRCA2:2", 1),)),
    Event("BRCA2 deletion of 2 exons, somatic", "somatic", (("random:BRCA2:2", 1),)),
    Event("LDLR gain of 1 exon, germline", "germline", (("random:LDLR:1", 3),)),
    Event("LDLR gain of 1 exon, somatic", "somatic", (("random:LDLR:1", 3),)),
    Event(
        "EGFR amplification with EGFRvIII",
        "somatic",
        (("gene:EGFR", 10), ("exons:EGFR:E2-E7", 4)),
    ),
    Event("Chromosome 7 gain", "somatic", (("chrom:chr7", 3),)),
    Event("3p loss (CTNNB1)", "somatic", (("gene:CTNNB1", 1),)),
    Event("ERBB2 amplification, subclonal", "somatic", (("gene:ERBB2", 8),), fraction=0.5),
    Event("PTEN heterozygous deletion", "somatic", (("gene:PTEN", 1),)),
)


def load_panel(path: Path = PANEL) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", comment="#").reset_index(drop=True)


def somatic_class(log2: float) -> str:
    for label, bound in zip(CLASSES, THRESHOLDS, strict=False):
        if log2 <= bound:
            return label
    return CLASSES[-1]


def select(panel: pd.DataFrame, selector: str, rng: np.random.Generator) -> np.ndarray:
    kind, _, rest = selector.partition(":")
    if kind == "gene":
        return np.flatnonzero(panel["gene"].to_numpy() == rest)
    if kind == "chrom":
        return np.flatnonzero(panel["chrom"].to_numpy() == rest)
    gene, _, value = rest.partition(":")
    rows = panel.index[panel["gene"] == gene]
    if kind == "exons":
        first, last = value.split("-")
        names = panel.loc[rows, "exon"].tolist()
        i, k = names.index(first), names.index(last)
        return np.asarray(rows[min(i, k) : max(i, k) + 1])
    if kind == "random":
        n = int(value)
        start = int(rng.integers(0, len(rows) - n + 1))
        return np.asarray(rows[start : start + n])
    raise ValueError(selector)


def ar1(rng: np.random.Generator, n: int, columns: int, rho: float) -> np.ndarray:
    """Gaussian AR(1) series of unit variance, ``columns`` of them, of length n."""
    u = rng.standard_normal((n, columns))
    for i in range(1, n):
        u[i] = rho * u[i - 1] + math.sqrt(1 - rho**2) * u[i]
    return u


def simulate(panel: pd.DataFrame, rng: np.random.Generator, noise_scale: float = 1.0) -> dict:
    """One run: counts, purities and the true changes. ``noise_scale`` multiplies the
    noise of targets and the SD of gene offsets. The hidden parts of the log2 ratios are
    returned too: the gene offsets and noise (times the noise factor), and the GC bias."""
    n = len(panel)
    names = [f"S{j + 1:02d}" for j in range(SAMPLES)]
    purity = rng.permutation(np.linspace(0.20, 0.70, SAMPLES))
    estimate = np.round(purity + rng.normal(0, PATHOLOGIST_SD, SAMPLES), 1)
    estimate = np.clip(estimate, 0.1, 0.9)
    k = np.exp(rng.normal(0, K_LOG_SD, SAMPLES))
    noisy = rng.choice(SAMPLES, NOISY_SAMPLES, replace=False)
    k[noisy] = rng.uniform(*NOISY_K, NOISY_SAMPLES)

    length = (panel["end"] - panel["start"]).to_numpy(dtype=float)
    weight = (length + READ_LENGTH) * np.exp(rng.normal(0, CAPTURE_LOG_SD, n))
    weight /= weight.sum()
    depth = READS_PER_TARGET * n * np.exp(rng.normal(0, DEPTH_LOG_SD, SAMPLES))
    sigma = noise_scale * NOISE_MEDIAN * np.exp(rng.normal(0, NOISE_LOG_SD, n))
    signal = np.zeros((n, SAMPLES))
    for _, rows in panel.groupby("gene", sort=False).indices.items():
        tau = noise_scale * TAU_MEDIAN * math.exp(rng.normal(0, TAU_LOG_SD))
        offset = rng.normal(0, tau, SAMPLES)
        signal[rows] = offset + sigma[rows, None] * ar1(rng, len(rows), SAMPLES, RHO)
    signal *= k
    offsets_and_noise = signal.copy()
    gc = panel["gc"].to_numpy()
    curvature = rng.uniform(*GC_CURVATURE, SAMPLES)
    mode = rng.uniform(*GC_MODE, SAMPLES)
    gc_bias = -curvature * (gc[:, None] - mode) ** 2
    signal += gc_bias

    normal = np.full((n, SAMPLES), 2.0)
    tumour = np.full((n, SAMPLES), 2.0)
    carriers = rng.choice(SAMPLES, len(EVENTS), replace=False)
    truth = []
    for event, j in zip(EVENTS, carriers, strict=True):
        before = tumour[:, j].copy(), normal[:, j].copy()
        for selector, copies in event.changes:
            rows = select(panel, selector, rng)
            if event.origin == "germline":
                normal[rows, j] = copies
                tumour[rows, j] = copies
            else:
                tumour[rows, j] = event.fraction * copies + (1 - event.fraction) * normal[rows, j]
        changed = np.flatnonzero((tumour[:, j] != before[0]) | (normal[:, j] != before[1]))
        truth.extend(true_changes(panel, event, j, changed, tumour[:, j], normal[:, j]))
    ratio = ((1 - purity) * normal + purity * tumour) / 2
    mean = depth * weight[:, None] * np.exp2(signal) * ratio
    counts = rng.poisson(mean)
    return {
        "names": names,
        "counts": pd.DataFrame(counts, index=panel["name"], columns=names),
        "purity": pd.Series(purity, index=names),
        "estimate": pd.Series(estimate, index=names),
        "k": pd.Series(k, index=names),
        "truth": pd.DataFrame(truth),
        "offsets_and_noise": offsets_and_noise,
        "gc_bias": gc_bias,
    }


def true_changes(panel, event, column, rows, tumour, normal) -> list[dict]:
    """Runs of consecutive changed targets of one direction, on one chromosome."""
    result = []
    chrom = panel["chrom"].to_numpy()
    effective = np.where(np.isfinite(tumour), tumour, normal)
    direction = np.sign(effective - 2.0)
    runs: list[list[int]] = []
    for row in rows:
        if (
            runs
            and runs[-1][-1] == row - 1
            and chrom[row] == chrom[row - 1]
            and direction[row] == direction[runs[-1][-1]]
        ):
            runs[-1].append(int(row))
        else:
            runs.append([int(row)])
    for run in runs:
        copies = float(np.median(effective[run]))
        expected = somatic_class(math.log2(copies / 2) if copies > 0 else -math.inf)
        result.append(
            {
                "sample": f"S{column + 1:02d}",
                "event": event.name,
                "origin": event.origin,
                "first": run[0],
                "last": run[-1],
                "targets": len(run),
                "direction": "gain" if direction[run[0]] > 0 else "loss",
                "copy_number": copies,
                "expected_class": expected,
            }
        )
    return result


# --- inputs -----------------------------------------------------------------------------


def write_fasta(panel: pd.DataFrame, path: Path, seed: int = 7) -> None:
    """A bgzipped FASTA with, at each target, a random sequence of the target's GC
    content, and N elsewhere: ifCNV reads the GC of the targets from it."""
    import pysam

    rng = np.random.default_rng(seed)
    chunk = b"N" * (1 << 20)
    with pysam.BGZFile(str(path), "wb") as handle:
        for chrom, group in panel.groupby("chrom", sort=False):
            handle.write(f">{chrom}\n".encode())
            position = 0
            for start, end, gc in zip(group["start"], group["end"], group["gc"], strict=True):
                gap = int(start) - position
                while gap > 0:
                    handle.write(chunk[: min(gap, len(chunk))])
                    gap -= len(chunk)
                size = int(end - start)
                strong = round(gc * size)
                bases = np.array(list("GC") * size)[:strong].tolist() + list(
                    rng.choice(list("AT"), size - strong)
                )
                rng.shuffle(bases)
                handle.write("".join(bases).encode())
                position = int(end)
            handle.write(b"N" * 1000 + b"\n")
    pysam.faidx(str(path))


def write_inputs(directory: Path, panel: pd.DataFrame, run: dict) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    run["counts"].rename_axis(None).to_csv(directory / "counts.tsv", sep="\t")
    panel[["chrom", "start", "end", "name"]].to_csv(
        directory / "targets.bed", sep="\t", header=False, index=False
    )
    for label, values in (("pathologist", run["estimate"]), ("exact", run["purity"])):
        table = pd.DataFrame({"sample": values.index, "purity": values.to_numpy()})
        table.to_csv(directory / f"purity_{label}.tsv", sep="\t", index=False)
    run["truth"].to_csv(directory / "truth.tsv", sep="\t", index=False)


def run_ifcnv(directory: Path, fasta: Path | None, condition: str, seed: int):
    out = directory / condition.replace(" ", "_")
    command = [
        sys.executable, "-m", "ifcnv", "call",
        "-c", str(directory / "counts.tsv"),
        "-b", str(directory / "targets.bed"),
        "-o", str(out),
        "--exon-field", "1",
        "--genome", "hg38",
        "--profile", "somatic",
        "--seed", str(seed),
        "--no-vcf", "--no-report", "--no-lod", "-q",
    ]  # fmt: skip
    if fasta is not None:
        command += ["--fasta", str(fasta)]
    if condition != "no purity":
        command += ["--purity", str(directory / f"purity_{condition}.tsv")]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    began = time.perf_counter()
    subprocess.run(command, check=True, env=env, capture_output=True, text=True)
    seconds = time.perf_counter() - began
    calls = pd.read_csv(out / "calls.tsv", sep="\t", keep_default_na=False)
    pon = pd.read_csv(out / "pon.tsv", sep="\t")[["sample", "in_pon", "noise_factor"]]
    status = pd.read_csv(out / "qc_samples.tsv", sep="\t")[["sample", "status"]]
    extra = {
        "pon": status.merge(pon, on="sample", how="left"),
        "segments": pd.read_csv(out / "segments.tsv", sep="\t"),
    }
    return calls, seconds, extra


def load_v1(path: Path):
    """ifCNV 0.2's detection functions, without its plotting modules."""
    for name in ("plotly", "plotly.graph_objs", "pybedtools"):
        sys.modules.setdefault(name, types.ModuleType(name))
    sys.modules["pybedtools"].BedTool = None
    if not hasattr(np, "in1d"):
        np.in1d = np.isin  # noqa: NPY201 - ifCNV 0.2 still calls np.in1d
    sys.path.insert(0, str(path))
    import ifCNV

    return ifCNV


def run_v1(v1, counts: pd.DataFrame, seed: int) -> pd.DataFrame:
    np.random.seed(seed)  # noqa: NPY002 - ifCNV 0.2's forests draw from the global generator
    reads, _, _ = v1.filterReads(reads=counts, N=10)
    normalised = v1.normalizeReads(reads)
    positive, negative = v1.aberrantSamples(reads, conta="auto", verbose=False)
    found = v1.aberrantAmpliconsFinal(
        reads, normalised, positive, negative, scoreThreshold=10, conta=0.05, mode="fast",
        verbose=False,
    )  # fmt: skip
    return found.rename(columns={"Sample name": "sample", "Region": "gene", "Reads ratio": "ratio"})


# --- scoring ----------------------------------------------------------------------------


def ifcnv_spans(calls: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    index = pd.Series(np.arange(len(panel)), index=panel["name"])
    spans = pd.DataFrame(
        {
            "sample": calls["sample"],
            "first": index.loc[calls["first_target"]].to_numpy(),
            "last": index.loc[calls["last_target"]].to_numpy(),
            "direction": np.where(calls["type"] == "DUP", "gain", "loss"),
            "class": calls["class"],
            "copy_number": calls["copy_number"].astype(float),
            "flags": calls["flags"],
        }
    )
    flags = spans["flags"].str.split(",")
    spans["pass"] = [not (set(f) & FILTERS) for f in flags]
    spans["pon_member"] = ["pon_member" in f for f in flags]
    return spans


def v1_spans(found: pd.DataFrame, panel: pd.DataFrame) -> pd.DataFrame:
    rows = panel.groupby("gene").indices
    first = [int(rows[g].min()) for g in found["gene"]]
    last = [int(rows[g].max()) for g in found["gene"]]
    ratio = found["ratio"].astype(float).to_numpy()
    return pd.DataFrame(
        {
            "sample": found["sample"].to_numpy(),
            "first": first,
            "last": last,
            "direction": np.where(ratio > 1, "gain", "loss"),
            "class": "",
            "copy_number": 2 * ratio,
            "flags": "",
            "pass": True,
            "pon_member": False,
        }
    )


def score(truth: pd.DataFrame, spans: pd.DataFrame, samples: list[str]):
    """Rows of true changes, with what the calls found; and false calls per sample."""
    calls = spans.to_dict("records")
    rows = []
    for change in truth.to_dict("records"):
        targets = set(range(change["first"], change["last"] + 1))
        own = [
            c
            for c in calls
            if c["sample"] == change["sample"] and c["direction"] == change["direction"]
        ]
        record = dict(change)
        for label in ("any", "pass"):
            subset = [c for c in own if c["pass"] or label == "any"]
            covered: set[int] = set()
            best, overlap = None, 0
            for call in subset:
                common = targets & set(range(call["first"], call["last"] + 1))
                covered |= common
                if len(common) > overlap:
                    best, overlap = call, len(common)
            record[f"found_{label}"] = len(covered) >= 0.5 * len(targets)
            if label == "any":
                record["flags"] = ",".join(
                    sorted(
                        {
                            f
                            for c in subset
                            if c["first"] <= change["last"] and c["last"] >= change["first"]
                            for f in c["flags"].split(",")
                            if f
                        }
                    )
                )
            else:
                record["class"] = None if best is None else best["class"]
                record["called_copy_number"] = None if best is None else best["copy_number"]
                record["exact"] = best is not None and (best["first"], best["last"]) == (
                    change["first"],
                    change["last"],
                )
        rows.append(record)
    false = []
    for sample in samples:
        changes = [t for t in truth.to_dict("records") if t["sample"] == sample]
        count = 0
        for call in calls:
            if call["sample"] != sample or not call["pass"]:
                continue
            hit = any(
                t["direction"] == call["direction"]
                and t["first"] <= call["last"]
                and t["last"] >= call["first"]
                for t in changes
            )
            count += not hit
        false.append({"sample": sample, "false_calls": count})
    return pd.DataFrame(rows), pd.DataFrame(false)


def egfrviii_cuts(segments: pd.DataFrame, sample: str) -> tuple[bool, bool]:
    """Whether the segmentation of the sample cuts EGFR after exon 7, and whether it also
    cuts it before exon 2: the bounds of the EGFRvIII deletion (exons 2 to 7)."""
    own = segments[segments["sample"] == sample]
    starts = set(own["first_target"])
    return "EGFR_E8" in starts, {"EGFR_E2", "EGFR_E8"} <= starts


def isolated_changes(truth: pd.DataFrame, segments: pd.DataFrame, panel: pd.DataFrame):
    """For each true change, whether one segment of its sample has exactly its bounds."""
    names = panel["name"].to_numpy()
    bounds = set(
        zip(segments["sample"], segments["first_target"], segments["last_target"], strict=True)
    )
    return np.array(
        [(t.sample, names[t.first], names[t.last]) in bounds for t in truth.itertuples()]
    )


# --- one run ----------------------------------------------------------------------------


def run_one(task: tuple) -> dict:
    replicate, seed, output, fasta, v1_path, noise_scale = task
    panel = load_panel()
    run = simulate(panel, np.random.default_rng([seed, replicate]), noise_scale)
    directory = output / f"run{replicate:03d}"
    write_inputs(directory, panel, run)
    samples = pd.DataFrame(
        {
            "sample": run["names"],
            "purity": run["purity"].to_numpy(),
            "estimate": run["estimate"].to_numpy(),
            "k": run["k"].to_numpy(),
        }
    )
    truth = run["truth"]
    changes, false, seconds = [], [], {}
    for condition in CONDITIONS:
        calls, elapsed, extra = run_ifcnv(directory, fasta, condition, seed + replicate)
        seconds[condition] = elapsed
        spans = ifcnv_spans(calls, panel)
        found, wrong = score(truth, spans, run["names"])
        found["condition"] = wrong["condition"] = condition
        changes.append(found)
        false.append(wrong)
        if condition == "no purity":
            samples = samples.merge(extra["pon"], on="sample", how="left")
            carrier = truth.loc[truth["event"] == "EGFR amplification with EGFRvIII", "sample"]
            viii = egfrviii_cuts(extra["segments"], carrier.iloc[0])
            isolated = isolated_changes(truth, extra["segments"], panel)
    if v1_path is not None:
        began = time.perf_counter()
        found_v1 = run_v1(load_v1(v1_path), run["counts"], seed * 1000 + replicate)
        seconds["ifCNV 0.2"] = time.perf_counter() - began
        found, wrong = score(truth, v1_spans(found_v1, panel), run["names"])
        found["condition"] = wrong["condition"] = "ifCNV 0.2"
        changes.append(found)
        false.append(wrong)
    changes_table = pd.concat(changes, ignore_index=True)
    changes_table["isolated"] = np.tile(isolated, len(changes))
    false_table = pd.concat(false, ignore_index=True)
    for table in (changes_table, false_table):
        table["run"] = replicate
    return {
        "changes": changes_table.merge(samples, on="sample"),
        "false": false_table.merge(samples, on="sample"),
        "seconds": seconds,
        "egfrviii": viii,
    }


# --- report -----------------------------------------------------------------------------

LABELS = {
    "no purity": "no purity",
    "pathologist": "pathologist's purity",
    "exact": "exact purity",
    "ifCNV 0.2": "ifCNV 0.2",
}
BINS = (0.20, 0.37, 0.54, 0.71)


def markdown(frame: pd.DataFrame) -> str:
    header = "| " + " | ".join(map(str, frame.columns)) + " |"
    rule = "|" + "|".join("---" for _ in frame.columns) + "|"
    body = ["| " + " | ".join(map(str, row)) + " |" for row in frame.itertuples(index=False)]
    return "\n".join([header, rule, *body])


def cell(values: pd.Series) -> str:
    return "–" if len(values) == 0 else f"{100 * values.mean():.0f} %"


def report(
    results: list[dict], runs: int, seed: int, seconds: float, noise_scale: float, gc: bool = True
) -> str:
    changes = pd.concat([r["changes"] for r in results], ignore_index=True)
    false = pd.concat([r["false"] for r in results], ignore_index=True)
    conditions = [c for c in LABELS if c in set(changes["condition"])]
    ifcnv_conditions = [c for c in conditions if c != "ifCNV 0.2"]
    events = [e.name for e in EVENTS]
    bins = ["0.20-0.37", "0.37-0.54", "0.54-0.70"]
    changes["purity bin"] = pd.cut(changes["purity"], BINS, labels=bins, include_lowest=True)
    truth = changes[changes["condition"] == conditions[0]]
    lines = [
        "# Simulated tumour panel",
        "",
        f"{runs} runs of {SAMPLES} samples on {len(load_panel())} targets (seed {seed}, "
        f"noise scale {noise_scale:g}{'' if gc else ', no GC correction'}), "
        f"{seconds / 60:.1f} min. Each event is in one sample of each run: percentages are "
        "over runs.",
        "",
        "## Changes found",
        "",
        "PASS calls of the right direction cover at least half of the change. Isolated: "
        "the segmentation has a segment with exactly the bounds of the change.",
        "",
    ]
    rows = []
    for event in events:
        own = changes[changes["event"] == event]
        row = {"Event": event, "Targets": int(own["targets"].median())}
        for condition in conditions:
            row[LABELS[condition]] = cell(own.loc[own["condition"] == condition, "found_pass"])
        isolated = truth.loc[truth["event"] == event, "isolated"]
        row["Isolated"] = "see below" if "EGFRvIII" in event else cell(isolated)
        rows.append(row)
    lines += [markdown(pd.DataFrame(rows)), ""]

    lines += ["## Changes found, by purity", ""]
    rows = []
    for event in events:
        own = changes[changes["event"] == event]
        row = {"Event": event}
        for condition in conditions:
            part = own[own["condition"] == condition]
            for label in bins:
                values = part.loc[part["purity bin"] == label, "found_pass"]
                row[f"{LABELS[condition]}, {label}"] = cell(values)
        rows.append(row)
    lines += [markdown(pd.DataFrame(rows)), ""]

    ifcnv = changes[changes["condition"].isin(ifcnv_conditions)]
    found = ifcnv[ifcnv["found_pass"]]
    lines += [
        "## Class of the changes found (ifCNV 2)",
        "",
        "Share of the changes found whose class is that of their true copy number in the "
        "tumour cells (germline changes: loss for one copy, gain for three); number found in "
        "brackets.",
        "",
    ]
    rows = []
    for event in events:
        own = found[found["event"] == event]
        row = {"Event": event, "True class": truth.loc[truth["event"] == event].iloc[0][
            "expected_class"]}  # fmt: skip
        for condition in ifcnv_conditions:
            part = own[own["condition"] == condition]
            right = part["class"] == part["expected_class"]
            row[LABELS[condition]] = "–" if part.empty else f"{cell(right)} ({len(part)})"
        rows.append(row)
    lines += [markdown(pd.DataFrame(rows)), ""]

    lines += ["## Classes given to germline changes (ifCNV 2)", ""]
    germline = found[found["origin"] == "germline"]
    if germline.empty:
        lines += ["None found.", ""]
    else:
        counts = germline.groupby(["event", "condition"])["class"].value_counts()
        lines += [markdown(counts.unstack(fill_value=0).reset_index()), ""]

    lines += [
        "## Copy number of the changes found (ifCNV 2)",
        "",
        "Median absolute error of the copy number of the call that covers most of the change, "
        "against that of the tumour cells (of all cells for germline changes).",
        "",
    ]
    rows = []
    for event in events:
        own = found[found["event"] == event]
        row = {
            "Event": event,
            "True copy number": f"{truth.loc[truth['event'] == event, 'copy_number'].median():g}",
        }
        for condition in ifcnv_conditions:
            part = own[own["condition"] == condition]
            error = (part["called_copy_number"].astype(float) - part["copy_number"]).abs()
            row[LABELS[condition]] = "–" if part.empty else f"{error.median():.2f}"
        rows.append(row)
    lines += [markdown(pd.DataFrame(rows)), ""]

    after = pd.Series([r["egfrviii"][0] for r in results])
    both = pd.Series([r["egfrviii"][1] for r in results])
    lines += [
        "## Boundaries",
        "",
        "Share of the changes found (pathologist's purity) whose main call has their exact "
        "bounds. EGFRvIII (exons 2 to 7 at 4 copies in an amplification of 10): the "
        f"segmentation cuts EGFR after exon 7 in {cell(after)} of runs, and also before exon 2 "
        f"in {cell(both)}.",
        "",
    ]
    part = found[found["condition"] == "pathologist"]
    rows = [{"Event": e, "Exact bounds": cell(part.loc[part["event"] == e, "exact"])}
            for e in events]  # fmt: skip
    lines += [markdown(pd.DataFrame(rows)), ""]

    lines += [
        "## Changes lost to filters (ifCNV 2, exact purity)",
        "",
        "Changes found by calls of any filter but not by PASS calls, with the flags of the "
        "calls over them.",
        "",
    ]
    lost = ifcnv[(ifcnv["condition"] == "exact") & ifcnv["found_any"] & ~ifcnv["found_pass"]]
    table = lost.groupby(["event", "flags"]).size().rename("changes").reset_index()
    lines += [markdown(table) if len(table) else "None.", ""]

    lines += [
        "## False calls (PASS)",
        "",
        "Calls that cover no true change of their direction, per sample. Noisy samples: "
        "simulated noise factor of 2 or more.",
        "",
    ]
    false["noisy"] = false["k"] >= 2
    rows = []
    for condition in conditions:
        own = false[false["condition"] == condition]
        row = {
            "Condition": LABELS[condition],
            "Per sample": f"{own['false_calls'].mean():.3f}",
            "Samples with any": cell(own["false_calls"] > 0),
            "Other samples": f"{own.loc[~own['noisy'], 'false_calls'].mean():.3f}",
            "Noisy samples": f"{own.loc[own['noisy'], 'false_calls'].mean():.3f}",
        }
        members = own["in_pon"].astype(bool)
        row["PoN members"] = f"{own.loc[members, 'false_calls'].mean():.3f}"
        row["Outside the PoN"] = f"{own.loc[~members, 'false_calls'].mean():.3f}"
        rows.append(row)
    lines += [markdown(pd.DataFrame(rows)), "",
              "PoN membership is that of ifCNV 2's run, also for ifCNV 0.2.", ""]  # fmt: skip

    times = pd.DataFrame([r["seconds"] for r in results])
    medians = ", ".join(f"{LABELS[c]} {times[c].median():.1f} s" for c in times.columns)
    lines += ["## Time", "", f"Median time per run: {medians}.", ""]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("output", type=Path)
    parser.add_argument("--runs", type=int, default=50)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--v1", type=Path, default=None, help="source of ifCNV 0.2")
    parser.add_argument(
        "--noise-scale", type=float, default=1.0, help="factor on the noise of targets and genes"
    )
    parser.add_argument(
        "--no-fasta", action="store_true", help="run ifCNV 2 without --fasta (no GC correction)"
    )
    args = parser.parse_args(argv)
    args.output.mkdir(parents=True, exist_ok=True)
    fasta = None if args.no_fasta else args.output / "panel_gc.fa.gz"
    if fasta is not None and not Path(f"{fasta}.fai").exists():
        write_fasta(load_panel(), fasta)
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
    text = report(
        results,
        args.runs,
        args.seed,
        time.perf_counter() - began,
        args.noise_scale,
        gc=fasta is not None,
    )
    (args.output / "tumour_panel.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
