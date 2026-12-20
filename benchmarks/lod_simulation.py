"""Limits of detection: predicted power of each exon against the calls.

Simulated runs of 24 samples (``tests/runfactory.py``): 6 chromosomes of 4
genes of 10 exons, each exon of 1 or 3 targets; Gaussian log2 depths with a
noise of standard deviation 0.15 or 0.25, correlated at 0.6 between
neighbouring targets of a gene, and gene offsets of standard deviation 0.04.

Each replicate draws a run without CNV, then the same run (the same noise)
with 4 CNVs in 4 samples, each the deletion (log2 -1) or the duplication
(log2 0.585) of one copy of one exon. Both runs go through ``select_pon``,
``fit_noise``, ``segment_run`` at alpha / 3, ``call_run`` and ``lod_run``
(germline, alpha = 0.05). An exon is detected when a call of the right type
of its sample overlaps it.

Part 1 compares, for each exon size, the mean power predicted by
``lod_run`` (from the run without CNV, and from the run with the CNVs, as
for a real sample) with the fraction detected, by membership of the sample
in the PoN of the run without CNV. Part 2 does so by class of predicted
power, part 3 by class and route that bounds the power (``limit``). Part 4
gives, for the samples of the runs without CNV, the fraction with at least
one call, and with at least one call without a filter flag (``PASS``), by
PoN membership. Part 5 compares predicted power and detection by membership
of the sample in the PoN of the run with the CNVs, and by whether its CNV
made a target of the exon keep its own variance (a target that keeps its
own variance in the run with the CNVs, not in the run without CNV): a CNV of
a member that enters the variance it is tested against is the case of the
leave-one-out estimates (design, sections 8 and 9). Part 6 gives the status
of the exons with a CNV, read from the run with the CNVs as for a real
sample, by detection: a CNV that is missed should not be ``negative``.

    python benchmarks/lod_simulation.py --replicates 40
"""

from __future__ import annotations

import argparse
import logging
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from segment_simulation import markdown

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tests"))
from runfactory import Cnv, simulate_depth  # noqa: E402

from ifcnv.call import FILTER_FLAGS, call_run  # noqa: E402
from ifcnv.config import CallConfig, SegmentConfig, TargetConfig  # noqa: E402
from ifcnv.lod import lod_run  # noqa: E402
from ifcnv.noise import fit_noise  # noqa: E402
from ifcnv.pon import select_pon  # noqa: E402
from ifcnv.segment import segment_run  # noqa: E402
from ifcnv.targets import make_targets  # noqa: E402

CHROMS, GENES, EXONS = 6, 4, 10
SAMPLES, CNVS = 24, 4
BINS = (0.0, 0.2, 0.5, 0.8, 0.9, 0.95, 0.99, 1.0)


def panel(per_exon: int) -> pd.DataFrame:
    """The targets: exon e of gene g is named G{g}_E{e}_T{t}, 1 kb apart."""
    chrom, start, name = [], [], []
    gene = 0
    n = EXONS * per_exon
    for c in range(1, CHROMS + 1):
        for g in range(GENES):
            first = 1_000_000 * (g + 1)
            chrom += [f"chr{c}"] * n
            start += list(range(first, first + n * 1000, 1000))
            name += [f"G{gene}_E{t // per_exon + 1}_T{t}" for t in range(n)]
            gene += 1
    start = np.asarray(start)
    return make_targets(chrom, start, start + 120, name)


def pipeline(depth: pd.DataFrame, targets: pd.DataFrame, config: CallConfig, tc: TargetConfig):
    pon = select_pon(depth, targets)
    noise = fit_noise(pon.log2_ratio, depth, targets, pon)
    segmentation = segment_run(
        pon.log2_ratio,
        noise,
        targets,
        pon,
        SegmentConfig(alpha=config.alpha / 3, simulations=300),
    )
    result = call_run(pon.log2_ratio, targets, pon, noise, segmentation, config, target_config=tc)
    lod = lod_run(
        pon.log2_ratio, targets, pon, noise, segmentation, result, config, target_config=tc
    )
    return pon, noise, result, lod.set_index(["sample", "gene", "exon"])


def own_variance(noise, first: int, last: int) -> bool:
    """Whether a target of rows first..last keeps its own variance."""
    table = noise.targets.set_index("target")
    return bool(table.loc[list(range(first, last + 1)), "own_variance"].any())


def replicate(seed: int, noise: float, per_exon: int, kind: str):
    rng = np.random.default_rng(5000 + seed)
    targets = panel(per_exon)
    n = EXONS * per_exon
    n_genes = CHROMS * GENES
    genes = np.repeat(np.arange(n_genes), n)
    tc = TargetConfig(exon_field=1)
    config = CallConfig()
    options = {"noise": noise, "correlation": 0.6, "gene_offset": 0.04, "genes": genes}
    null = simulate_depth(targets, SAMPLES, seed=seed, **options)
    pon0, noise0, result0, lod0 = pipeline(null, targets, config, tc)
    filtered = "|".join(FILTER_FLAGS)
    calls0 = result0.calls
    false = []
    for sample in pon0.samples.index:
        mine = calls0[calls0["sample"] == sample]
        passed = ~mine["flags"].fillna("").str.contains(filtered)
        false.append(
            {
                "in_pon": bool(pon0.samples.loc[sample, "in_pon"]),
                "call": len(mine) > 0,
                "PASS call": bool(passed.any()),
            }
        )

    shift = -1.0 if kind == "del" else math.log2(1.5)
    cnvs, picks = [], []
    samples = rng.choice(SAMPLES, CNVS, replace=False)
    chosen = rng.choice(n_genes, CNVS, replace=False)
    chrom = targets["chrom"].to_numpy()
    for s, gene in zip(samples, chosen, strict=True):
        exon = int(rng.integers(EXONS))
        row = int(gene) * n + exon * per_exon
        first = row - np.flatnonzero(chrom == chrom[row])[0]
        cnvs.append(Cnv(int(s), chrom[row], int(first), per_exon, shift))
        picks.append((f"S{s:02d}", f"G{gene}", f"E{exon + 1}", row, row + per_exon - 1))
    depth = simulate_depth(targets, SAMPLES, seed=seed, cnvs=cnvs, **options)
    pon1, noise1, result1, lod1 = pipeline(depth, targets, config, tc)
    calls1 = result1.calls
    right = (calls1["type"] == ("DEL" if kind == "del" else "DUP")).to_numpy()
    exons = []
    for sample, gene, exon, a, b in picks:
        by_cnv = own_variance(noise1, a, b) and not own_variance(noise0, a, b)
        mine = right & (calls1["sample"] == sample).to_numpy()
        found = any(first <= b and last >= a for first, last in result1.bounds[mine])
        exons.append(
            {
                "in_pon": bool(pon0.samples.loc[sample, "in_pon"]),
                "predicted": float(lod0.loc[(sample, gene, exon), f"power_{kind}"]),
                "predicted with CNVs": float(lod1.loc[(sample, gene, exon), f"power_{kind}"]),
                "limit": lod0.loc[(sample, gene, exon), f"limit_{kind}"],
                "detected": found,
                "in PoN with CNVs": bool(pon1.samples.loc[sample, "in_pon"]),
                "own variance by CNV": by_cnv,
                "status": lod1.loc[(sample, gene, exon), f"status_{kind}"],
            }
        )
    return exons, false


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--replicates", type=int, default=40)
    parser.add_argument("--per-exon", type=int, nargs="+", default=[1, 3])
    parser.add_argument("--noise", type=float, nargs="+", default=[0.15, 0.25])
    args = parser.parse_args()
    logging.getLogger("ifcnv").setLevel(logging.ERROR)

    exons, false = [], []
    start = time.time()
    for per_exon in args.per_exon:
        for noise in args.noise:
            for kind in ("del", "dup"):
                for seed in range(args.replicates):
                    rows, nulls = replicate(seed, noise, per_exon, kind)
                    key = {"targets per exon": per_exon, "noise": noise, "change": kind}
                    exons += [{**key, **row} for row in rows]
                    false += [{**key, **row} for row in nulls]
    seconds = time.time() - start
    table = pd.DataFrame(exons)
    table["detected"] = table["detected"].astype(float)
    columns = ["predicted", "predicted with CNVs", "detected"]

    part1 = table.groupby(["targets per exon", "change", "in_pon"])[columns].mean()
    part1["exons"] = table.groupby(["targets per exon", "change", "in_pon"]).size().astype(float)
    print(
        f"Part 1. Mean predicted power and fraction detected ({args.replicates} replicates, "
        f"{len(table)} exons; in_pon: in the PoN of the run without CNV)\n"
    )
    print(markdown(part1, digits=3))

    table["class"] = pd.cut(table["predicted"], BINS, include_lowest=True).astype(str)
    part2 = table.groupby("class", sort=False)[columns].mean()
    part2["exons"] = table.groupby("class", sort=False).size().astype(float)
    order = sorted(part2.index, key=lambda label: float(label.strip("([").split(",")[0]))
    print("\nPart 2. By class of power predicted from the run without CNV\n")
    print(markdown(part2.reindex(order), digits=3))

    part3 = table.groupby(["limit", "class"])[columns].mean()
    part3["exons"] = table.groupby(["limit", "class"]).size().astype(float)
    print("\nPart 3. By route that bounds the power, and class\n")
    print(markdown(part3, digits=3))

    null = pd.DataFrame(false)
    null[["call", "PASS call"]] = null[["call", "PASS call"]].astype(float)
    part4 = null.groupby(["targets per exon", "noise", "in_pon"])[["call", "PASS call"]].mean()
    part4["samples"] = null.groupby(["targets per exon", "noise", "in_pon"]).size().astype(float)
    print("\nPart 4. Samples of the runs without CNV with a call (alpha = 0.05)\n")
    print(markdown(part4, digits=4))

    keys = ["in PoN with CNVs", "own variance by CNV"]
    part5 = table.groupby(keys)[["predicted", "detected"]].mean()
    part5["exons"] = table.groupby(keys).size().astype(float)
    print("\nPart 5. By membership in the PoN of the run with the CNVs, and own variance\n")
    print(markdown(part5, digits=3))

    detected = table["detected"].astype(bool)
    part6 = pd.crosstab([table["change"], detected], table["status"]).astype(float)
    print("\nPart 6. Status of the exons with a CNV in the run with the CNVs, by detection\n")
    print(markdown(part6, digits=0))
    print(f"\n{seconds:.0f} s")


if __name__ == "__main__":
    main()
