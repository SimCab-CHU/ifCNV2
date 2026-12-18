"""Segmentation: false breakpoints, t-statistics and sensitivity.

Simulated amplicon panels: 10 chromosomes carrying 15 genes (two genes, 1 Mb
apart, on odd chromosomes), 8 to 20 exons per gene, 3 kb apart, and 1 to 4
overlapping amplicons of 150 bp per exon, 100 bp apart. Counts are Poisson,
with target efficiencies log-normal around 400 reads, sample depths from 0.5
to 2, and extra-Poisson noise of standard deviation 0.12 x LogNormal(0, 0.3)
(log2) that follows a Gauss-Markov chain along each gene:

    overlapping amplicons    rho = 0.85, except 10 % of the pairs: rho = 0
    neighbouring exons       rho = 0.3
    neighbouring genes       rho = 0

Each gene of each sample also carries an offset of standard deviation tau
(log2). Half of the samples carry one CNV each, inside a gene, of 1, 2, 5 or
20 targets, alternately a loss (log2 -1) and a gain (log2 0.58), with at
least two targets of the gene on each side.

Every run goes through ``normalize`` (no GC correction), ``select_pon``,
``fit_noise`` and ``segment_run`` with four settings:

    independent   rho = 0 everywhere (max_rho = 0), alpha = 0.05
    class         one rho per distance class (no per-pair estimate), alpha = 0.05
    pair          the default: per-pair rho shrunk to its class, alpha = 0.05
    pair 0.01     the default with alpha = 0.01

Part 1 checks the calibration of the penalty itself: on profiles simulated
from the fitted model (within-block noise, correlations and gene offsets of
the run; not from the counts), the fraction that get at least one breakpoint
with the penalty of the run, against alpha.

Part 2 gives, for samples without CNV, the fraction with at least one
breakpoint, the standard deviation of t over the segments that span a
whole one-gene chromosome (1 if t is calibrated; ``pair, no offset`` is the
default without the gene offset in the standard error) and, for the default,
over the segments that span a whole two-gene chromosome (``pair, two
genes``), and the number of breakpoints at a boundary between two genes and
inside genes.

Part 3 gives, for each CNV size and sign, in runs without gene offsets
(the first tau), the fraction found (a segment with a reciprocal overlap of at
least 50 % and the sign of the CNV), the fraction found with exact bounds, and
the median |t| of the segments found; part 3b, the fraction found by the
default for every tau.

    python benchmarks/segment_simulation.py --replicates 10
"""

from __future__ import annotations

import argparse
import logging
import math

import numpy as np
import pandas as pd

from ifcnv.config import NormalizeConfig, SegmentConfig
from ifcnv.counts import RunCounts
from ifcnv.noise import fit_noise
from ifcnv.normalize import normalize
from ifcnv.pon import chromosome_blocks, select_pon
from ifcnv.segment import (
    Chain,
    neighbour_gaps,
    null_profiles,
    optimal_partition,
    segment_run,
)
from ifcnv.targets import make_targets

SIZES = (1, 2, 5, 20)
SIGNS = (-1.0, 0.58)
SETTINGS = {
    "independent": SegmentConfig(max_rho=0.0),
    "class": SegmentConfig(min_pair_members=1_000_000),
    "pair": SegmentConfig(),
    "pair 0.01": SegmentConfig(alpha=0.01),
}


def make_panel() -> tuple[pd.DataFrame, np.ndarray, np.ndarray]:
    """Targets, gene of each target, and the true rho of each pair of neighbours."""
    rng = np.random.default_rng(0)
    chrom, start, gene = [], [], []
    g = 0
    for c in range(1, 11):
        position = 1_000_000
        for _ in range(2 if c % 2 else 1):
            for _ in range(rng.integers(8, 21)):
                for _ in range(rng.integers(1, 5)):
                    chrom.append(f"chr{c}")
                    start.append(position)
                    gene.append(g)
                    position += 100
                position += 3_000
            position += 1_000_000
            g += 1
    starts = np.asarray(start)
    names = [f"T{i:04d}" for i in range(len(starts))]
    targets = make_targets(chrom, starts, starts + 150, names)
    gaps = neighbour_gaps(targets)
    rho = np.where(gaps < 0, 0.85, np.where(gaps < 10_000, 0.3, 0.0))
    rho[(gaps < 0) & (rng.random(len(gaps)) < 0.1)] = 0.0
    rho[~np.isfinite(gaps)] = 0.0
    return targets, np.asarray(gene), rho


def place_cnvs(
    gene: np.ndarray, n: int, rng: np.random.Generator
) -> list[tuple[int, int, int, float]]:
    """One CNV in each of the first n // 2 samples: (sample, first, last, log2)."""
    cnvs = []
    for j in range(n // 2):
        size = SIZES[j % len(SIZES)]
        log2 = SIGNS[(j // len(SIZES)) % len(SIGNS)]
        genes = [g for g in np.unique(gene) if (gene == g).sum() >= size + 4]
        rows = np.flatnonzero(gene == rng.choice(genes))
        first = int(rng.integers(rows[0] + 2, rows[-1] - 2 - size + 2))
        cnvs.append((j, first, first + size - 1, log2))
    return cnvs


def simulate(
    targets: pd.DataFrame,
    gene: np.ndarray,
    rho: np.ndarray,
    n: int,
    tau: float,
    seed: int,
) -> tuple[RunCounts, list[tuple[int, int, int, float]]]:
    rng = np.random.default_rng(seed)
    n_targets = len(targets)
    efficiency = rng.lognormal(np.log(400), 0.8, n_targets)
    extra_sd = 0.12 * rng.lognormal(0, 0.3, n_targets)
    depth = rng.uniform(0.5, 2, n)
    unit = rng.standard_normal((n_targets, n))
    for t in range(1, n_targets):
        unit[t] = rho[t - 1] * unit[t - 1] + math.sqrt(1 - rho[t - 1] ** 2) * unit[t]
    log2 = unit * extra_sd[:, None] + tau * rng.standard_normal((gene.max() + 1, n))[gene]
    cnvs = place_cnvs(gene, n, rng)
    for sample, first, last, change in cnvs:
        log2[first : last + 1, sample] += change
    mean = efficiency[:, None] * depth[None, :] * np.exp2(log2)
    counts = pd.DataFrame(rng.poisson(mean), columns=[f"S{j:02d}" for j in range(n)])
    return RunCounts(targets, counts), cnvs


def realised_alpha(result, targets: pd.DataFrame, profiles: int, seed: int) -> float:
    """Fraction of profiles simulated from the fitted model (a typical sample)
    that get a breakpoint with the penalty of the run."""
    sigma, rho, blocks, tau = result.typical_sd, result.rho, result.blocks, result.offset_sd
    rng = np.random.default_rng(seed)
    any_breakpoint = np.zeros(profiles, dtype=bool)
    for rows in chromosome_blocks(targets["chrom"].to_numpy()):
        r, b = rho[rows.start : rows.stop - 1], blocks[rows]
        x = null_profiles(sigma[rows], r, profiles, rng, b, tau)
        chain = Chain(x, sigma[rows], r, b, tau**2)
        any_breakpoint |= np.array([len(s) > 1 for s in optimal_partition(chain, result.penalty)])
    return float(any_breakpoint.mean())


def analyse(run: RunCounts, cnvs, gene: np.ndarray, part1: bool) -> list[dict]:
    targets = run.targets
    normalized = normalize(run, NormalizeConfig(gc_correction=False))
    pon = select_pon(normalized.log2_depth, targets)
    noise = fit_noise(pon.log2_ratio, normalized.log2_depth, targets, pon)
    position = pd.Series(np.arange(len(targets)), index=targets["name"])
    chrom = targets["chrom"].to_numpy()
    genes_of = {c: len(np.unique(gene[chrom == c])) for c in np.unique(chrom)}
    one_gene = {c: int((chrom == c).sum()) for c, k in genes_of.items() if k == 1}
    two_genes = {c: int((chrom == c).sum()) for c, k in genes_of.items() if k == 2}
    with_cnv = {f"S{sample:02d}" for sample, *_ in cnvs}
    records = []
    for setting, config in SETTINGS.items():
        result = segment_run(pon.log2_ratio, noise, targets, pon, config)
        if part1 and setting in ("pair", "pair 0.01"):
            records.append(
                {
                    "part": 1,
                    "alpha": config.alpha,
                    "realised": realised_alpha(result, targets, 4000, seed=1),
                }
            )
        segments = result.segments.assign(
            first=lambda d: position[d["first_target"]].to_numpy(),
            last=lambda d: position[d["last_target"]].to_numpy(),
        )
        null = result.samples.drop(index=list(with_cnv))
        if setting == "pair":
            starts = segments.loc[~segments["sample"].isin(with_cnv), "first"].to_numpy()
            starts = starts[(starts > 0) & (chrom[starts - 1] == chrom[starts])]
            boundary = int((gene[starts] != gene[starts - 1]).sum())
            records.append(
                {"part": "2c", "between genes": boundary, "inside genes": len(starts) - boundary}
            )
        for sample, row in null.iterrows():
            records.append(
                {
                    "part": 2,
                    "setting": setting,
                    "sample": sample,
                    "breakpoint": row["breakpoints"] > 0,
                }
            )
        whole = segments[
            ~segments["sample"].isin(with_cnv)
            & segments["chrom"].isin(list(one_gene))
            & (segments["targets"] == segments["chrom"].map(one_gene))
        ]
        records += [{"part": "t", "setting": setting, "t": t} for t in whole["t"]]
        if setting == "pair":
            unoffset = whole["log2_ratio"] / np.sqrt(whole["se"] ** 2 - result.offset_sd**2)
            records += [{"part": "t", "setting": "pair, no offset", "t": t} for t in unoffset]
            spanning = segments[
                ~segments["sample"].isin(with_cnv)
                & segments["chrom"].isin(list(two_genes))
                & (segments["targets"] == segments["chrom"].map(two_genes))
            ]
            records += [{"part": "t", "setting": "pair, two genes", "t": t} for t in spanning["t"]]
        for sample, first, last, change in cnvs:
            own = segments[segments["sample"] == f"S{sample:02d}"]
            overlap = (np.minimum(own["last"], last) - np.maximum(own["first"], first) + 1).clip(
                lower=0
            )
            reciprocal = np.minimum(overlap / (last - first + 1), overlap / own["targets"])
            hits = own[(reciprocal >= 0.5) & (np.sign(own["log2_ratio"]) == np.sign(change))]
            exact = hits[(hits["first"] == first) & (hits["last"] == last)]
            records.append(
                {
                    "part": 3,
                    "setting": setting,
                    "size": last - first + 1,
                    "change": "loss" if change < 0 else "gain",
                    "found": len(hits) > 0,
                    "exact": len(exact) > 0,
                    "abs t": float(hits["t"].abs().max()) if len(hits) else math.nan,
                }
            )
    return records


def markdown(table: pd.DataFrame, digits: int = 3) -> str:
    header = [*table.index.names, *table.columns]
    lines = ["| " + " | ".join(map(str, header)) + " |", "|---" * len(header) + "|"]
    for index, row in table.iterrows():
        keys = index if isinstance(index, tuple) else (index,)
        cells = [*map(str, keys), *(f"{value:.{digits}f}" for value in row)]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--replicates", type=int, default=10)
    parser.add_argument("--sizes", type=int, nargs="+", default=[12, 24, 48])
    parser.add_argument("--taus", type=float, nargs="+", default=[0.0, 0.07, 0.15])
    args = parser.parse_args()
    logging.getLogger("ifcnv").setLevel(logging.ERROR)

    targets, gene, rho = make_panel()
    gaps = neighbour_gaps(targets)
    overlap = np.nan_to_num(gaps, nan=1e9) < 0
    print(
        f"Panel: {len(targets)} targets, {gene.max() + 1} genes, "
        f"{overlap.sum()} overlapping pairs ({(overlap & (rho == 0)).sum()} with rho = 0)\n"
    )
    records = []
    for n in args.sizes:
        for tau in args.taus:
            for replicate in range(args.replicates):
                seed = 100_000 * n + 1000 * round(100 * tau) + replicate
                run, cnvs = simulate(targets, gene, rho, n, tau, seed)
                for record in analyse(run, cnvs, gene, part1=replicate == 0):
                    records.append({"n": n, "tau": tau, **record})
    table = pd.DataFrame(records)

    part1 = table[table["part"] == 1].pivot_table(
        index=["n", "tau"], columns="alpha", values="realised"
    )
    print("Part 1. Fraction of profiles simulated from the fitted model with a breakpoint")
    print("(first replicate, 4000 profiles; columns: alpha)\n")
    print(markdown(part1))

    part2 = table[table["part"] == 2].pivot_table(
        index=["n", "tau"], columns="setting", values="breakpoint", aggfunc="mean"
    )[list(SETTINGS)]
    counts = table[(table["part"] == 2) & (table["setting"] == "pair")].groupby(["n", "tau"]).size()
    print(f"\nPart 2a. Samples without CNV with a breakpoint ({args.replicates} replicates)\n")
    print(markdown(part2.assign(samples=counts.astype(float)), digits=3))

    part_t = table[table["part"] == "t"].pivot_table(
        index=["n", "tau"], columns="setting", values="t", aggfunc="std"
    )[[*SETTINGS, "pair, no offset", "pair, two genes"]]
    print("\nPart 2b. Standard deviation of t, whole chromosomes of samples without CNV\n")
    print(markdown(part_t, digits=2))

    part2c = table[table["part"] == "2c"].groupby(["n", "tau"])[["between genes", "inside genes"]]
    print("\nPart 2c. Breakpoints in samples without CNV (pair, alpha = 0.05), all replicates\n")
    print(markdown(part2c.sum().astype(float), digits=0))

    hits = table[(table["part"] == 3) & (table["tau"] == min(args.taus))]
    found = hits.pivot_table(
        index=["size", "change"], columns="setting", values="found", aggfunc="mean"
    )[list(SETTINGS)]
    exact = hits.pivot_table(
        index=["size", "change"], columns="setting", values="exact", aggfunc="mean"
    )[list(SETTINGS)]
    abs_t = hits.pivot_table(
        index=["size", "change"], columns="setting", values="abs t", aggfunc="median"
    )[["pair"]]
    part3 = found.add_suffix(": found").join(exact[["pair"]].add_suffix(": exact"))
    print(f"\nPart 3. CNVs found, tau = {min(args.taus)}, all n ({args.replicates} replicates)\n")
    print(markdown(part3.join(abs_t.add_suffix(": median |t|")), digits=2))

    by_tau = table[(table["part"] == 3) & (table["setting"] == "pair")].pivot_table(
        index=["size", "change"], columns="tau", values="found", aggfunc="mean"
    )
    print(f"\nPart 3b. CNVs found by the default (pair), by tau ({args.replicates} replicates)\n")
    print(markdown(by_tau, digits=2))


if __name__ == "__main__":
    main()
