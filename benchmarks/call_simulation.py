"""Calls: false calls per sample and CNVs found.

The simulated amplicon panels of ``segment_simulation.py`` (10 chromosomes,
15 genes, correlated extra-Poisson noise along genes, an offset per gene and
sample of standard deviation tau), with target names that carry the gene
(``G03_T0123``). Half of the samples carry one CNV each: inside a gene, of 1,
2, 3, 5 or 10 targets, with at least two targets of the gene on each side, or
a whole gene; a loss of one copy (log2 -1) in even replicates and a gain of
one copy (log2 0.58) in odd ones, so that every run size sees both.

Every run goes through ``normalize`` (no GC correction), ``select_pon``,
``fit_noise``, ``segment_run`` at alpha / 3 and ``call_run`` (germline), for
alpha = 0.05 and 0.01, as ``ifcnv call`` does.

Part 1 gives, for the samples without CNV, the fraction with at least one
call (the per-sample family-wise error rate, which alpha bounds), with at
least one call from the segments and from the single-target tests, and with
at least one call without a filter flag (``PASS`` in the VCF).

Part 2 gives, for each CNV size and change, the fraction found (a call of the
right type with a reciprocal overlap of at least 50 % in targets), found with
exact bounds, and found with the right copy number (1 for a loss, 3 for a
gain); part 2b, the fraction found at alpha = 0.05 by scenario; part 2c, the
fraction of samples with a CNV that get a call elsewhere.

    python benchmarks/call_simulation.py --replicates 10
"""

from __future__ import annotations

import argparse
import logging
import time

import numpy as np
import pandas as pd
from segment_simulation import make_panel, markdown, simulate

from ifcnv.call import FILTER_FLAGS, call_run
from ifcnv.config import CallConfig, NormalizeConfig
from ifcnv.noise import fit_noise
from ifcnv.normalize import normalize
from ifcnv.pon import select_pon
from ifcnv.segment import segment_run
from ifcnv.targets import make_targets

SIZES = (1, 2, 3, 5, 10, 0)  # 0: a whole gene
CHANGES = (-1.0, 0.58)
ALPHAS = (0.05, 0.01)


def placer(replicate: int):
    """CNV placement of one replicate: (sample, first, last, log2) for the
    first n // 2 samples, all losses or all gains."""
    change = CHANGES[replicate % len(CHANGES)]

    def place(gene: np.ndarray, n: int, rng: np.random.Generator):
        cnvs = []
        for j in range(n // 2):
            size = SIZES[j % len(SIZES)]
            if size == 0:
                rows = np.flatnonzero(gene == rng.choice(np.unique(gene)))
                cnvs.append((j, int(rows[0]), int(rows[-1]), change))
                continue
            genes = [g for g in np.unique(gene) if (gene == g).sum() >= size + 4]
            rows = np.flatnonzero(gene == rng.choice(genes))
            first = int(rng.integers(rows[0] + 2, rows[-1] - 2 - size + 2))
            cnvs.append((j, first, first + size - 1, change))
        return cnvs

    return place


def analyse(run, cnvs, gene: np.ndarray) -> tuple[list[dict], dict[str, float]]:
    targets = run.targets
    times = {}
    start = time.perf_counter()
    normalized = normalize(run, NormalizeConfig(gc_correction=False))
    pon = select_pon(normalized.log2_depth, targets)
    noise = fit_noise(pon.log2_ratio, normalized.log2_depth, targets, pon)
    times["normalize, PoN, noise"] = time.perf_counter() - start
    position = pd.Series(np.arange(len(targets)), index=targets["name"])
    sizes = np.bincount(gene)
    chromosomes = targets["chrom"].nunique()
    truth = {f"S{sample:02d}": (first, last, change) for sample, first, last, change in cnvs}
    records = []
    for alpha in ALPHAS:
        start = time.perf_counter()
        config = CallConfig(profile="germline", alpha=alpha)
        segmentation = segment_run(pon.log2_ratio, noise, targets, pon, config.segment_config())
        middle = time.perf_counter()
        result = call_run(
            pon.log2_ratio,
            targets,
            pon,
            noise,
            segmentation,
            config,
        )
        end = time.perf_counter()
        times[f"segment, alpha {alpha}"] = middle - start
        times[f"call, alpha {alpha}"] = end - middle
        calls = result.calls.assign(
            first=lambda d: position[d["first_target"]].to_numpy(),
            last=lambda d: position[d["last_target"]].to_numpy(),
            filtered=lambda d: d["flags"].map(
                lambda text: any(flag in FILTER_FLAGS for flag in str(text).split(",") if flag)
            ),
        )
        for sample, row in result.samples.iterrows():
            own = calls[calls["sample"] == sample]
            if sample not in truth:
                # Whole genes of a sample without CNV: t^2 against its
                # expectation under Student's t, df / (df - 2).
                genes = result.genes[(result.genes["sample"] == sample) & (result.genes["df"] > 2)]
                df = genes["df"].to_numpy(dtype=float)
                records.append(
                    {
                        "part": 1,
                        "alpha": alpha,
                        "in_pon": bool(row["in_pon"]),
                        "breakpoint": int(row["segments"]) > chromosomes,
                        "any call": len(own) > 0,
                        "segment call": bool((own["source"] == "segment").any()),
                        "single-target call": bool((own["source"] == "target").any()),
                        "PASS call": bool((~own["filtered"]).any()),
                        "gene t2": float(np.sum(genes["t"].to_numpy(dtype=float) ** 2)),
                        "gene expected t2": float(np.sum(df / (df - 2))),
                    }
                )
                continue
            first, last, change = truth[sample]
            width = last - first + 1
            overlap = (np.minimum(own["last"], last) - np.maximum(own["first"], first) + 1).clip(
                lower=0
            )
            reciprocal = np.minimum(overlap / width, overlap / own["targets"])
            kind = "DEL" if change < 0 else "DUP"
            hits = own[(reciprocal >= 0.5) & (own["type"] == kind)]
            exact = hits[(hits["first"] == first) & (hits["last"] == last)]
            whole = width == sizes[gene[first]]
            records.append(
                {
                    "part": 2,
                    "alpha": alpha,
                    "size": "gene" if whole else str(width),
                    "change": "loss" if change < 0 else "gain",
                    "found": len(hits) > 0,
                    "exact": len(exact) > 0,
                    "copy number": bool((hits["cn"] == (1 if change < 0 else 3)).any()),
                    "elsewhere": bool((overlap == 0).any()),
                }
            )
    return records, times


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--replicates", type=int, default=10)
    parser.add_argument("--sizes", type=int, nargs="+", default=[12, 24, 48])
    parser.add_argument(
        "--scenarios",
        nargs="+",
        default=["0:0", "0.07:0", "0.15:0", "0.15:0.5"],
        help="offset scenarios tau:spread",
    )
    args = parser.parse_args()
    scenarios = [tuple(map(float, item.split(":"))) for item in args.scenarios]
    logging.getLogger("ifcnv").setLevel(logging.ERROR)

    targets, gene, rho = make_panel()
    names = [f"G{g:02d}_{name}" for g, name in zip(gene, targets["name"], strict=True)]
    targets = make_targets(targets["chrom"], targets["start"], targets["end"], names)
    print(f"Panel: {len(targets)} targets, {gene.max() + 1} genes\n")
    records, timing = [], []
    for n in args.sizes:
        for tau, spread in scenarios:
            for replicate in range(args.replicates):
                seed = 100_000 * n + 1000 * round(100 * tau) + 100 * round(10 * spread) + replicate
                run, cnvs = simulate(
                    targets, gene, rho, n, tau, seed, spread, place=placer(replicate)
                )
                rows, times = analyse(run, cnvs, gene)
                key = {"n": n, "tau": tau, "spread": spread}
                records += [{**key, **row} for row in rows]
                timing.append({"n": n, **times})
    table = pd.DataFrame(records)
    index = ["n", "tau", "spread"]

    null = table[table["part"] == 1]
    columns = ["breakpoint", "any call", "segment call", "single-target call", "PASS call"]
    part1 = null.groupby([*index, "alpha"])[columns].mean()
    part1["samples"] = null.groupby([*index, "alpha"]).size().astype(float)
    print(
        f"Part 1. Samples without CNV with a breakpoint or a call ({args.replicates} replicates)\n"
    )
    print(markdown(part1, digits=3))
    by_pon = null.groupby(["n", "alpha", "in_pon"])[columns].mean()
    by_pon["samples"] = null.groupby(["n", "alpha", "in_pon"]).size().astype(float)
    print("\nPart 1b. The same by PoN membership (all scenarios)\n")
    print(markdown(by_pon, digits=3))
    genes = null[null["alpha"] == ALPHAS[0]].groupby([*index, "in_pon"])
    part1c = (genes["gene t2"].sum() / genes["gene expected t2"].sum()).to_frame("t2 ratio")
    part1c["samples"] = genes.size().astype(float)
    print(
        "\nPart 1c. Whole genes of samples without CNV: sum of t^2 over its expectation "
        f"df / (df - 2), by PoN membership (alpha {ALPHAS[0]})\n"
    )
    print(markdown(part1c, digits=2))

    found = table[table["part"] == 2]
    order = [str(size) for size in SIZES if size] + ["gene"]
    part2 = (
        found.groupby(["alpha", "size", "change"])[["found", "exact", "copy number"]]
        .mean()
        .reindex(order, level="size")
    )
    print(f"\nPart 2. CNVs found, all scenarios and run sizes ({args.replicates} replicates)\n")
    print(markdown(part2, digits=2))
    part2b = found[found["alpha"] == ALPHAS[0]].pivot_table(
        index=["size", "change"], columns=["tau", "spread"], values="found", aggfunc="mean"
    )
    part2b.columns = [f"{tau}:{spread}" for tau, spread in part2b.columns]
    print(f"\nPart 2b. CNVs found at alpha = {ALPHAS[0]}, by scenario tau:spread\n")
    print(markdown(part2b.reindex(order, level="size"), digits=2))
    part2c = found.groupby([*index, "alpha"])[["elsewhere"]].mean()
    print("\nPart 2c. Samples with a CNV that get a call elsewhere\n")
    print(markdown(part2c, digits=3))

    seconds = pd.DataFrame(timing).groupby("n").median()
    print("\nMedian seconds per run\n")
    print(markdown(seconds, digits=2))


if __name__ == "__main__":
    main()
