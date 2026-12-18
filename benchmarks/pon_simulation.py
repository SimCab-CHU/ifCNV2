"""How often the panel-of-normals selection leaves out abnormal and normal samples.

Simulated runs of n samples (Poisson counts, 10 chromosomes of 30 targets,
target efficiencies log-normal around 800 reads, sample depths from 0.5 to 2).
In each "abnormal" run, eight samples differ from the others:

    S00  amplification x4 over 20 targets      S04  extra noise, sd 0.3 (log)
    S01  deletion x0.5 over 3 targets          S05  extra noise, sd 0.15 (log)
    S02  deletion x0.5 of 1 target             S06  shallow: depth x0.03
    S03  gain x1.5 over 30 targets             S07  homozygous deletion, 5 targets

Each abnormal run has a "null" twin without them. Both go through
``normalize`` (no GC correction) and ``select_pon`` with the default settings.
The table gives, over the replicates, the fraction of each kind of sample left
out of the PoN, and the mean PoN size.

    python benchmarks/pon_simulation.py --replicates 20
"""

from __future__ import annotations

import argparse
import logging
import time

import numpy as np
import pandas as pd

from ifcnv.config import NormalizeConfig
from ifcnv.counts import RunCounts
from ifcnv.normalize import normalize
from ifcnv.pon import select_pon
from ifcnv.targets import make_targets

ABNORMAL = {
    "S00": "amplification x4, 20 targets",
    "S01": "deletion x0.5, 3 targets",
    "S02": "deletion x0.5, 1 target",
    "S03": "gain x1.5, 30 targets",
    "S04": "extra noise, sd 0.3",
    "S05": "extra noise, sd 0.15",
    "S06": "shallow, depth x0.03",
    "S07": "homozygous deletion, 5 targets",
}


def simulate(n: int, seed: int, abnormal: bool) -> RunCounts:
    rng = np.random.default_rng(seed)
    n_chrom, per_chrom = 10, 30
    n_targets = n_chrom * per_chrom
    efficiency = rng.lognormal(np.log(800), 0.6, n_targets)
    depth = rng.uniform(0.5, 2.0, n)
    factor = np.ones((n_targets, n))
    extra = np.zeros((n_targets, n))
    if abnormal:
        factor[0:20, 0] = 4.0
        factor[40:43, 1] = 0.5
        factor[70, 2] = 0.5
        factor[90:120, 3] = 1.5
        extra[:, 4] = rng.normal(0, 0.3, n_targets)
        extra[:, 5] = rng.normal(0, 0.15, n_targets)
        depth[6] *= 0.03
        factor[200:205, 7] = 0.0
    counts = rng.poisson(efficiency[:, None] * depth[None, :] * factor * np.exp(extra))
    chrom = np.repeat([f"chr{i + 1}" for i in range(n_chrom)], per_chrom)
    starts = np.tile(np.arange(per_chrom) * 1000, n_chrom)
    targets = make_targets(chrom, starts, starts + 120)
    samples = [f"S{j:02d}" for j in range(n)]
    return RunCounts(targets, pd.DataFrame(counts, columns=samples))


def left_out(run: RunCounts) -> pd.Series:
    normalized = normalize(run, NormalizeConfig(gc_correction=False))
    result = select_pon(normalized.log2_depth, run.targets)
    return ~result.samples["in_pon"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--replicates", type=int, default=20)
    parser.add_argument("--sizes", type=int, nargs="+", default=[12, 24, 48])
    args = parser.parse_args()
    logging.getLogger("ifcnv").setLevel(logging.ERROR)

    rows = []
    for n in args.sizes:
        started = time.perf_counter()
        records = []
        for replicate in range(args.replicates):
            out = left_out(simulate(n, seed=1000 * n + replicate, abnormal=True))
            null = left_out(simulate(n, seed=2000 * n + replicate, abnormal=False))
            record = {label: out[sample] for sample, label in ABNORMAL.items()}
            record["normal samples (abnormal run)"] = out.drop(list(ABNORMAL)).mean()
            record["normal samples (null run)"] = null.mean()
            record["PoN size (abnormal run)"] = n - out.sum()
            record["PoN size (null run)"] = n - null.sum()
            records.append(record)
        seconds = (time.perf_counter() - started) / (2 * args.replicates)
        summary = pd.DataFrame(records).mean().rename(f"n = {n}")
        rows.append(summary)
        print(f"n = {n}: {seconds:.2f} s per run", flush=True)
    table = pd.concat(rows, axis=1)
    print(f"\nFraction left out of the PoN ({args.replicates} replicates)\n")
    print(markdown(table))


def markdown(table: pd.DataFrame) -> str:
    lines = ["| | " + " | ".join(table.columns) + " |", "|---" * (len(table.columns) + 1) + "|"]
    for label, row in table.iterrows():
        lines.append(f"| {label} | " + " | ".join(f"{value:.2f}" for value in row) + " |")
    return "\n".join(lines)


if __name__ == "__main__":
    main()
