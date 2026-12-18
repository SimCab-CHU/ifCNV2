"""Calibration of the noise model, and target quality control by Isolation Forest.

Simulated runs of n samples: Poisson counts over 600 targets (10 chromosomes
of 60), target efficiencies log-normal around 400 reads, sample depths from
0.5 to 2, and extra-Poisson noise of standard deviation 0.08 x LogNormal(0,
0.3) in log space, different for each target. Two kinds of bad targets:

    hypervariable  5 % of targets, extra noise three times as large
    dropout        3 % of targets, halved in a random 25 % of the samples

Each run with bad targets has a twin without them. All go through
``normalize`` (no GC correction), ``select_pon`` and ``fit_noise``.

Part 1 gives the standard deviation of the z-scores (no sample carries a CNV)
at clean and hypervariable targets, with every variance moderated towards the prior
(own_variance_p = 0) and with the default, where a target whose variance is
above the prior (p < 0.05) keeps its own.

Part 2 scores the targets with an Isolation Forest (not part of ifcnv) on
three features of the PoN members: log(variance / prior), fraction of members
trimmed, and depth (lower is worse), each clipped from below at its 75th
percentile as for the PoN. It gives the fraction of targets above three score
thresholds, and, for comparison, the fraction with a Benjamini-Hochberg
q-value below 0.05 for a variance above the prior (``hypervariable``).

    python benchmarks/noise_simulation.py --replicates 10
"""

from __future__ import annotations

import argparse
import logging

import numpy as np
import pandas as pd
from sklearn.ensemble import IsolationForest

from ifcnv.config import NoiseConfig, NormalizeConfig
from ifcnv.counts import RunCounts
from ifcnv.noise import fit_noise
from ifcnv.normalize import normalize
from ifcnv.pon import select_pon
from ifcnv.targets import make_targets

KINDS = ("clean", "hypervariable", "dropout")
THRESHOLDS = (0.5, 0.6, 0.65)


def simulate(n: int, seed: int, bad_targets: bool) -> tuple[RunCounts, np.ndarray]:
    rng = np.random.default_rng(seed)
    n_chrom, per_chrom = 10, 60
    n_targets = n_chrom * per_chrom
    efficiency = rng.lognormal(np.log(400), 0.8, n_targets)
    extra_sd = 0.08 * rng.lognormal(0, 0.3, n_targets)
    kind = np.full(n_targets, "clean", dtype=object)
    if bad_targets:
        draw = rng.random(n_targets)
        kind[draw < 0.05] = "hypervariable"
        kind[(draw >= 0.05) & (draw < 0.08)] = "dropout"
    extra_sd[kind == "hypervariable"] *= 3
    depth = rng.uniform(0.5, 2, n)
    noise = np.exp(rng.normal(0, 1, (n_targets, n)) * extra_sd[:, None])
    dropped = (kind == "dropout")[:, None] & (rng.random((n_targets, n)) < 0.25)
    mean = efficiency[:, None] * depth[None, :] * noise * np.where(dropped, 0.5, 1.0)
    chrom = np.repeat([f"chr{i + 1}" for i in range(n_chrom)], per_chrom)
    starts = np.tile(np.arange(per_chrom) * 1000, n_chrom)
    targets = make_targets(chrom, starts, starts + 120)
    counts = pd.DataFrame(rng.poisson(mean), columns=[f"S{j:02d}" for j in range(n)])
    return RunCounts(targets, counts), kind


def forest_scores(noise_targets: pd.DataFrame, members: int) -> np.ndarray:
    features = pd.DataFrame(
        {
            "excess": 2 * np.log(noise_targets["sd_raw"] / noise_targets["sd_prior"]),
            "outliers": noise_targets["outliers"] / members,
            "low_depth": -noise_targets["depth"],
        }
    )
    values = features.clip(lower=features.quantile(0.75), axis=1).to_numpy()
    forest = IsolationForest(n_estimators=500, random_state=0).fit(values)
    return -forest.score_samples(values)


def analyse(run: RunCounts, kind: np.ndarray) -> list[dict]:
    normalized = normalize(run, NormalizeConfig(gc_correction=False))
    depth = normalized.log2_depth
    pon = select_pon(depth, run.targets)
    records = []
    for label, config in (("all moderated", NoiseConfig(own_variance_p=0)), ("default", None)):
        noise = fit_noise(pon.log2_ratio, depth, run.targets, pon, config)
        z = noise.z.to_numpy()
        for name in ("clean", "hypervariable"):  # dropouts are signal, not noise
            rows = kind == name
            if rows.any():
                records.append({"part": 1, "rule": label, "kind": name, "sd of z": z[rows].std()})
    targets = noise.targets
    scores = forest_scores(targets, len(pon.members))
    for name in KINDS:
        rows = kind == name
        if not rows.any():
            continue
        record = {"part": 2, "kind": name}
        for threshold in THRESHOLDS:
            record[f"forest > {threshold}"] = (scores[rows] > threshold).mean()
        record["hypervariable (q < 0.05)"] = targets["hypervariable"].to_numpy()[rows].mean()
        record["own variance (p < 0.05)"] = targets["own_variance"].to_numpy()[rows].mean()
        records.append(record)
    return records


def markdown(table: pd.DataFrame) -> str:
    header = [*table.index.names, *table.columns]
    lines = ["| " + " | ".join(map(str, header)) + " |", "|---" * len(header) + "|"]
    for index, row in table.iterrows():
        keys = index if isinstance(index, tuple) else (index,)
        cells = [*map(str, keys), *(f"{value:.3f}" for value in row)]
        lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--replicates", type=int, default=10)
    parser.add_argument("--sizes", type=int, nargs="+", default=[12, 24, 48])
    args = parser.parse_args()
    logging.getLogger("ifcnv").setLevel(logging.ERROR)

    records = []
    for n in args.sizes:
        for replicate in range(args.replicates):
            for bad_targets in (True, False):
                seed = 1000 * n + 2 * replicate + bad_targets
                run, kind = simulate(n, seed, bad_targets)
                for record in analyse(run, kind):
                    record["n"] = n
                    record["run"] = "with bad targets" if bad_targets else "clean"
                    records.append(record)
    table = pd.DataFrame(records)

    calibration = table[(table["part"] == 1) & (table["run"] == "with bad targets")]
    part1 = calibration.pivot_table(index=["n", "kind"], columns="rule", values="sd of z")
    print(f"Part 1. Standard deviation of z ({args.replicates} replicates)\n")
    print(markdown(part1[["all moderated", "default"]]))

    flags = table[table["part"] == 2].drop(columns=["part", "rule", "sd of z"])
    part2 = flags.groupby(["n", "run", "kind"], sort=False).mean()
    print(f"\nPart 2. Fraction of targets flagged ({args.replicates} replicates)\n")
    print(markdown(part2))


if __name__ == "__main__":
    main()
