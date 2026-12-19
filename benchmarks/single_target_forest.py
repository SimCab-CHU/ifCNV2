"""Single targets: Isolation Forest against the z-test.

ifCNV 0.2 flags single targets with an Isolation Forest. Here both detectors
get the same input: the standardised deletion residual z of each tested
target of a sample (``ifcnv.call.deletion_residuals``), standard normal
without CNV, for n targets (387 in the example run of ifCNV 0.2).

A. One forest fitted on the pooled residuals of a run of m samples: its
   anomaly score against z.

B. One forest per sample, as ifCNV 0.2 does: with the settings of ifCNV 0.2
   (scikit-learn's defaults, 100 trees of 256 targets) and with 500 trees
   grown on all the targets. The threshold is the 1 - alpha / 3 quantile of
   the highest score of a sample without CNV, over simulated samples, so that
   the forest makes a false call in a sample with probability alpha / 3, as
   the z-test does. Then, for one target of expected residual -d (the others
   standard normal), the fraction of samples in which that target is called
   and in which another one is.

C. The z-test of ``ifcnv.call``: |z| above the 1 - alpha / (6 n) normal
   quantile (Bonferroni over the n targets at alpha / 3); its power is exact.

    python benchmarks/single_target_forest.py --null 400 --replicates 150
"""

from __future__ import annotations

import argparse
import time

import numpy as np
import pandas as pd
from scipy import stats
from segment_simulation import markdown
from sklearn.ensemble import IsolationForest

from ifcnv.config import ALPHA_PARTS

SETTINGS = {
    "ifCNV 0.2: 100 trees of 256 targets": (100, "auto"),
    "500 trees of all the targets": (500, 1.0),
}
SIZES = (3.5, 4.0, 4.5, 5.0, 6.0)


def scores(z: np.ndarray, trees: int, max_samples, seed: int) -> np.ndarray:
    """Anomaly scores (higher: more anomalous) of a forest fitted to z."""
    forest = IsolationForest(n_estimators=trees, max_samples=max_samples, random_state=seed)
    forest.fit(z[:, None])
    return -forest.score_samples(z[:, None])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--targets", type=int, default=387)
    parser.add_argument("--samples", type=int, default=22, help="samples pooled in part A")
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--null", type=int, default=400, help="samples without CNV per setting")
    parser.add_argument("--replicates", type=int, default=150, help="samples per event size")
    args = parser.parse_args()
    n, level = args.targets, args.alpha / ALPHA_PARTS
    rng = np.random.default_rng(0)

    pooled = rng.standard_normal(n * args.samples)
    forest = IsolationForest(n_estimators=500, random_state=0).fit(pooled[:, None])
    grid = np.array([0, 1, 2, 2.5, 3, 3.5, 4, 4.5, 5, 6, 8, 12], dtype=float)
    part_a = pd.DataFrame({"score": -forest.score_samples(grid[:, None])}, index=grid)
    part_a.index.name = "z"
    print(
        f"Part A. One forest (500 trees) fitted on {n * args.samples} pooled residuals "
        f"(largest |z|: {np.abs(pooled).max():.2f}): anomaly score against z\n"
    )
    print(markdown(part_a.T.rename_axis("z"), digits=3))

    threshold_z = stats.norm.isf(level / (2 * n))
    rows = []
    for name, (trees, max_samples) in SETTINGS.items():
        start = time.perf_counter()
        null_max = np.array(
            [scores(rng.standard_normal(n), trees, max_samples, k).max() for k in range(args.null)]
        )
        seconds = (time.perf_counter() - start) / args.null
        threshold = float(np.quantile(null_max, 1 - level))
        for d in SIZES:
            called = elsewhere = 0
            for k in range(args.replicates):
                z = rng.standard_normal(n)
                z[0] = -d + rng.standard_normal()
                s = scores(z, trees, max_samples, 1_000_000 + k)
                called += s[0] > threshold
                elsewhere += (s[1:] > threshold).any()
            rows.append(
                {
                    "detector": name,
                    "d": d,
                    "called": called / args.replicates,
                    "other target called": elsewhere / args.replicates,
                    "threshold": threshold,
                    "seconds per fit": seconds,
                }
            )
    for d in SIZES:
        power = stats.norm.cdf(d - threshold_z) + stats.norm.sf(d + threshold_z)
        rows.append(
            {
                "detector": f"z-test: |z| > {threshold_z:.2f}",
                "d": d,
                "called": power,
                "other target called": level * (n - 1) / n,
                "threshold": threshold_z,
                "seconds per fit": 0.0,
            }
        )
    table = pd.DataFrame(rows).set_index(["detector", "d"])
    print(
        f"\nParts B and C. One target of expected residual -d among {n}; forests calibrated "
        f"on {args.null} samples without CNV at alpha / {ALPHA_PARTS} = {level:.4f}; "
        f"{args.replicates} samples per d\n"
    )
    print(markdown(table, digits=3))


if __name__ == "__main__":
    main()
