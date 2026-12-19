"""Offset variance of a contrast: type I error of the level test by estimator.

The variance v of the gene offsets of a contrast is estimated from its values
in the PoN members, L_i ~ N(0, N_i + v), N_i the noise of the model
(``ifcnv.call.offset_variance``). A sample outside the PoN then has the
contrast N(0, n + v), tested with the standard error sqrt(n + v_hat) and
Student's t with Satterthwaite's degrees of freedom, at the level of one
test of ``ifcnv call`` (alpha / 3 over 30 segments). Given v_hat, the
probability of a false call is exact; the table gives its mean over
simulated sets of members, divided by the nominal level (1: calibrated), and
the median of v_hat / v.

Estimators, all maximum likelihood on the members kept:

    iterated trimming     members beyond the 99.9 % quantile left out, from a
                          start set by the median of L^2, then again with each
                          new estimate until the set kept no longer changes
                          (the first version of the calling stage)
    all members           no member left out
    one pass              members left out once, from the larger of the
                          median start and the offset model's value (here the
                          true v): ``ifcnv.call.offset_variance``
    one pass, model / 2   the same with a model value half the true v

    python benchmarks/offset_variance_simulation.py --replicates 20000
"""

from __future__ import annotations

import argparse
import math

import numpy as np
import pandas as pd
from scipy import stats
from segment_simulation import markdown

from ifcnv.call import _ml_variance, offset_variance
from ifcnv.config import ALPHA_PARTS
from ifcnv.segment import CHI2_1_MEDIAN, OUTLIER_CHI2

SCENARIOS = (  # members, true v, noise of the members and of the tested sample
    (17, 0.0049, 0.0008),
    (17, 0.0049, 0.003),
    (10, 0.0049, 0.0008),
    (40, 0.0049, 0.0008),
    (17, 0.0005, 0.0008),
)


def iterated_trimming(values: np.ndarray, noise: np.ndarray) -> tuple[float, float]:
    v = max(0.0, float(np.median(values**2) / CHI2_1_MEDIAN - np.median(noise)))
    kept = np.ones(len(values), dtype=bool)
    for _ in range(20):
        new = values**2 <= OUTLIER_CHI2 * (noise + v)
        v = _ml_variance(values[new], noise[new])
        if (new == kept).all():
            break
        kept = new
    return v, 0.5 * float(np.sum((noise[kept] + v) ** -2.0))


def estimates(values: np.ndarray, noise: np.ndarray, v_true: float) -> dict[str, tuple]:
    v_all = _ml_variance(values, noise)
    result = {
        "iterated trimming": iterated_trimming(values, noise),
        "all members": (v_all, 0.5 * float(np.sum((noise + v_all) ** -2.0))),
    }
    for name, start in (("one pass", v_true), ("one pass, model / 2", v_true / 2)):
        estimate = offset_variance(values, noise, 5, start=start)
        # Too few members kept: the calling stage takes the model's value.
        result[name] = (start, math.inf) if estimate is None else estimate[:2]
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--replicates", type=int, default=20_000)
    parser.add_argument("--alpha", type=float, default=0.05)
    parser.add_argument("--segments", type=int, default=30)
    args = parser.parse_args()
    level = args.alpha / ALPHA_PARTS / args.segments
    rng = np.random.default_rng(0)
    rows = []
    for members, v_true, n_noise in SCENARIOS:
        rates: dict[str, list[float]] = {}
        ratios: dict[str, list[float]] = {}
        for _ in range(args.replicates):
            noise = n_noise * rng.uniform(0.7, 1.3, members)
            values = rng.normal(0, np.sqrt(noise + v_true))
            for name, (v, information) in estimates(values, noise, v_true).items():
                variance = n_noise + v
                df = min(1e6, max(1.0, 2 * variance**2 * information))
                critical = stats.t.isf(level / 2, df)
                rate = 2 * stats.norm.sf(critical * math.sqrt(variance / (n_noise + v_true)))
                rates.setdefault(name, []).append(rate)
                ratios.setdefault(name, []).append(v / v_true)
        for name in rates:
            rows.append(
                {
                    "members": members,
                    "v": v_true,
                    "noise": n_noise,
                    "estimator": name,
                    "false calls / nominal": np.mean(rates[name]) / level,
                    "median v_hat / v": float(np.median(ratios[name])),
                }
            )
    table = pd.DataFrame(rows).set_index(["members", "v", "noise", "estimator"])
    print(
        f"Level test of one segment at {level:.2e} ({args.alpha} / {ALPHA_PARTS} over "
        f"{args.segments} segments), {args.replicates} sets of members per scenario\n"
    )
    print(markdown(table, digits=2))


if __name__ == "__main__":
    main()
