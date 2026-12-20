"""Single targets: tail of the p-values of their tests in runs without CNV.

The simulated amplicon panels of ``segment_simulation.py``, as in
``call_simulation.py`` (599 targets in 15 genes, correlated noise along
genes, an offset per gene and sample of standard deviation tau), without
CNV. Every run goes through ``normalize`` (no GC correction), ``select_pon``,
``fit_noise``, ``segment_run`` at alpha / 3 and ``call_run`` (germline,
alpha = 0.05). In each sample, the single-target tests of ``call_run`` (the
shift of each target from the other targets of its piece, in the pieces
outside the significant segments) get their two-sided p-value under
Student's t with the degrees of freedom that ``call_run`` uses (those of the
target's moderated variance, which include the prior's, d0), and with the
degrees of freedom of the target's own variance only (n - 2 for a PoN
member, n - 1 otherwise).

It prints the prior degrees of freedom d0 of the runs, the fraction of
p-values below 1e-2 to 1e-5 over its expectation, with either degrees of
freedom, by tau and PoN membership, and the fraction of samples with a
single-target call (expected: alpha / 3 or below).

    python benchmarks/single_target_tail.py --replicates 10
"""

from __future__ import annotations

import argparse
import logging

import numpy as np
import pandas as pd
from scipy import stats
from segment_simulation import make_panel, markdown, simulate

from ifcnv.call import call_run, deletion_residuals, merge_ranges, run_model
from ifcnv.config import CallConfig, NormalizeConfig
from ifcnv.noise import fit_noise
from ifcnv.normalize import normalize
from ifcnv.pon import select_pon
from ifcnv.segment import segment_run
from ifcnv.targets import make_targets

THRESHOLDS = (1e-2, 1e-3, 1e-4, 1e-5)


def no_cnv(gene: np.ndarray, n: int, rng: np.random.Generator) -> list:
    return []


def analyse(run, n: int) -> tuple[list[pd.DataFrame], list[dict], float]:
    """The p-values of the single-target tests of each sample of a run, the
    samples (membership, single-target call) and the prior's d0."""
    targets = run.targets
    position = pd.Series(np.arange(len(targets)), index=targets["name"])
    normalized = normalize(run, NormalizeConfig(gc_correction=False))
    pon = select_pon(normalized.log2_depth, targets)
    noise = fit_noise(pon.log2_ratio, normalized.log2_depth, targets, pon)
    config = CallConfig(profile="germline", alpha=0.05)
    segmentation = segment_run(pon.log2_ratio, noise, targets, pon, config.segment_config())
    result = call_run(pon.log2_ratio, targets, pon, noise, segmentation, config)
    sums, _, sd_df = run_model(pon.log2_ratio, pon, noise, segmentation, config)
    in_pon = pon.samples.loc[list(pon.log2_ratio.columns), "in_pon"].to_numpy(dtype=bool)
    tests, samples = [], []
    for column, sample in enumerate(pon.log2_ratio.columns):
        own = result.segments[result.segments["sample"] == sample]
        quiet = merge_ranges(
            [
                (int(position[first]), int(position[last]))
                for first, last, significant in zip(
                    own["first_target"], own["last_target"], own["significant"], strict=True
                )
                if not significant
            ]
        )
        a, b = sums.block_runs(quiet)
        tested, delta, se = deletion_residuals(
            sums, column, list(zip(a.tolist(), b.tolist(), strict=True))
        )
        t = np.abs(delta / se)
        df = sd_df[tested, column]
        own_df = np.minimum(df, n - 2 if in_pon[column] else n - 1)
        tests.append(
            pd.DataFrame(
                {
                    "member": bool(in_pon[column]),
                    "p": 2 * stats.t.sf(t, df),
                    "p own df": 2 * stats.t.sf(t, own_df),
                }
            )
        )
        calls = result.calls[result.calls["sample"] == sample]
        samples.append(
            {
                "member": bool(in_pon[column]),
                "single-target call": bool((calls["source"] == "target").any()),
            }
        )
    return tests, samples, float(noise.prior_df)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--replicates", type=int, default=10)
    parser.add_argument("--samples", type=int, default=24)
    parser.add_argument("--taus", type=float, nargs="+", default=[0.0, 0.07, 0.15])
    args = parser.parse_args()
    logging.getLogger("ifcnv").setLevel(logging.ERROR)

    targets, gene, rho = make_panel()
    names = [f"G{g:02d}_{name}" for g, name in zip(gene, targets["name"], strict=True)]
    targets = make_targets(targets["chrom"], targets["start"], targets["end"], names)
    n = args.samples
    tests, samples, priors = [], [], []
    for tau in args.taus:
        for replicate in range(args.replicates):
            seed = 888_000 + 1000 * round(100 * tau) + replicate
            run, _ = simulate(targets, gene, rho, n, tau, seed, 0.0, place=no_cnv)
            run_tests, run_samples, prior_df = analyse(run, n)
            tests += [table.assign(tau=tau) for table in run_tests]
            samples += [{"tau": tau, **row} for row in run_samples]
            priors.append({"tau": tau, "d0": prior_df})
    table = pd.concat(tests, ignore_index=True)
    print(
        f"Runs of {n} samples without CNV, {args.replicates} per tau; "
        f"{len(table)} single-target tests\n"
    )
    prior = pd.DataFrame(priors).groupby("tau")["d0"].agg(["min", "median", "max"])
    print("Prior degrees of freedom d0 of the runs\n")
    print(markdown(prior, 1))
    for column, title in (
        ("p", "the degrees of freedom of the calls (with d0)"),
        ("p own df", "the degrees of freedom of the target's own variance"),
    ):
        ratio = pd.DataFrame(
            {
                f"p < {threshold:g}": (table[column] < threshold) / threshold
                for threshold in THRESHOLDS
            }
        ).assign(tau=table["tau"], member=table["member"])
        print(f"\nP-values below each threshold over its expectation, with {title}\n")
        print(markdown(ratio.groupby(["tau", "member"]).mean(), 2))
    rate = pd.DataFrame(samples).groupby(["tau", "member"])[["single-target call"]].mean()
    print("\nSamples with a single-target call (alpha / 3 = 0.017)\n")
    print(markdown(rate.assign(samples=pd.DataFrame(samples).groupby(["tau", "member"]).size())))


if __name__ == "__main__":
    main()
