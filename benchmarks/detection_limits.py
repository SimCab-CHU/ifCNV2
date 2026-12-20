"""Detection limits implied by the thresholds of ``ifcnv call``.

Computes the numbers of ``docs/methods.md`` (sections 3 and 11) from the
formulas alone; no data are read.

1. Checks of the framework: 1 / ln(2)^2, the constant of the median absolute
   difference between neighbours, Bonferroni thresholds.
2. Single-target thresholds q1 = t_df^-1(1 - alpha / (6 n)), by number of
   targets tested n and degrees of freedom df (the share alpha / 3, two-sided).
3. The largest standard error at which a one-copy loss (log2 -1) or gain
   (log2 0.585) of one target is found with power 0.5 and 0.9 (known
   variances).
4. Segment-level thresholds by number of segments K, and breakpoint
   thresholds sqrt(k beta).
5. Effective number of targets, 1 + (L - 1)(1 - rho) / (1 + rho), and the
   standard deviation of a target given both neighbours in a Gauss-Markov
   chain, sqrt((1 - rho^2) / (1 + rho^2)).
6. Power of whole-gene contrasts of the example run of ifCNV 0.2, taking the
   gene offset as the standard error (an upper bound of the power), and the
   largest offset that leaves power 0.9.
7. Minimum purity of somatic changes for given standard errors.

    python benchmarks/detection_limits.py
"""

from __future__ import annotations

import argparse
import math

from scipy import integrate, optimize, stats

GAIN = math.log2(1.5)
LOSS = 1.0

#: Example run of ifCNV 0.2 (docs/design.md, sections 8 to 10): targets tested
#: per sample without significant segment, degrees of freedom of a target's
#: variance (12 members + prior), chromosomes (segments of a sample without
#: breakpoint), breakpoint penalty at alpha = 0.05 and offset standard
#: deviation of each gene.
EXAMPLE_TARGETS = 387
EXAMPLE_TARGET_DF = 12 + 5.73
EXAMPLE_GENE_DF = 12
EXAMPLE_SEGMENTS = 4
EXAMPLE_PENALTY = 14.991
EXAMPLE_TAU = {"PDGFRA": 0.091, "KIT": 0.089, "PTEN": 0.169, "BRCA2": 0.065, "NF1": 0.064}


def quantile(tail: float, df: float | None) -> float:
    """Upper ``tail`` quantile of Student's t (normal when df is None)."""
    return float(stats.norm.isf(tail) if df is None else stats.t.isf(tail, df))


def power(ncp: float, q: float, df: float | None) -> float:
    """Probability that |T| > q, T a noncentral t with noncentrality ``ncp``
    (normal when df is None), integrated over the chi-squared of the variance."""
    if df is None:
        return float(stats.norm.sf(q - ncp) + stats.norm.cdf(-q - ncp))

    def integrand(v: float) -> float:
        scale = q * math.sqrt(v / df)
        tails = stats.norm.sf(scale - ncp) + stats.norm.cdf(-scale - ncp)
        return float(tails * stats.chi2.pdf(v, df))

    upper = float(stats.chi2.isf(1e-12, df))
    return float(integrate.quad(integrand, 0, upper, limit=200)[0])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--alpha", type=float, default=0.05)
    args = parser.parse_args()
    alpha = args.alpha
    z90 = float(stats.norm.ppf(0.9))

    print("## 1. Framework checks")
    print(f"1 / ln(2)^2 = {1 / math.log(2) ** 2:.4f}")
    print(f"sqrt(2) Phi^-1(0.75) = {math.sqrt(2) * stats.norm.ppf(0.75):.4f}")
    for m in (500, 2e5):
        print(f"Bonferroni, M = {m:g} two-sided tests: z* = {quantile(alpha / (2 * m), None):.2f}")
    depth = (1 / math.log(2) ** 2) / (1 / 0.81 - 1)
    print(f"lambda sigma^2 for 90 % of the asymptotic z: {depth:.2f}")

    print(f"\n## 2. Single-target thresholds q1, alpha = {alpha}")
    print("| Targets tested | df 12 | df 20 | df 40 | Known variances |")
    print("|---|---|---|---|---|")
    for n in (300, 600, 1000, 5000, 20000):
        tail = alpha / (6 * n)
        row = [quantile(tail, df) for df in (12, 20, 40, None)]
        print(f"| {n} | " + " | ".join(f"{q:.2f}" for q in row) + " |")

    print("\n## 3. Largest standard error for power 0.5 / 0.9 (known variances)")
    print("| Targets tested | q1 | Loss, 0.5 | Loss, 0.9 | Gain, 0.5 | Gain, 0.9 |")
    print("|---|---|---|---|---|---|")
    for n in (300, 600, 1000, 5000, 20000):
        q = quantile(alpha / (6 * n), None)
        cells = [d / (q + z) for d in (LOSS, GAIN) for z in (0.0, z90)]
        print(f"| {n} | {q:.2f} | " + " | ".join(f"{c:.3f}" for c in cells) + " |")

    print("\n## 4. Segment-level and breakpoint thresholds")
    for k in (4, 10, 20, 50):
        tail = alpha / (6 * k)
        print(f"K = {k}: {quantile(tail, None):.2f} (known), {quantile(tail, 12):.2f} (df 12)")
    beta = EXAMPLE_PENALTY
    one, two = math.sqrt(beta), math.sqrt(2 * beta)
    print(f"beta = {beta}: sqrt(beta) = {one:.2f}, sqrt(2 beta) = {two:.2f}")

    print("\n## 5. Correlated neighbours")
    for rho in (0.0, 0.28, 0.81):
        given = math.sqrt((1 - rho**2) / (1 + rho**2))
        n_eff = [1 + (length - 1) * (1 - rho) / (1 + rho) for length in (2, 4, 10)]
        print(
            f"rho = {rho}: sd given both neighbours / sd = {given:.3f}; "
            f"n_eff of 2, 4, 10 targets = " + ", ".join(f"{v:.2f}" for v in n_eff)
        )

    print("\n## 6. Example run: whole genes, standard error = tau_b")
    q_single = quantile(alpha / (6 * EXAMPLE_TARGETS), EXAMPLE_TARGET_DF)
    q_single_known = quantile(alpha / (6 * EXAMPLE_TARGETS), None)
    print(
        f"single targets: n = {EXAMPLE_TARGETS}, df = {EXAMPLE_TARGET_DF}: "
        f"q1 = {q_single:.2f} (known variances {q_single_known:.2f})"
    )
    q_gene = quantile(alpha / (6 * EXAMPLE_SEGMENTS), EXAMPLE_GENE_DF)
    print(f"whole genes: K = {EXAMPLE_SEGMENTS}, df = {EXAMPLE_GENE_DF}: q = {q_gene:.2f}")
    print("| Gene | tau_b | Power, loss | Power, gain |")
    print("|---|---|---|---|")
    for gene, tau in EXAMPLE_TAU.items():
        loss = power(LOSS / tau, q_gene, EXAMPLE_GENE_DF)
        gain = power(GAIN / tau, q_gene, EXAMPLE_GENE_DF)
        print(f"| {gene} | {tau} | {loss:.2f} | {gain:.2f} |")
    for name, effect in (("loss", LOSS), ("gain", GAIN)):
        tau_max = optimize.brentq(
            lambda tau, d=effect: power(d / tau, q_gene, EXAMPLE_GENE_DF) - 0.9, 0.01, 1.0
        )
        print(f"largest tau_b for power 0.9, {name}: {tau_max:.3f}")

    print("\n## 7. Minimum purity, power 0.9, known variances, K = 4")
    total = quantile(alpha / (6 * EXAMPLE_SEGMENTS), None) + z90
    print("| Standard error | c = 0 | c = 1 | c = 3 | c = 4 | c = 6 | c = 8 |")
    print("|---|---|---|---|---|---|---|")
    for se in (0.064, 0.09, 0.169):
        k = total * se
        cells = [2 * (1 - 2 ** (-k)) / (2 - c) for c in (0, 1)]
        cells += [2 * (2**k - 1) / (c - 2) for c in (3, 4, 6, 8)]
        print(
            f"| {se} | " + " | ".join(f"{p:.2f}" if p <= 1 else "not reached" for p in cells) + " |"
        )


if __name__ == "__main__":
    main()
