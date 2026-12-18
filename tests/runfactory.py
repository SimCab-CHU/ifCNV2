"""Simulated normalised runs (log2 depths with known CNVs) for the tests."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

import numpy as np
import pandas as pd

from ifcnv.targets import make_targets


@dataclass(frozen=True)
class Cnv:
    """A copy-number change of ``log2`` over ``n_targets`` consecutive targets
    of ``chrom``, from its ``first`` target (counted from 0), in one sample."""

    sample: int
    chrom: str
    first: int
    n_targets: int
    log2: float


def simulate_targets(per_chrom: Mapping[str, int], spacing: int = 1000) -> pd.DataFrame:
    """``per_chrom[c]`` targets of 120 bp on each chromosome ``c``."""
    chroms: list[str] = []
    starts: list[int] = []
    for chrom, n in per_chrom.items():
        chroms += [chrom] * n
        starts += range(10_000, 10_000 + n * spacing, spacing)
    starts_array = np.asarray(starts)
    return make_targets(chroms, starts_array, starts_array + 120)


def simulate_depth(
    targets: pd.DataFrame,
    n_samples: int,
    *,
    noise: float = 0.15,
    noise_by_sample: Mapping[int, float] | None = None,
    target_scale: Sequence[float] | np.ndarray | None = None,
    correlation: float = 0.0,
    gene_offset: float = 0.0,
    genes: Sequence[object] | np.ndarray | None = None,
    cnvs: Sequence[Cnv] = (),
    x_copies: Sequence[int] | None = None,
    seed: int = 0,
) -> pd.DataFrame:
    """log2 depths: a target effect shared by the run, plus Gaussian noise.

    Args:
        targets: Target table, in genomic order.
        n_samples: Samples, named S00, S01...
        noise: Standard deviation of the noise.
        noise_by_sample: Other standard deviations, by sample index.
        target_scale: Factor of the noise of each target (1 by default).
        correlation: Correlation between the noise of consecutive targets of a
            gene (a Gauss-Markov chain; 0 by default).
        gene_offset: Standard deviation of an offset shared by the targets of a
            gene in a sample (0 by default).
        genes: Gene of each target (by default, its chromosome).
        cnvs: Changes added to some samples.
        x_copies: Number of X copies of each sample (2 by default).
        seed: Seed of the random generator.
    """
    rng = np.random.default_rng(seed)
    sigma = np.full(n_samples, noise)
    for sample, value in (noise_by_sample or {}).items():
        sigma[sample] = value
    scale = np.ones(len(targets)) if target_scale is None else np.asarray(target_scale, float)
    effect = rng.normal(8, 1, len(targets))
    unit = rng.normal(0, 1, (len(targets), n_samples))
    chrom = targets["chrom"].to_numpy()
    gene = pd.factorize(chrom if genes is None else np.asarray(genes))[0]
    if correlation:
        for t in np.flatnonzero(gene[1:] == gene[:-1]) + 1:
            unit[t] = correlation * unit[t - 1] + np.sqrt(1 - correlation**2) * unit[t]
    noise_values = unit * sigma * scale[:, np.newaxis]
    depth = effect[:, np.newaxis] + noise_values
    if gene_offset:
        depth += rng.normal(0, gene_offset, (gene.max() + 1, n_samples))[gene]
    for cnv in cnvs:
        rows = np.flatnonzero(chrom == cnv.chrom)[cnv.first : cnv.first + cnv.n_targets]
        depth[rows, cnv.sample] += cnv.log2
    if x_copies is not None:
        on_x = chrom == "chrX"
        for sample, copies in enumerate(x_copies):
            depth[on_x, sample] += np.log2(copies / 2)
    return pd.DataFrame(depth, columns=[f"S{j:02d}" for j in range(n_samples)])
