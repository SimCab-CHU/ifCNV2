"""Running medians along a covariate, shared by the GC correction and the noise model."""

from __future__ import annotations

import numpy as np
import pandas as pd


def window_size(n: int, fraction: float, minimum: int) -> int:
    """``fraction`` of ``n`` points, at least ``minimum`` and at most ``n``."""
    return min(n, max(minimum, round(fraction * n)))


def running_median(x: np.ndarray, y: np.ndarray, size: int) -> tuple[np.ndarray, np.ndarray]:
    """Running median of ``y`` with ``x`` in increasing order.

    The window holds ``size`` points, centred, and narrows at both ends. Points
    with the same ``x`` get the mean of their running medians, so that the
    curve is a function of ``x``.

    Returns:
        The distinct values of ``x``, in increasing order, and the curve at
        each of them; ``np.interp(q, *running_median(x, y, size))`` evaluates
        it anywhere.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    order = np.argsort(x, kind="stable")
    levels, level_of = np.unique(x[order], return_inverse=True)
    smooth = pd.Series(y[order]).rolling(size, center=True, min_periods=1).median().to_numpy()
    curve = np.bincount(level_of, weights=smooth) / np.bincount(level_of)
    return levels, curve
