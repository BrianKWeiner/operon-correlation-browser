"""Expression to correlation, and banding along the replicon.

The viewer only needs correlations between genes at most ``k`` positions apart,
so we store a band rather than the full matrix (plan section 6.3).
"""

from __future__ import annotations

import numpy as np

DECIMALS = 3


def pearson_band(
    expr: np.ndarray,
    k: int,
    circular: bool,
    min_shared: int = 3,
) -> list[list[float | None]]:
    """Pearson correlation of each gene with the next ``k`` genes along the replicon.

    Parameters
    ----------
    expr
        Genes x samples array in replicon order. Rows that are all NaN (no
        expression data, e.g. RNA genes) give "no data" cells.
    k
        Band width: the number of downstream neighbors to correlate with.
    circular
        If True, gene ``n - 1`` is followed by gene ``0``; otherwise
        positions past the end are ``None``.
    min_shared
        Minimum number of samples where both genes are non-missing.

    Returns
    -------
    ``band[i][d - 1]`` is r(gene i, gene i + d), rounded, or ``None`` for no data.
    """
    expr = np.asarray(expr, dtype=float)
    n = expr.shape[0]
    band: list[list[float | None]] = []
    for i in range(n):
        row: list[float | None] = []
        for d in range(1, k + 1):
            j = i + d
            if j >= n:
                if not circular or n <= d:
                    row.append(None)
                    continue
                j %= n
            row.append(pearson_pair(expr[i], expr[j], min_shared))
        band.append(row)
    return band


def pearson_pair(a: np.ndarray, b: np.ndarray, min_shared: int = 3) -> float | None:
    """Pearson r over samples where both values are present; None if undefined."""
    mask = ~(np.isnan(a) | np.isnan(b))
    if mask.sum() < max(min_shared, 2):
        return None
    x = a[mask] - a[mask].mean()
    y = b[mask] - b[mask].mean()
    denom = np.sqrt((x * x).sum() * (y * y).sum())
    if denom == 0:
        return None
    r = float((x * y).sum() / denom)
    return round(max(-1.0, min(1.0, r)), DECIMALS)
