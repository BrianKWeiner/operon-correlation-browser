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
    out = np.full((n, k), np.nan)
    for d in range(1, min(k, n - 1 if not circular else n) + 1):
        if not circular and d >= n:
            break
        partner = np.roll(expr, -d, axis=0)  # row i holds gene i + d (wrapping)
        out[:, d - 1] = _rowwise_pearson(expr, partner, min_shared)
        if not circular:
            out[n - d :, d - 1] = np.nan
    if circular and k >= n:  # a gene cannot be its own neighbor
        out[:, n - 1 :] = np.nan
    out = np.round(np.clip(out, -1.0, 1.0), DECIMALS)
    return [[None if np.isnan(v) else float(v) for v in row] for row in out]


def _rowwise_pearson(a: np.ndarray, b: np.ndarray, min_shared: int) -> np.ndarray:
    """Pearson r between a[i] and b[i] for every row, over pairwise non-missing samples."""
    m = ~(np.isnan(a) | np.isnan(b))
    cnt = m.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        ma = np.where(m, a, 0).sum(axis=1) / cnt
        mb = np.where(m, b, 0).sum(axis=1) / cnt
        ac = np.where(m, a - ma[:, None], 0)
        bc = np.where(m, b - mb[:, None], 0)
        sxx, syy = (ac * ac).sum(axis=1), (bc * bc).sum(axis=1)
        r = (ac * bc).sum(axis=1) / np.sqrt(sxx * syy)
    tiny = 1e-12 * np.maximum(1.0, cnt)
    r[(cnt < max(min_shared, 2)) | (sxx <= tiny) | (syy <= tiny)] = np.nan
    return r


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


# ---- Loading inputs (plan section 5.3) ---------------------------------------


def _read_table(path):
    import pandas as pd

    sep = "," if str(path).lower().rstrip(".gz").endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep, index_col=0, low_memory=False)


def load_expression(
    path, gene_ids, aliases=None, samples=None, center_by=None, log=print,
    scale="center", min_group_size=1,
):  # fmt: skip
    """Expression matrix (genes x samples) aligned to ``gene_ids``; NaN rows for genes without data.

    ``aliases`` maps other identifiers to gene ids, tried for rows that match no id.
    With ``samples`` (a table whose index is sample ids) and ``center_by`` (one of its
    columns), each gene is normalized within each group of samples, e.g. each GEO
    series, so that differences between series baselines do not create correlation.
    ``scale`` is "center" (subtract the gene's group mean) or "zscore" (also divide by
    the gene's standard deviation within the group, so every series weighs alike).
    Groups with fewer than ``min_group_size`` samples are dropped.
    Returns (matrix, report dict).
    """
    import pandas as pd

    df = _read_table(path)
    df.index = df.index.astype(str).str.strip()
    df = df.apply(pd.to_numeric, errors="coerce")
    ids = set(gene_ids)
    aliases = aliases or {}
    mapped = [i if i in ids else aliases.get(i) for i in df.index]
    unmatched = [i for i, m in zip(df.index, mapped, strict=True) if m is None]
    df.index = mapped
    df = df[df.index.notna()]
    df = df.groupby(level=0).mean()  # several rows for one gene: average them
    if center_by:
        if samples is None:
            raise ValueError("center_by needs a samples table")
        st = _read_table(samples)
        st.index = st.index.astype(str)
        if center_by not in st.columns:
            raise ValueError(f"{samples}: no column {center_by!r}; columns are {list(st.columns)}")
        col = st[center_by].astype(str)
        dup = col.index.duplicated(keep=False)
        if dup.any():
            # A sample listed twice is fine if both rows put it in the same group.
            clash = col[dup].groupby(level=0).nunique()
            if (clash > 1).any():
                raise ValueError(
                    f"{samples}: samples listed twice with different {center_by!r}, "
                    f"e.g. {list(clash[clash > 1].index[:5])}"
                )
            col = col[~col.index.duplicated(keep="first")]
        groups = col.reindex(df.columns)
        if groups.isna().any():
            missing = list(groups[groups.isna()].index[:5])
            raise ValueError(f"{samples}: samples missing from the table, e.g. {missing}")
        if scale not in ("center", "zscore"):
            raise ValueError(f"scale must be 'center' or 'zscore', not {scale!r}")
        small = [c for _, cols in df.columns.groupby(groups).items()
                 if len(cols) < min_group_size for c in cols]  # fmt: skip
        if small:
            df = df.drop(columns=small)
            groups = groups.drop(small)
        for _, cols in df.columns.groupby(groups).items():
            block = df[cols].sub(df[cols].mean(axis=1), axis=0)
            if scale == "zscore":
                sd = block.std(axis=1, ddof=0).replace(0, np.nan)
                block = block.div(sd, axis=0)
            df[cols] = block
    mat = df.reindex(list(gene_ids)).to_numpy(dtype=float)
    with_data = int((~np.isnan(mat)).any(axis=1).sum())
    report = {
        "rows": int(len(mapped)),
        "rows_unmatched": len(unmatched),
        "unmatched": unmatched,
        "samples": int(df.shape[1]),
        "sample_ids": [str(c) for c in df.columns],
        "genes_with_data": with_data,
        "genes_total": len(gene_ids),
    }
    return mat, report


def band_from_correlation(path, gene_ids, k, circular):
    """Band from a square matrix or a long table with columns gene_a, gene_b, r."""
    import pandas as pd

    df = _read_table(path)
    lookup = {}
    if {"gene_b", "r"} <= set(df.columns):
        for a, b, r in zip(df.index.astype(str), df["gene_b"].astype(str), df["r"], strict=True):
            lookup[(a, b)] = lookup[(b, a)] = r
    else:
        df.index = df.index.astype(str)
        df.columns = df.columns.astype(str)
        stacked = df.stack()
        lookup = {(a, b): v for (a, b), v in stacked.items()}
    n = len(gene_ids)
    band = []
    for i in range(n):
        row = []
        for d in range(1, k + 1):
            j = i + d
            if j >= n and (not circular or d >= n):
                row.append(None)
                continue
            v = lookup.get((gene_ids[i], gene_ids[j % n]))
            ok = v is not None and not pd.isna(v)
            row.append(round(max(-1.0, min(1.0, float(v))), DECIMALS) if ok else None)
        band.append(row)
    return band
