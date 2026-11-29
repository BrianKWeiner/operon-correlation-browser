"""Null test for an expression compendium: do operon-like neighbors correlate more than chance?

Usage:  python -I check_expression_null.py [microarray] [rnaseq] [combined] [--seed N]

For each dataset (data/expression_<name>.tsv.gz with data/expression_<name>_samples.tsv)
and each of three preprocessing options, computes Pearson r (browser code, at least 10
shared samples) for

  operon-like pairs     adjacent genes on the same strand, intergenic gap < 40 bp
  opposite-strand pairs adjacent genes on opposite strands (the negative control:
                        they cannot share a transcript)
  random pairs          20,000 random gene pairs (the background level of r)

and reports AUC = P(r operon-like > r opposite-strand) and the median r of each set.
Options, as in the browser's load_expression (series with < 3 samples dropped in all):
  as-is      values as stored (log2)
  center     each gene centered within each GEO series
  zscore     each gene z-scored within each GEO series (the browser default)
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from ocb.correlation import _rowwise_pearson, load_expression

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
GENES = HERE / "work" / "mtb.genes.tsv"
MIN_SHARED = 10


def pairs(genes: pd.DataFrame) -> tuple[list, list]:
    g = genes.sort_values("start").reset_index(drop=True)
    same, opp = [], []
    for i in range(len(g) - 1):
        a, b = g.iloc[i], g.iloc[i + 1]
        if a["strand"] == b["strand"]:
            if b["start"] - a["end"] - 1 < 40:
                same.append((a["id"], b["id"]))
        else:
            opp.append((a["id"], b["id"]))
    return same, opp


def auc(pos: np.ndarray, neg: np.ndarray) -> float:
    pos, neg = pos[~np.isnan(pos)], neg[~np.isnan(neg)]
    ranks = pd.Series(np.concatenate([pos, neg])).rank().to_numpy()
    return float((ranks[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def evaluate(name: str, genes: pd.DataFrame, same, opp, rand) -> list[dict]:
    matrix = DATA / f"expression_{name}.tsv.gz"
    samples = DATA / f"expression_{name}_samples.tsv"
    st = pd.read_csv(samples, sep="\t", dtype=str)
    if "used" in st.columns:
        st = st[st["used"] == "yes"]
    st = st.drop_duplicates("gsm").set_index("gsm")
    sizes = st["gse"].value_counts()
    ids = list(genes["id"])
    row = {g: i for i, g in enumerate(ids)}
    out = []
    for option in ("as-is", "center", "zscore"):
        tmp = DATA / f".null_{name}_samples.tsv"
        st.reset_index().to_csv(tmp, sep="\t", index=False)
        if option == "as-is":
            mat, rep = load_expression(matrix, ids, log=lambda *a: None)
            keep = [i for i, c in enumerate(rep["sample_ids"])
                    if c in st.index and sizes[st.loc[c, "gse"]] >= 3]  # fmt: skip
            mat = mat[:, keep]
        else:
            mat, rep = load_expression(matrix, ids, samples=tmp, center_by="gse",
                                       scale=option, min_group_size=3,
                                       log=lambda *a: None)  # fmt: skip
        tmp.unlink()

        def r_of(pp):
            a = np.array([row[x] for x, _ in pp])
            b = np.array([row[y] for _, y in pp])
            return _rowwise_pearson(mat[a], mat[b], MIN_SHARED)

        rs, ro, rr = r_of(same), r_of(opp), r_of(rand)
        out.append({"dataset": name, "option": option, "genes x samples": f"{(~np.isnan(mat)).any(1).sum()} x {mat.shape[1]}",
                    "AUC": round(auc(rs, ro), 3),
                    "median r operon-like": round(float(np.nanmedian(rs)), 3),
                    "median r opposite": round(float(np.nanmedian(ro)), 3),
                    "median r random": round(float(np.nanmedian(rr)), 3),
                    "n pairs (op/opp/rand)": f"{np.isfinite(rs).sum()}/{np.isfinite(ro).sum()}/{np.isfinite(rr).sum()}"})  # fmt: skip
        print(out[-1], file=sys.stderr, flush=True)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("datasets", nargs="*", default=["microarray", "rnaseq", "combined"])
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    genes = pd.read_csv(GENES, sep="\t", dtype={"id": str})
    genes = genes[genes["replicon"] == genes["replicon"].iloc[0]]
    same, opp = pairs(genes)
    rng = np.random.default_rng(args.seed)
    ids = list(genes["id"])
    idx = rng.integers(0, len(ids), size=(25000, 2))
    rand = [(ids[a], ids[b]) for a, b in idx if a != b][:20000]
    rows = []
    for name in args.datasets:
        rows += evaluate(name, genes, same, opp, rand)
    print(pd.DataFrame(rows).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
