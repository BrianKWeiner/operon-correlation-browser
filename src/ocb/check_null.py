"""Null test for an expression compendium: do operon-like neighbors correlate more than chance?

Usage:  python -m ocb.check_null CONFIG [dataset ...] [--seed N]

The question this answers is whether a compendium is worth building a browser on at all.
A triangle drawn from expression that cannot separate operon pairs from their
opposite-strand neighbours is a picture of noise, and no amount of interface makes that
useful. Run it before quoting any AUC: the figures differ by organism and must never be
carried across from another one.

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

from ocb.config import load_config
from ocb.correlation import _rowwise_pearson, load_expression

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


def evaluate(name: str, data: Path, genes: pd.DataFrame, same, opp, rand) -> list[dict]:
    matrix = data / f"expression_{name}.tsv.gz"
    samples = data / f"expression_{name}_samples.tsv"
    st = pd.read_csv(samples, sep="\t", dtype=str)
    if "used" in st.columns:
        st = st[st["used"] == "yes"]
    key = "gsm" if "gsm" in st.columns else "sample"
    st = st.drop_duplicates(key).set_index(key)
    sizes = st["gse"].value_counts()
    ids = list(genes["id"])
    row = {g: i for i, g in enumerate(ids)}
    out = []
    for option in ("as-is", "center", "zscore"):
        tmp = data / f".null_{name}_samples.tsv"
        st.reset_index().rename(columns={key: "sample"}).to_csv(tmp, sep="\t", index=False)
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

        def r_of(pp, m=mat):
            a = np.array([row[x] for x, _ in pp])
            b = np.array([row[y] for _, y in pp])
            return _rowwise_pearson(m[a], m[b], MIN_SHARED)

        rs, ro, rr = r_of(same), r_of(opp), r_of(rand)
        shape = f"{(~np.isnan(mat)).any(1).sum()} x {mat.shape[1]}"
        out.append({"dataset": name, "option": option, "genes x samples": shape,
                    "AUC": round(auc(rs, ro), 3),
                    "median r operon-like": round(float(np.nanmedian(rs)), 3),
                    "median r opposite": round(float(np.nanmedian(ro)), 3),
                    "median r random": round(float(np.nanmedian(rr)), 3),
                    "n pairs (op/opp/rand)":
                        f"{np.isfinite(rs).sum()}/{np.isfinite(ro).sum()}/"
                        f"{np.isfinite(rr).sum()}"})  # fmt: skip
        print(out[-1], file=sys.stderr, flush=True)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("config", help="the example's config.yaml")
    ap.add_argument("datasets", nargs="*", help="dataset keys; default: all in the config")
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    cfg = load_config(args.config)
    data = cfg.path.parent / "data"
    genes_path = cfg.work_dir / f"{cfg.reference.key}.genes.tsv"
    datasets = args.datasets or [d["key"] for d in (cfg.raw.get("expression") or [])]
    if not datasets:
        raise SystemExit(f"{args.config}: no expression datasets configured")
    genes = pd.read_csv(genes_path, sep="\t", dtype={"id": str})
    genes = genes[genes["replicon"] == genes["replicon"].iloc[0]]
    same, opp = pairs(genes)
    rng = np.random.default_rng(args.seed)
    ids = list(genes["id"])
    idx = rng.integers(0, len(ids), size=(25000, 2))
    rand = [(ids[a], ids[b]) for a, b in idx if a != b][:20000]
    rows = []
    for name in datasets:
        rows += evaluate(name, data, genes, same, opp, rand)
    print(pd.DataFrame(rows).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
