"""Functional enrichment of each regulator's bound gene set (COG categories, KEGG pathways).

Usage:
  python -I build_enrichment.py --kegg-dir DIR [--perm 10000]

Two methods are run on the same gene sets and reported side by side, because they answer
different questions:

  ORA   hypergeometric test on the bound set against every annotated gene. Asks whether the
        regulator's targets contain more members of a category than chance.
  GSEA  pre-ranked gene set enrichment on all annotated genes, ranked by evidence of binding.
        Asks whether a category sits at the strong end of that ranking, with no cutoff.

GSEA is run on two rankings, so the choice of ranking is visible rather than assumed:
  vpm   measured binding strength: the peak volume per million reads at that gene's promoter.
        Peak height is known to carry affinity information.
  pwm   predicted binding strength: the best motif match score in that gene's promoter.

Benjamini-Hochberg is applied within each regulator, method and ontology. Only results passing
the stated q threshold are written.

Inputs: data/regulators/targets.tsv and predicted_sites.tsv (build_regulators.py), the Minch
peak table for VPM, work/mtb.cog.tsv, and the KEGG pathway links.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "regulators"
MIN_SET = 4  # fewest annotated genes a category needs
MIN_TARGETS = 8  # fewest bound genes a regulator needs
Q_MAX = 0.1


def hyper_sf(k: int, M: int, n: int, N: int) -> float:
    """P(X >= k) for the hypergeometric distribution: M genes, n in the category, N drawn.

    Written out rather than taken from scipy so the example builders need no extra dependency.
    """
    from math import exp, lgamma

    def logc(a: int, b: int) -> float:
        if b < 0 or b > a:
            return -np.inf
        return lgamma(a + 1) - lgamma(b + 1) - lgamma(a - b + 1)

    denom = logc(M, N)
    total = 0.0
    hi = min(n, N)
    for i in range(max(k, 0, N - (M - n)), hi + 1):
        total += exp(logc(n, i) + logc(M - n, N - i) - denom)
    return min(1.0, max(0.0, total))


def bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    if not len(p):
        return p
    o = np.argsort(p)
    q = p[o] * len(p) / (np.arange(len(p)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1.0)
    return out


def gene_sets(kegg_dir: Path) -> dict[str, dict[str, tuple[str, set[str]]]]:
    """{ontology: {set_id: (label, genes)}}."""
    sets: dict[str, dict[str, tuple[str, set[str]]]] = {"COG": {}, "KEGG": {}}
    cog = pd.read_csv(HERE / "work" / "mtb.cog.tsv", sep="\t")
    names = pd.read_csv(HERE / "work" / "cog_categories.tsv", sep="\t")
    label = dict(zip(names.iloc[:, 0].astype(str), names.iloc[:, 1].astype(str), strict=False))
    for _, r in cog.iterrows():
        for c in str(r.categories):
            if c.isalpha():
                sets["COG"].setdefault(c, (label.get(c, f"COG category {c}"), set()))[1].add(r.gene)
    link = pd.read_csv(kegg_dir / "link_pathway_mtu.txt", sep="\t", header=None,
                       names=["gene", "path"])  # fmt: skip
    names2 = pd.read_csv(kegg_dir / "list_pathway_mtu.txt", sep="\t", header=None,
                         names=["path", "name"])  # fmt: skip
    pname = {p.replace("path:", ""): n.split(" - ")[0]
             for p, n in zip(names2.path, names2.name, strict=True)}  # fmt: skip
    for _, r in link.iterrows():
        pid = str(r.path).replace("path:", "")
        g = str(r.gene).replace("mtu:", "")
        sets["KEGG"].setdefault(pid, (pname.get(pid, pid), set()))[1].add(g)
    for ont in sets:
        sets[ont] = {k: v for k, v in sets[ont].items() if len(v[1]) >= MIN_SET}
    return sets


def ora(targets: set[str], universe: set[str], sets: dict) -> list[dict]:
    out = []
    n_t = len(targets & universe)
    for sid, (label, genes) in sets.items():
        g = genes & universe
        hit = len(targets & g)
        if hit < 2:
            continue
        p = hyper_sf(hit, len(universe), len(g), n_t)
        fold = hit / max(1, n_t) / (len(g) / len(universe))
        out.append({"set": sid, "label": label, "n_set": len(g), "n_hit": hit,
                    "stat": fold, "p": float(p)})  # fmt: skip
    return out


def gsea_one(rank_genes: list[str], members: np.ndarray, perm: int, rng) -> tuple[float, float]:
    """Pre-ranked GSEA enrichment score and permutation p (gene-label permutation)."""
    n, k = len(rank_genes), int(members.sum())
    if k < MIN_SET or k >= n:
        return (np.nan, np.nan)
    w = np.where(members, 1.0 / k, -1.0 / (n - k))
    cs0 = np.cumsum(w)
    es = float(cs0[np.argmax(np.abs(cs0))])
    idx = np.arange(n)
    null = np.empty(perm)
    for i in range(perm):
        pick = rng.choice(idx, size=k, replace=False)
        m = np.zeros(n, dtype=bool)
        m[pick] = True
        ww = np.where(m, 1.0 / k, -1.0 / (n - k))
        cs = np.cumsum(ww)
        null[i] = cs[np.argmax(np.abs(cs))]
    same = null[np.sign(null) == np.sign(es)] if es != 0 else null
    p = (1 + np.sum(np.abs(same) >= abs(es))) / (1 + len(same)) if len(same) else 1.0
    return es, float(p)


def run_regulator(job):
    tf, tgt, ranks, sets, perm, seed = job
    rng = np.random.default_rng(seed)
    rows = []
    for ont, members in sets.items():
        universe = set().union(*[g for _, g in members.values()])
        for r in ora(tgt, universe, members):
            rows.append({"regulator": tf, "ontology": ont, "method": "ORA", **r})
        for rk, order in ranks.items():
            genes = [g for g in order if g in universe]
            if len(genes) < 50:
                continue
            arr = np.array(genes)
            for sid, (label, gset) in members.items():
                m = np.isin(arr, list(gset))
                es, p = gsea_one(genes, m, perm, rng)
                if np.isnan(es):
                    continue
                rows.append({"regulator": tf, "ontology": ont, "method": f"GSEA-{rk}",
                             "set": sid, "label": label, "n_set": int(m.sum()),
                             "n_hit": int(m.sum()), "stat": es, "p": p})  # fmt: skip
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--kegg-dir", type=Path, required=True)
    ap.add_argument("--perm", type=int, default=2000)
    ap.add_argument("--q", type=float, default=Q_MAX)
    args = ap.parse_args()

    sets = gene_sets(args.kegg_dir)
    print({o: len(v) for o, v in sets.items()})
    tgt = pd.read_csv(OUT / "targets.tsv", sep="\t", comment="#")
    # Peak height per regulator-target pair, for the measured-strength ranking.
    peaks = pd.read_excel(HERE / "data" / "minch2015" / "si_46.xlsx", skiprows=2)
    peaks = peaks.rename(columns={"Regulator": "regulator", "Gene": "target"})
    vpm = peaks.groupby(["regulator", "target"]).VPM.max().reset_index()
    tgt = tgt.merge(vpm, on=["regulator", "target"], how="left")
    pred = pd.read_csv(OUT / "predicted_sites.tsv", sep="\t", comment="#")

    jobs = []
    for i, (tf, d) in enumerate(tgt.groupby("regulator")):
        targets = set(d.target)
        if len(targets) < MIN_TARGETS:
            continue
        ranks = {}
        v = d.dropna(subset=["VPM"]).sort_values("VPM", ascending=False)
        if len(v) >= 20:
            ranks["vpm"] = list(dict.fromkeys(v.target))
        q = pred[pred.regulator == tf].sort_values("score", ascending=False)
        if len(q) >= 20:
            ranks["pwm"] = list(dict.fromkeys(q.target))
        jobs.append((tf, targets, ranks, sets, args.perm, 100 + i))
    print(f"{len(jobs)} regulators")
    rows = []
    with ProcessPoolExecutor() as ex:
        for n, out in enumerate(ex.map(run_regulator, jobs), 1):
            rows += out
            if n % 20 == 0:
                print(f"  {n}/{len(jobs)}", flush=True)
    r = pd.DataFrame(rows)
    r["q"] = np.nan
    for _, idx in r.groupby(["regulator", "method", "ontology"]).groups.items():
        r.loc[idx, "q"] = bh(r.loc[idx, "p"].to_numpy())
    keep = r[r.q <= args.q].sort_values(["regulator", "ontology", "method", "q"])
    hdr = [
        "Functional enrichment of each regulator's bound genes.",
        "ORA: hypergeometric test on the bound set. GSEA-vpm: pre-ranked GSEA on genes ranked by",
        "measured peak height. GSEA-pwm: the same on predicted motif match score.",
        f"Benjamini-Hochberg within regulator, method and ontology; only q <= {args.q} is kept.",
        "COG from the browser's own annotation; KEGG pathways from the KEGG REST API.",
    ]
    with open(OUT / "enrichment.tsv", "w") as fh:
        for line in hdr:
            fh.write(f"# {line}\n")
        keep.to_csv(fh, sep="\t", index=False)
    print(f"\nwrote {len(keep)} significant results of {len(r)} tested")
    print(keep.groupby(["method", "ontology"]).size().to_string())
    print("\nregulators with at least one hit, per method:")
    print(keep.groupby("method").regulator.nunique().to_string())


if __name__ == "__main__":
    main()
