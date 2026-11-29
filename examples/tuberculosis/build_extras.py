"""Build the optional per-junction, per-gene and data-quality tables of the TB example.

Usage:  python -I build_extras.py [--analysis DIR]

Always written, from inputs already in this example:

  data/junctions/junctions.tsv
      One row per same-strand neighbor pair with at most 300 bp between the genes.
      start      leaderless: a sense start site within 3 nt of the downstream gene's start
                 codon in a leaderless class (Shell et al. 2015, Ju et al. 2024);
                 leadered: otherwise a sense start site 4 to 300 nt upstream of that start
                 codon and after the upstream gene's start (Cortes et al. 2013 exponential,
                 Shell 2015, Ju 2024); none: neither.
      antisense  1 when an antisense start site (same three maps) lies between the upstream
                 gene's 3' end and 300 nt into the downstream gene, so that its transcript runs
                 back across the junction.

Written when --analysis points at the results directory of the follow-up analysis pipeline
(per-junction and per-gene tables computed there; they are not reproducible from this example
alone, so each output records where its values came from):

  data/junctions/junctions.tsv adds
      terminator, terminator_mfe   intrinsic terminator call from a ViennaRNA hairpin scan of
                                   the junction (canonical: hairpin with dG <= -10 kcal/mol
                                   followed by four or more U; noncanonical: dG <= -12
                                   kcal/mol without the U run). From e12_terminators.tsv.
      readthrough, readthrough_n   share of SEnd-seq molecules from the upstream gene that run
                                   past the downstream gene's start, and the number of upstream
                                   molecules counted (Ju et al. 2024 reads, GEO GSE211992, log
                                   phase). From e15_reads_features.tsv.
  data/genes/essentiality.tsv
      TnSeq call (DeJesus et al. 2017, mBio, CC BY 4.0), CRISPRi call and vulnerability index
      (Bosch et al. 2021, Cell, CC BY 4.0), and a note when a CRISPRi essential call may come
      from knocking down an essential downstream gene: the gene is TnSeq non-essential and
      CRISPRi essential, and the next gene on the same strand (at most 300 bp away) is TnSeq
      essential. From essentiality/essentiality_wide.tsv.
  data/expression_rnaseq_flags.tsv
      RNA-seq series in which overlapping convergent genes correlate more than nearby
      non-overlapping ones (median excess z above 0.4), a sign that reads are shared between
      overlapping genes. From e6_block_flags_rnaseq.tsv.

Inputs are read as data only (pandas, csv); nothing is executed.
"""

from __future__ import annotations

import argparse
import sys
from bisect import bisect_left, bisect_right
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent.parent / "src"))
from ocb.config import load_config  # noqa: E402
from ocb.ingest import read_genome  # noqa: E402

DATA = HERE / "data"
MAX_GAP = 300
LEADERLESS_WINDOW = 3
LEADER_MAX = 300
ANTISENSE_REACH = 300


def neighbor_pairs(genes) -> list[tuple]:
    """Same-strand neighbors at most MAX_GAP apart, as (upstream, downstream) in the
    direction of transcription."""
    out = []
    for a, b in zip(genes, genes[1:], strict=False):
        if a.strand != b.strand or b.start - a.end - 1 > MAX_GAP:
            continue
        out.append((a, b) if a.strand == "+" else (b, a))
    return out


def oriented(up, down):
    """Transcription-direction coordinates (sign-flipped on the minus strand):
    upstream start, upstream 3' end, downstream start codon."""
    if up.strand == "+":
        return up.start, up.end, down.start
    return -up.end, -up.start, -down.end


def load_sites() -> dict[str, pd.DataFrame]:
    s = {
        k: pd.read_csv(DATA / "sites" / f"{k}.tsv", sep="\t", comment="#", dtype={"class": str})
        for k in ("cortes2013", "shell2015", "ju2024")
    }
    for d in s.values():
        d["class"] = d["class"].fillna("")
    starts = pd.concat(
        [
            s["cortes2013"][
                (s["cortes2013"].type == "start") & (s["cortes2013"].condition == "exponential")
            ],
            s["shell2015"][s["shell2015"].type == "start"],
            s["ju2024"][s["ju2024"].type == "start"],
        ]
    )
    leaderless = pd.concat(
        [
            s["shell2015"][s["shell2015"]["class"].str.contains("leaderless")],
            s["ju2024"][
                (s["ju2024"].type == "start") & s["ju2024"]["class"].str.contains("leaderless")
            ],
        ]
    )
    return {"starts": starts, "leaderless": leaderless}


def sorted_positions(df: pd.DataFrame, strand: str) -> list[int]:
    """Positions on one strand in transcription-direction coordinates, sorted."""
    x = df.loc[df.strand == strand, "position"].astype(int)
    return sorted(x if strand == "+" else -x)


def any_in(xs: list[int], lo: int, hi: int) -> bool:
    return lo <= hi and bisect_right(xs, hi) > bisect_left(xs, lo)


def site_features(pairs) -> pd.DataFrame:
    s = load_sites()
    pos = {(k, st): sorted_positions(s[k], st) for k in s for st in "+-"}
    rows = []
    for up, down in pairs:
        u5, u3, d5 = oriented(up, down)
        st, anti = up.strand, "-" if up.strand == "+" else "+"
        if any_in(pos[("leaderless", st)], d5 - LEADERLESS_WINDOW, d5 + LEADERLESS_WINDOW):
            start = "leaderless"
        elif any_in(pos[("starts", st)], max(d5 - LEADER_MAX, u5 + 1), d5 - LEADERLESS_WINDOW - 1):
            start = "leadered"
        else:
            start = "none"
        # Antisense positions are on the other strand; express them in this pair's direction.
        xs = pos[("starts", anti)]
        xs = sorted(-x for x in xs)  # other strand's sorted_positions used the opposite sign
        antisense = int(any_in(xs, u3 + 1, d5 + ANTISENSE_REACH))
        rows.append(
            {"upstream": up.id, "downstream": down.id, "start": start, "antisense": antisense}
        )
    return pd.DataFrame(rows)


def add_analysis(j: pd.DataFrame, res: Path) -> pd.DataFrame:
    t = pd.read_csv(res / "e12_terminators.tsv", sep="\t")
    r = pd.read_csv(res / "e15_reads_features.tsv", sep="\t")
    t = t.merge(r[["i", "RT", "n_up"]], on="i", how="left")
    t["terminator"] = "none"
    t.loc[t.noncanon.astype(bool), "terminator"] = "noncanonical"
    t.loc[t.canon.astype(bool), "terminator"] = "canonical"
    t["terminator_mfe"] = t.canon_mfe.where(t.canon.astype(bool), t.non_mfe).round(1)
    t.loc[t.terminator == "none", "terminator_mfe"] = None
    # e12 lists the pair in genome order (up = left gene); orient it like the junction table.
    key = {frozenset(p): p for p in zip(j.upstream, j.downstream, strict=True)}
    t["pair"] = [key.get(frozenset((a, b))) for a, b in zip(t.up, t.down, strict=True)]
    t = t.dropna(subset=["pair"])
    t["upstream"] = [p[0] for p in t.pair]
    t["downstream"] = [p[1] for p in t.pair]
    t = t.rename(columns={"RT": "readthrough", "n_up": "readthrough_n"})
    cols = [
        "upstream",
        "downstream",
        "terminator",
        "terminator_mfe",
        "readthrough",
        "readthrough_n",
    ]
    out = j.merge(t[cols], on=["upstream", "downstream"], how="left")
    out["readthrough"] = out.readthrough.round(3)
    out["readthrough_n"] = out.readthrough_n.astype("Int64")
    return out


def essentiality(genes, res: Path) -> pd.DataFrame:
    w = pd.read_csv(res / "essentiality" / "essentiality_wide.tsv", sep="\t", dtype=str).fillna("")
    w = w.drop_duplicates("rv").set_index("rv")
    label = {
        "ES": "essential",
        "ESD": "essential (domain)",
        "GD": "growth defect",
        "NE": "non-essential",
        "GA": "growth advantage",
        "Uncertain": "uncertain",
    }
    rows = []
    nxt = {up.id: down for up, down in neighbor_pairs(genes)}
    for g in genes:
        if g.id not in w.index:
            continue
        r = w.loc[g.id]
        tn = r.get("dejesus_call", "")
        cr = r.get("bosch_call", "")
        vi = r.get("bosch_vi", "")
        note = ""
        down = nxt.get(g.id)
        if down is not None and tn == "NE" and cr == "Essential" and down.id in w.index:
            if w.loc[down.id].get("dejesus_call", "") in ("ES", "GD"):
                name = f"{down.id} {down.name}".strip()
                note = (
                    "Possible polar effect: the CRISPRi 'essential' call may come from knocking "
                    f"down the downstream essential gene {name} on the same transcript; TnSeq "
                    f"calls {g.id} non-essential."
                )
        if not (tn or cr):
            continue
        rows.append(
            {
                "gene": g.id,
                "tnseq": label.get(tn, tn),
                "crispri": {"Essential": "essential", "NonEssential": "non-essential"}.get(cr, cr),
                "vulnerability": f"{float(vi):.2f}" if vi else "",
                "note": note,
            }
        )
    return pd.DataFrame(rows)


def write(df: pd.DataFrame, path: Path, header: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        df.to_csv(fh, sep="\t", index=False)
    print(f"wrote {path.relative_to(HERE)} ({len(df)} rows)")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument(
        "--analysis", type=Path, help="results directory of the follow-up analysis pipeline"
    )
    args = ap.parse_args()
    cfg = load_config(HERE / "config.yaml")
    reps, _ = read_genome(cfg.reference)
    genes = [g for r in reps for g in r.genes]
    pairs = [p for r in reps for p in neighbor_pairs(r.genes)]
    j = site_features(pairs)
    header = [
        "Same-strand neighbor junctions (gap <= 300 bp), built by build_extras.py.",
        "start/antisense: Cortes 2013, Shell 2015, Ju 2024 start sites (CC BY).",
    ]
    if args.analysis:
        res = args.analysis.resolve()
        j = add_analysis(j, res)
        header.append(
            f"terminator: ViennaRNA hairpin scan (e12_terminators.tsv); readthrough: Ju 2024 "
            f"SEnd-seq molecules, GEO GSE211992 (e15_reads_features.tsv); from {res.name}/."
        )
        e = essentiality(genes, res)
        write(
            e,
            DATA / "genes" / "essentiality.tsv",
            [
                "Gene essentiality, built by build_extras.py from essentiality_wide.tsv.",
                "tnseq: DeJesus et al. 2017 mBio 8:e02133-16 (CC BY 4.0); crispri, vulnerability: "
                "Bosch et al. 2021 Cell 184:4579 (CC BY 4.0).",
            ],
        )
        f = pd.read_csv(res / "e6_block_flags_rnaseq.tsv", sep="\t")
        f = f[f.flag_read_sharing.astype(str) == "True"]
        flags = pd.DataFrame(
            {
                "series": f.gse,
                "reason": [
                    f"reads may be shared between overlapping genes ({c.lower()} samples; "
                    f"overlapping convergent genes correlate {z:.2f} z above nearby "
                    "non-overlapping ones)"
                    for c, z in zip(f.category, f.overlap_excess_z, strict=True)
                ],
            }
        )
        write(
            flags,
            DATA / "expression_rnaseq_flags.tsv",
            [
                "RNA-seq series flagged for read sharing between overlapping genes "
                "(e6_block_flags_rnaseq.tsv)."
            ],
        )
    write(j, DATA / "junctions" / "junctions.tsv", header)
    print(j.start.value_counts().to_dict(), "antisense:", int(j.antisense.sum()))


if __name__ == "__main__":
    main()
