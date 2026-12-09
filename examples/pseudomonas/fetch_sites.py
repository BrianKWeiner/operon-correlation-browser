"""Transcription start sites and 3' ends for P. aeruginosa PAO1.

Two sources, both CC BY, both measured in strain PA14:

  Wurtzel et al. 2012, PLoS Pathogens 8:e1002945 (PMID 23028334). dRNA-seq at
  single-nucleotide resolution; Table S7 gives one transcription unit per row with its
  start site and its 5' UTR length.

  Konikkat et al. 2021, PLoS Genetics 17:e1009634 (PMID 34252072). 3pMAP mapping of mRNA
  3' ends; Table S3 gives the significant 3'-end peaks for each gene or operon, and
  Table S1 gives ARNold's Rho-independent terminator predictions.

Neither can be placed on PAO1 by coordinate: PA14's chromosome is 6,537,648 bp against
PAO1's 6,264,404 and the two are differently arranged. Both are placed by gene instead.
A start site is carried as its 5' UTR length, which is the distance from the start codon
and is the quantity the authors actually report; a 3' end is carried as its offset from
the stop codon of the transcription unit's last gene. The offset is then applied to the
PAO1 ortholog, using the authors' own homology calls (see pa14_map).

What this costs is stated in the config and worth repeating: these are PA14 measurements
shown on PAO1 coordinates, not PAO1 measurements. Where the two strains differ in UTR
length or terminator placement, the mark is in the wrong place. Offsets beyond MAX_OFFSET
are dropped rather than drawn, because a feature that far from any gene cannot be
transferred on a gene anchor and would be a guess.

The ARNold terminator predictions in Table S1 are deliberately not shipped. They are
computational scans, the browser already labels measured and predicted evidence
differently, and a 1,948-row prediction track sitting beside 2,855 measured peaks would
add volume without adding evidence.
"""

from __future__ import annotations

import bisect
import csv
import re
import sys
from pathlib import Path

import pandas as pd

# Run with -I, so neither the repository's src nor this script's own directory is on the
# path by default; both are added explicitly rather than relying on the interpreter's
# normal behaviour, which -I is there to switch off.
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pa14_map  # noqa: E402

from ocb.sources import GeneMap, Provenance, write_site_set, write_summary  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "sites"
RAW = DATA / "raw"
GENES = HERE / "work" / "pae.genes.tsv"

# A start site or 3' end further than this from its anchoring gene cannot be carried
# across strains on that anchor. 500 bp is generous for a bacterial UTR and still well
# inside the distance over which PA14 and PAO1 gene order agrees.
MAX_OFFSET = 500

WURTZEL = (
    "https://journals.plos.org/plospathogens/article/file"
    "?id=10.1371/journal.ppat.1002945.s007&type=supplementary"
)
KONIKKAT = (
    "https://journals.plos.org/plosgenetics/article/file"
    "?id=10.1371/journal.pgen.1009634.s008&type=supplementary"
)
# PA14's own annotation, needed only for gene coordinates. Konikkat's table gives the span
# of each transcription unit but not of the genes inside it, and most 3'-end peaks sit
# inside a unit rather than at its end: anchoring every peak to the unit's last gene threw
# away 8,049 of 13,806, which are exactly the internal early-termination events that make
# this track worth having. Each peak is anchored to the PA14 gene it falls in or nearest to.
PA14_GB = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id=NC_008463.1&rettype=gbwithparts&retmode=text"
)


def pa14_genes(path: Path) -> list[tuple[int, int, str, str]]:
    """(start, end, old_locus_tag, strand) for every PA14 gene, sorted by start.

    RefSeq re-tagged this genome: the current locus_tag is PA14_RS00005 where every
    published dataset says PA14_00010. The classic tag survives as /old_locus_tag, so
    that is the one read here; a gene carrying only the RS tag is skipped, since nothing
    upstream can refer to it.
    """
    out, start, end, strand, tag = [], None, None, "+", None
    with open(path, errors="replace") as fh:
        for line in fh:
            if line.startswith("     gene "):
                if tag and start:
                    out.append((start, end, strand, tag))
                tag = None
                loc = line[21:].strip()
                strand = "-" if loc.startswith("complement") else "+"
                nums = [int(x) for x in re.findall(r"\d+", loc)]
                start, end = (nums[0], nums[-1]) if len(nums) >= 2 else (None, None)
            elif '/old_locus_tag="' in line and start is not None:
                tag = line.split('"')[1]
    if tag and start:
        out.append((start, end, strand, tag))
    return sorted(x for x in out if x[0] and x[3].upper().startswith("PA14_"))


def gene_table() -> dict[str, dict]:
    out = {}
    with open(GENES, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["id"]] = {"start": int(r["start"]), "end": int(r["end"]), "strand": r["strand"]}
    return out


def tss_rows(wurtzel: pd.DataFrame, tags: dict[str, str], genes: dict[str, dict]) -> list[list]:
    """One row per transcription unit with a start site and a mappable first gene."""
    rows, dropped = [], {"no_tss": 0, "unmapped": 0, "far": 0}
    for _, r in wurtzel.iterrows():
        tss, utr = r.get("TSS of TU"), r.get("5' UTR length (nt)")
        if pd.isna(tss) or pd.isna(utr):
            dropped["no_tss"] += 1
            continue
        pa14 = pa14_map._split(r.get("Genes in TU"))
        if not pa14:
            dropped["unmapped"] += 1
            continue
        first = tags.get(pa14[0].upper())
        if first is None or first not in genes:
            dropped["unmapped"] += 1
            continue
        utr = int(utr)
        if abs(utr) > MAX_OFFSET:
            dropped["far"] += 1
            continue
        g = genes[first]
        pos = g["start"] - utr if g["strand"] == "+" else g["end"] + utr
        n = int(r.get("# of genes in TU") or 1)
        cls = "primary" if n > 1 else "single-gene"
        rows.append(["NC_002516.2", pos, g["strand"], "start", cls, f"5' UTR {utr} nt", ""])
    return rows, dropped


def end_rows(
    konikkat: pd.DataFrame,
    tags: dict[str, str],
    genes: dict[str, dict],
    pa14: list[tuple[int, int, str, str]],
) -> tuple[list[list], dict]:
    """One row per significant 3'-end peak, carried on the PA14 gene nearest to it.

    A peak inside an operon marks an early 3' end, which is the event that uncouples the
    rest of the transcript from its first gene, so those are kept rather than discarded.
    The anchor is the nearest PA14 gene on the unit's strand; the peak travels as its
    offset from that gene's stop codon and is redrawn at the PAO1 ortholog's stop.
    """
    starts = [g[0] for g in pa14]
    rows, dropped, seen = [], {"unmapped": 0, "far": 0, "no_peak": 0}, set()
    for _, r in konikkat.iterrows():
        names = pa14_map._split(r.get("Gene"))
        peaks = str(r.get("Significant Peaks") or "")
        if not names or "(" not in peaks:
            dropped["no_peak"] += 1
            continue
        strand = str(r.get("strand") or "+").strip()
        for part in peaks.split("),"):
            digits = part.replace("(", "").replace(")", "").split(",")
            nums = [int(x) for x in digits if x.strip().lstrip("-").isdigit()]
            if len(nums) != 2:
                continue
            mid = (nums[0] + nums[1]) // 2
            i = bisect.bisect_right(starts, mid) - 1
            best, bestd = None, None
            for j in (i - 1, i, i + 1):
                if 0 <= j < len(pa14) and pa14[j][2] == strand:
                    lo, hi = pa14[j][0], pa14[j][1]
                    d = 0 if lo <= mid <= hi else min(abs(mid - lo), abs(mid - hi))
                    if bestd is None or d < bestd:
                        best, bestd = pa14[j], d
            if best is None:
                dropped["unmapped"] += 1
                continue
            anchor = tags.get(best[3].upper())
            if anchor is None or anchor not in genes:
                dropped["unmapped"] += 1
                continue
            src_stop = best[1] if strand == "+" else best[0]
            off = mid - src_stop if strand == "+" else src_stop - mid
            if abs(off) > MAX_OFFSET:
                dropped["far"] += 1
                continue
            g = genes[anchor]
            dst_stop = g["end"] if g["strand"] == "+" else g["start"]
            pos = dst_stop + off if g["strand"] == "+" else dst_stop - off
            key = (pos, g["strand"])
            if key in seen:
                continue
            seen.add(key)
            inside = bestd == 0 and off < 0
            cls = "internal" if inside else "3' UTR"
            rows.append(
                ["NC_002516.2", pos, g["strand"], "end", cls, f"{off:+d} nt from {anchor} stop", ""]
            )
    return rows, dropped


def main() -> int:
    if not GENES.exists():
        print(f"missing {GENES}; run `ocb build --stage ingest` first", file=sys.stderr)
        return 1
    genes = gene_table()
    prov = Provenance(DATA / "PROVENANCE.tsv")
    w_path = prov.fetch(
        "wurtzel2012",
        "ppat.1002945.s007.xlsx",
        WURTZEL,
        RAW / "wurtzel2012",
        "Table S7: transcription units with start sites and 5' UTR lengths",
    )
    k_path = prov.fetch(
        "konikkat2021",
        "pgen.1009634.s008.xlsx",
        KONIKKAT,
        RAW / "konikkat2021",
        "Table S3: significant 3'-end peaks per gene or operon",
    )

    wurtzel = pd.read_excel(w_path)
    konikkat = pd.read_excel(k_path, header=1)
    gb = prov.fetch(
        "pa14_annotation",
        "NC_008463.1.gb",
        PA14_GB,
        RAW / "pa14_annotation",
        "PA14 gene coordinates, used only to anchor Konikkat's peaks",
    )

    tags = pa14_map.build(wurtzel)
    gm = GeneMap(GENES)
    pa14_map.write(DATA / "pa14_to_pao1.tsv", tags, gm.ids)
    hit = sum(1 for v in tags.values() if v in gm.ids)
    print(f"PA14 -> PAO1 tag map: {len(tags)} pairs, {hit} in the reference")

    stats = []
    tss, d1 = tss_rows(wurtzel, tags, genes)
    drops = {"dropped_" + k: v for k, v in d1.items()}
    stats.append({**write_site_set(DATA, "wurtzel2012", tss), **drops})
    print(f"wurtzel2012: {len(tss)} start sites  (dropped {d1})")

    coords = pa14_genes(gb)
    print(f"PA14 annotation: {len(coords)} genes for peak anchoring")
    ends, d2 = end_rows(konikkat, tags, genes, coords)
    drops = {"dropped_" + k: v for k, v in d2.items()}
    stats.append({**write_site_set(DATA, "konikkat2021", ends), **drops})
    print(f"konikkat2021: {len(ends)} 3' ends  (dropped {d2})")

    write_summary(DATA / "SUMMARY.tsv", stats)
    prov.write()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
