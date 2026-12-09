"""Transcription factor binding for P. aeruginosa PAO1, from Huang et al. 2026.

Huang J, Sun Y, Chen F, Li S et al., eLife 2026 (PMID 41989285, doi 10.7554/eLife.103346),
CC BY. The authors ChIP'd 172 of the organism's 373 putative transcription factors, which
is the largest measured binding compendium of any organism in this repository: E. coli
ships 49 regulators and B. subtilis has no genome-wide binding map at all.

The peaks are deposited as MACS2 narrowPeak files in GEO under two series, GSE241603 and
GSE271817, one file per factor named by its PAO1 locus tag. Two things make this unusually
easy to use. The peaks are already called against refseq|NC_002516.2|chromosome, which is
this browser's exact reference, so nothing is lifted and no coordinate is approximate. And
because the files are named by locus tag, a factor needs no name resolution.

The two series overlap: 158 factors in one, 135 in the other, 121 in both. Where a factor
appears twice its peaks are pooled and deduplicated by summit, since both are experiments
on the same factor rather than competing claims about it.

A peak is attributed to a gene when its summit falls in that gene's promoter window, which
is 300 bp upstream of the start codon, or back to the previous gene if that is nearer, plus
50 bp into the gene. That is the same window the tuberculosis and E. coli tracks use, so
the three organisms' regulator tabs mean the same thing.

No motif logos are built. The published supplements give pairwise PWM similarity scores but
not the matrices themselves, and deriving matrices here would need the MEME suite, which is
not a dependency of this project. The track is therefore measured binding only, which is
what the viewer's sites_note says.
"""

from __future__ import annotations

import csv
import io
import re
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from ocb.sources import Provenance, write_summary  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "regulators"
RAW = OUT / "raw"
GENES = HERE / "work" / "pae.genes.tsv"

SERIES = ("GSE241603", "GSE271817")
URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/{pre}/{gse}/suppl/{gse}_peaks_files.tar.gz"

UPSTREAM = 300  # bp before the start codon the promoter window reaches
INTO_GENE = 50  # bp past the start codon it still counts
TAG = re.compile(r"(PA\d{4})", re.I)


def gene_rows() -> list[dict]:
    with open(GENES, newline="") as fh:
        return [
            {"id": r["id"], "start": int(r["start"]), "end": int(r["end"]), "strand": r["strand"]}
            for r in csv.DictReader(fh, delimiter="\t")
        ]


def promoter_windows(genes: list[dict]) -> list[tuple[int, int, str]]:
    """(lo, hi, gene id) for each gene's promoter, clipped at the neighbouring gene.

    Clipping matters: without it a peak in a long intergenic region is handed to a gene it
    is nowhere near, and in a dense genome like this one the 300 bp default often reaches
    past the previous gene's stop.
    """
    by_pos = sorted(range(len(genes)), key=lambda i: genes[i]["start"])
    order = {gi: n for n, gi in enumerate(by_pos)}
    out = []
    for i, g in enumerate(genes):
        n = order[i]
        if g["strand"] == "+":
            prev = genes[by_pos[n - 1]]["end"] if n > 0 else 0
            lo = max(g["start"] - UPSTREAM, prev + 1)
            out.append((min(lo, g["start"]), g["start"] + INTO_GENE, g["id"]))
        else:
            nxt = genes[by_pos[n + 1]]["start"] if n + 1 < len(by_pos) else 10**9
            hi = min(g["end"] + UPSTREAM, nxt - 1)
            out.append((g["end"] - INTO_GENE, max(hi, g["end"]), g["id"]))
    return sorted(out)


def read_peaks(tar: Path) -> dict[str, list[tuple[int, float, float]]]:
    """{regulator tag: [(summit position, signal, -log10 q), ...]} from one series tarball."""
    peaks: dict[str, list[tuple[int, float, float]]] = defaultdict(list)
    with tarfile.open(tar, "r:gz") as tf:
        for m in tf.getmembers():
            if not m.isfile() or not m.name.endswith(".narrowPeak"):
                continue
            hit = TAG.search(Path(m.name).name)
            if not hit:
                continue
            reg = hit.group(1).upper()
            fh = tf.extractfile(m)
            if fh is None:
                continue
            for line in io.TextIOWrapper(fh, errors="replace"):
                f = line.rstrip("\n").split("\t")
                if len(f) < 10 or not f[1].isdigit():
                    continue
                # narrowPeak column 10 is the summit's offset from chromStart; -1 means
                # none was called, in which case the peak's midpoint is the best guess.
                off = int(f[9]) if f[9].lstrip("-").isdigit() else -1
                lo, hi = int(f[1]), int(f[2])
                summit = lo + off if off >= 0 else (lo + hi) // 2
                peaks[reg].append((summit, float(f[6] or 0), float(f[8] or 0)))
    return peaks


def main() -> int:
    if not GENES.exists():
        print(f"missing {GENES}; run `ocb build --stage ingest` first", file=sys.stderr)
        return 1
    genes = gene_rows()
    ids = {g["id"] for g in genes}
    wins = promoter_windows(genes)
    starts = [w[0] for w in wins]

    prov = Provenance(OUT / "PROVENANCE.tsv")
    merged: dict[str, dict[int, tuple[float, float]]] = defaultdict(dict)
    per_series = {}
    for gse in SERIES:
        pre = f"{gse[:-3]}nnn"
        path = prov.fetch(
            gse,
            f"{gse}_peaks_files.tar.gz",
            URL.format(pre=pre, gse=gse),
            RAW / gse,
            f"MACS2 narrowPeak calls, one file per factor ({gse})",
        )
        p = read_peaks(path)
        per_series[gse] = (len(p), sum(len(v) for v in p.values()))
        print(f"{gse}: {len(p)} factors, {sum(len(v) for v in p.values())} peaks")
        for reg, rows in p.items():
            for summit, sig, q in rows:
                prev = merged[reg].get(summit)
                if prev is None or q > prev[1]:
                    merged[reg][summit] = (sig, q)

    import bisect

    pairs: dict[tuple[str, str], tuple[int, float, float]] = {}
    unplaced = 0
    for reg, summits in merged.items():
        if reg not in ids:
            # A factor whose own gene is absent from the reference can still have real
            # targets, so it is kept; only note it.
            print(f"  note: regulator {reg} is not a gene in the reference", file=sys.stderr)
        for summit, (sig, q) in summits.items():
            i = bisect.bisect_right(starts, summit) - 1
            placed = False
            for j in (i, i - 1, i + 1):
                if 0 <= j < len(wins) and wins[j][0] <= summit <= wins[j][1]:
                    tgt = wins[j][2]
                    g = next(x for x in genes if x["id"] == tgt)
                    anchor = g["start"] if g["strand"] == "+" else g["end"]
                    off = summit - anchor if g["strand"] == "+" else anchor - summit
                    key = (reg, tgt)
                    if key not in pairs or q > pairs[key][2]:
                        pairs[key] = (off, sig, q)
                    placed = True
                    break
            if not placed:
                unplaced += 1

    OUT.mkdir(parents=True, exist_ok=True)
    hdr = (
        "# Measured transcription factor binding in P. aeruginosa PAO1.\n"
        "# Huang et al. 2026, eLife (PMID 41989285), CC BY. MACS2 peaks from GEO\n"
        "# GSE241603 and GSE271817, already called on NC_002516.2, so nothing is lifted.\n"
        "# A peak is attributed to a gene when its summit falls in that gene's promoter\n"
        "# window: 300 bp upstream or back to the previous gene, whichever is nearer,\n"
        "# plus 50 bp into the gene. offset: summit relative to the start codon\n"
        "# (negative = upstream). chip is True throughout: every row is a measured peak,\n"
        "# never a motif prediction, so no confirmation rate applies.\n"
    )
    with open(OUT / "sites.tsv", "w", newline="") as fh:
        fh.write(hdr)
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "regulator",
                "target",
                "offset",
                "strand",
                "score",
                "p",
                "matched_sequence",
                "chip",
                "precision",
            ]
        )
        for (reg, tgt), (off, sig, _q) in sorted(pairs.items()):
            w.writerow([reg, tgt, off, "+", f"{sig:.2f}", "", "", "True", "1.0"])
    with open(OUT / "targets.tsv", "w", newline="") as fh:
        fh.write(hdr)
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["regulator", "target", "distance", "effect", "effect_size", "effect_p"])
        for (reg, tgt), (off, _sig, _q) in sorted(pairs.items()):
            w.writerow([reg, tgt, off, "", "", ""])

    regs = {r for r, _ in pairs}
    print(f"\n{len(regs)} regulators, {len(pairs)} regulator-target pairs")
    print(f"  peaks outside every promoter window: {unplaced}")
    top = sorted(
        {r: sum(1 for a, _ in pairs if a == r) for r in regs}.items(), key=lambda kv: -kv[1]
    )[:5]
    print("  largest regulons: " + ", ".join(f"{r} {n}" for r, n in top))
    write_summary(
        OUT / "SUMMARY.tsv",
        [{"series": g, "factors": a, "peaks": b} for g, (a, b) in per_series.items()]
        + [{"series": "merged", "factors": len(regs), "peaks": len(pairs)}],
    )
    prov.write()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
