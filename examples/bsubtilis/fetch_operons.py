"""Download published B. subtilis 168 operon / transcription-unit maps and convert them.

Usage:  python -I fetch_operons.py [--refresh]

Raw downloads go to ./data/operons/raw/<key>/ (git-ignored); each file's URL, access date
and SHA256 land in ./data/operons/PROVENANCE.tsv. Converted sets are written to
./data/operons/<key>.tsv with header ``gene  operon  condition``, genes as the classic BSU
tags from ./work/bsu.genes.tsv. Unmappable identifiers go to <key>.unmapped.tsv.

Sets converted (licences read 2026-12-08, not assumed):

  odb4       Operon DataBase v4, https://operondb.jp, CC BY 4.0. 658 literature-curated
             operons for B. subtilis 168 (taxid 224308), each with a PMID. Members are
             given as BSU tags without the underscore, which is exactly the id the ingest
             stage assigns, so the join is exact. Okuda & Yoshizawa 2011, NAR 39:D552.
             Redistributable.

  bsgatlas   BSGatlas v1.1, https://rth.dk/resources/bsgatlas/, Geissler et al. 2021,
             Microb Genom 7:000524, doi:10.1099/mgen.0.000524. 4,517 transcripts already on
             NC_000964.3 coordinates. NOT redistributable, and the reason is worth keeping
             written down.

             Zenodo labels the GFF3 CC BY 4.0, but the project's own README declares mixed
             terms: BSGatlas and its scripts Apache-2.0, SubtiWiki CC BY 4.0, RefSeq public
             domain, but DBTBS under the original authors' copyright and the Nicolas and Dar
             supplementary tables "for the academic useage" only. So the Zenodo label covers
             the authors' own contribution, not everything merged into it.

             Per-feature provenance makes this tractable: every transcript carries a
             ``comment="Based on: ..."`` listing its sources, so a feature can be judged
             individually. Of the 4,517, only 999 come solely from BSGatlas or BsubCyc; 1,801
             name DBTBS, and 1,725 name SubtiWiki, whose licence has no first-party statement
             anywhere on its site and is the subject of an outstanding permission request.

             Until that request is answered this whole set carries ``redistribute: false``,
             so `ocb build --public` leaves it out, exactly as the TB example does with REMap.
             ``--tier`` writes the subsets so the decision can be revisited without a
             re-download.

             Two mechanical traps, both handled: the GFF3's seqid column reads ``basu168``
             rather than ``NC_000964.3``, and origin-spanning features run past the end of the
             4,215,606 bp chromosome rather than wrapping (max end 4,215,670).

Deliberately not used: DBTBS (author copyright, frozen since 2007, no bulk download, obtained
by BSGatlas on request); the Nicolas et al. 2012 transcription units, which are the closest
analogue to REMap in the TB example because they are condition-resolved, but are AAAS
copyright; SubtiWiki's own operon API, pending the permission request above.
"""

from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from ocb.sources import (  # noqa: E402
    GeneMap,
    Provenance,
    based_on,
    read_gff,
    write_operon_set,
    write_summary,
)

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "operons"
RAW = OUT / "raw"
GENES = HERE / "work" / "bsu.genes.tsv"

TAXID = "224308"  # B. subtilis subsp. subtilis str. 168, as ODB4 keys its rows
ODB4_URL = "https://operondb.jp/download/known_operon.download.txt"
BSGATLAS_URL = "https://rth.dk/resources/bsgatlas/annotation/BSGatlas_v1.1.gff"

# Sources inside BSGatlas we may redistribute, read from its README rather than assumed.
CLEARED = {"BSGatlas", "BsubCyc", "Rfam", "RefSeq"}


def odb4(gm: GeneMap, prov: Provenance, refresh: bool):
    path = prov.fetch("odb4", "known_operon.download.txt", ODB4_URL, RAW / "odb4",
                      note="ODB4 known operons, all 45 genomes", refresh=refresh)  # fmt: skip
    units, skipped = [], []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("org") != TAXID:
                continue
            members = [m.strip() for m in (row.get("op") or "").split(",") if m.strip()]
            if not members:
                skipped.append((row.get("koid", "?"), "no members listed"))
                continue
            units.append((row["koid"], members, ""))
    return write_operon_set(OUT, "odb4", units, gm, skipped)


def bsgatlas(gm: GeneMap, prov: Provenance, refresh: bool, report_tiers: bool = False):
    """BSGatlas transcripts, membership taken from each transcript's Parent list.

    Operon features in this file carry no provenance at all (0 of 2,266 have a comment), so
    they cannot be judged for licence. Transcripts carry both ``Parent``, naming their member
    genes, and the ``Based on:`` comment. Transcripts are therefore the usable unit, and they
    are also the more honest one: a gene can belong to several transcripts of one operon,
    which is the suboperon structure the browser is meant to show.
    """
    path = prov.fetch("bsgatlas", "BSGatlas_v1.1.gff", BSGATLAS_URL, RAW / "bsgatlas",
                      note="BSGatlas v1.1 annotation", refresh=refresh)  # fmt: skip
    feats = read_gff(path, want={"gene", "transcript"})
    # BSGatlas-gene-N -> a locus tag this genome actually uses. Most gene features carry two
    # comma-separated spellings, "BSU_00010,BSU00010", the current RefSeq tag and the classic
    # one; taking the attribute whole gives a key that matches nothing, so each candidate is
    # resolved separately and the first hit wins. Novel Nicolas-derived features are named
    # new_<start>_<end>, have no RefSeq counterpart, and drop out here as intended.
    gene_tag: dict[str, str] = {}
    for f in feats:
        if f["type"] != "gene" or "ID" not in f["attrs"]:
            continue
        for cand in (t.strip() for t in f["attrs"].get("locus_tag", "").split(",")):
            if cand and gm(cand):
                gene_tag[f["attrs"]["ID"]] = cand
                break
    units, skipped = [], []
    tiers: Counter[str] = Counter()
    per_source: defaultdict[str, int] = defaultdict(int)
    for f in feats:
        if f["type"] != "transcript":
            continue
        a = f["attrs"]
        uid = a.get("ID")
        if not uid:
            continue
        srcs = based_on(a.get("comment", ""))
        for s in srcs:
            per_source[s] += 1
        tiers["cleared" if srcs and srcs <= CLEARED else "restricted"] += 1
        members = [
            gene_tag[p]
            for p in a.get("Parent", "").split(",")
            if p.startswith("BSGatlas-gene-") and gene_tag.get(p)
        ]
        if not members:
            skipped.append((uid, "transcript has no RefSeq-tagged member gene"))
            continue
        units.append((uid, members, ""))
    stats = write_operon_set(OUT, "bsgatlas", units, gm, skipped)
    stats["cleared_transcripts"] = tiers["cleared"]
    stats["restricted_transcripts"] = tiers["restricted"]
    if report_tiers:
        print("  BSGatlas transcripts by named source:")
        for s, n in sorted(per_source.items(), key=lambda kv: -kv[1]):
            mark = "ok" if s in CLEARED else "RESTRICTED"
            print(f"    {s:<12} {n:>5}  {mark}")
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--refresh", action="store_true", help="re-download even if present")
    ap.add_argument("--tier", action="store_true",
                    help="count BSGatlas transcripts by named source")  # fmt: skip
    args = ap.parse_args()
    if not GENES.exists():
        raise SystemExit(f"{GENES} not found: run `ocb build --stage ingest config.yaml` first")
    gm = GeneMap(GENES)
    prov = Provenance(OUT / "PROVENANCE.tsv")
    stats = [odb4(gm, prov, args.refresh), bsgatlas(gm, prov, args.refresh, args.tier)]
    prov.write()
    write_summary(OUT / "SUMMARY.tsv", stats)
    for s in stats:
        print(f"{s['key']}: {s['units']} units ({s['units_2plus']} multi-gene), "
              f"{s['genes_covered']} genes, {s['unmapped_ids']} ids unmapped")  # fmt: skip
        if s["unmapped_examples"]:
            print(f"  unmapped e.g. {s['unmapped_examples']}")
        if s["mapped_how"]:
            print(f"  mapped by {s['mapped_how']}")
        if s.get("restricted_transcripts"):
            print(f"  {s['cleared_transcripts']} transcripts cleared to redistribute, "
                  f"{s['restricted_transcripts']} restricted, so the whole set is "
                  f"redistribute: false")  # fmt: skip


if __name__ == "__main__":
    main()
