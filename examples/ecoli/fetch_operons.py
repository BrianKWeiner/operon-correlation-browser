"""Download published E. coli K-12 operon maps and convert them to tracks.

Usage:  python -I fetch_operons.py [--refresh]

Raw downloads go to ./data/operons/raw/<key>/ (git-ignored); each file's URL, access date
and SHA256 land in ./data/operons/PROVENANCE.tsv. Converted sets are written to
./data/operons/<key>.tsv with header ``gene  operon  condition``, genes as b-numbers from
./work/eco.genes.tsv. Unmappable identifiers go to <key>.unmapped.tsv and counts to
SUMMARY.tsv.

Sets converted (licences read 2026-12-08, not assumed):

  odb4   Operon DataBase v4, https://operondb.jp, CC BY 4.0 (stated on its licence page,
         (c) MicrobeDB.JP project team). 2,845 literature-curated operons for E. coli K-12
         MG1655 (NCBI taxid 511145), each with a PMID. Members are given as b-numbers, which
         are the primary locus_tag of NC_000913.3, so the join is exact and needs no
         coordinate lifting. Okuda & Yoshizawa 2011, NAR 39:D552, doi:10.1093/nar/gkq1090.

Deliberately not used, with the reason, because these are the obvious candidates and the
next person will ask:

  RegulonDB   Not redistributable. Its EULA (v2.0, April 2006) forbids the three things this
              bundle does: section 3.1 bars installing it on a server or letting a third
              party access it, 3.2 bars derivative works, 3.5 bars disclosing the data. The
              MIT licence in the same repository covers the codebase, not the data. Still the
              best cross-check to run locally; it simply cannot ship.
  EcoCyc      Redistributable, and the better long-term source: SRI's terms name the EcoCyc
              PGDB an "Open Database" that may be used, modified and redistributed
              royalty-free, subject to notifying SRI, linking biocyc.org and carrying their
              attribution line. Not wired up here only because there is no anonymous download
              URL: the flat files come via a request form with about a one-business-day
              turnaround. Worth adding once that request clears.
  DOOR        Dead. csbl.bmb.uga.edu resolves but both ports are filtered.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from ocb.sources import GeneMap, Provenance, write_operon_set, write_summary  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "operons"
RAW = OUT / "raw"
GENES = HERE / "work" / "eco.genes.tsv"

TAXID = "511145"  # E. coli str. K-12 substr. MG1655, as ODB4 keys its rows
ODB4_URL = "https://operondb.jp/download/known_operon.download.txt"


def odb4(gm: GeneMap, prov: Provenance, refresh: bool):
    """ODB4's known-operon table, restricted to this organism.

    The file keys organisms by NCBI taxid, not by name, so grepping for "Escherichia"
    returns nothing. Members arrive comma-separated in the ``op`` column.
    """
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


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--refresh", action="store_true", help="re-download even if present")
    args = ap.parse_args()
    if not GENES.exists():
        raise SystemExit(f"{GENES} not found: run `ocb build --stage ingest config.yaml` first")
    gm = GeneMap(GENES)
    prov = Provenance(OUT / "PROVENANCE.tsv")
    stats = [odb4(gm, prov, args.refresh)]
    prov.write()
    write_summary(OUT / "SUMMARY.tsv", stats)
    for s in stats:
        print(f"{s['key']}: {s['units']} units ({s['units_2plus']} multi-gene), "
              f"{s['genes_covered']} genes, {s['unmapped_ids']} ids unmapped")  # fmt: skip
        if s["unmapped_examples"]:
            print(f"  unmapped e.g. {s['unmapped_examples']}")
        if s["mapped_how"]:
            print(f"  mapped by {s['mapped_how']}")


if __name__ == "__main__":
    main()
