"""Download published P. aeruginosa PAO1 operon maps and convert them to tracks.

Usage:  python -I fetch_operons.py [--refresh]

Raw downloads go to ./data/operons/raw/ (git-ignored); URLs, access dates and SHA256 land
in ./data/operons/PROVENANCE.tsv. Converted sets are written to ./data/operons/<key>.tsv
with header ``gene  operon  condition``, genes as PA locus tags from ./work/pae.genes.tsv.

Two sets, both from Operon DataBase v4 (operondb.jp), CC BY 4.0, Okuda & Yoshizawa 2011,
NAR 39:D552. Members are given as PA tags, which are still the primary locus_tag of
NC_002516.2, so the join is exact and nothing is lifted.

  odb4_known      33 operons whose organisation is documented in the literature for this
                  organism, each traced to a PMID. Small, but every one is an experimental
                  result rather than an inference.

  odb4_conserved  6,065 operons called by conserved gene order across ODB4's genomes. This
                  is the bulk of the coverage and the reason P. aeruginosa is tractable at
                  all: by curated operons alone it would have 33, which is nothing. The
                  trade is that these are predictions from synteny, not measurements, and
                  synteny conservation is precisely what the comparison rows below the
                  figure already display. Treat agreement between this track and those rows
                  as the same evidence shown twice, not as corroboration.

Deliberately not used:
  pseudomonas.com (PseudoCAP) has no operon feature at all, and its terms are undeclared;
  the site is Cloudflare-walled and its robots.txt disallows automated clients.
  BioCyc/PseudoCyc is all rights reserved.

Downloaded files are only parsed, never executed. Run with ``python -I``.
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
GENES = HERE / "work" / "pae.genes.tsv"

TAXID = "208964"  # P. aeruginosa PAO1, as ODB4 keys its rows
BASE = "https://operondb.jp/download/"
FILES = {"known": "known_operon.download.txt", "conserved": "conserved_operon.download.txt"}


def convert(kind: str, gm: GeneMap, prov: Provenance, refresh: bool):
    name = FILES[kind]
    note = f"ODB4 {kind} operons, all genomes"
    path = prov.fetch(f"odb4_{kind}", name, BASE + name, RAW / f"odb4_{kind}",
                      note=note, refresh=refresh)  # fmt: skip
    units, skipped = [], []
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("org") != TAXID:
                continue
            members = [m.strip() for m in (row.get("op") or "").split(",") if m.strip()]
            uid = row.get("koid") or row.get("coid") or "?"
            if len(members) < 2:
                # a one-gene "operon" draws nothing and only clutters the track
                skipped.append((uid, "fewer than two members"))
                continue
            units.append((uid, members, ""))
    if kind == "conserved":
        # ODB4 calls a conserved operon once per genome it is conserved in, so the same
        # gene pair arrives many times over: 992 PAO1 units collapse to 491 distinct
        # member sets, with PA4385-PA4386 appearing 13 times. Drawn as given that is
        # thirteen identical stacked bars. Collapse them, and keep the count, because
        # "conserved in 13 genomes" is the informative part and the repetition is not.
        best: dict[frozenset, tuple] = {}
        support: dict[frozenset, int] = {}
        for uid, members, cond in units:
            k = frozenset(members)
            support[k] = support.get(k, 0) + 1
            best.setdefault(k, (uid, members, cond))
        units = [(f"{u}x{support[k]}", m, c) for k, (u, m, c) in best.items()]
        print(f"  conserved: collapsed to {len(units)} distinct units "
              f"(max support {max(support.values())} genomes)")  # fmt: skip
    return write_operon_set(OUT, f"odb4_{kind}", units, gm, skipped)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--refresh", action="store_true")
    args = ap.parse_args()
    if not GENES.exists():
        raise SystemExit(f"{GENES} not found: run `ocb build --stage ingest config.yaml` first")
    gm = GeneMap(GENES)
    prov = Provenance(OUT / "PROVENANCE.tsv")
    stats = [convert(k, gm, prov, args.refresh) for k in ("known", "conserved")]
    prov.write()
    write_summary(OUT / "SUMMARY.tsv", stats)
    for s in stats:
        print(f"{s['key']}: {s['units']} units ({s['units_2plus']} multi-gene), "
              f"{s['genes_covered']} genes, {s['unmapped_ids']} ids unmapped")  # fmt: skip
        if s["unmapped_examples"]:
            print(f"  unmapped e.g. {s['unmapped_examples']}")


if __name__ == "__main__":
    main()
