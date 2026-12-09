"""Download published B. subtilis 168 transcription start and 3' end maps, and convert them.

Usage:  python -I fetch_sites.py [--refresh]

Raw downloads go to ./data/sites/raw/<key>/ (git-ignored); URLs, access dates and SHA256
land in ./data/sites/PROVENANCE.tsv. Converted sets are written to ./data/sites/<key>.tsv
with the columns the viewer reads:

  replicon  position  strand  type  class  condition  score

  mandell    Mandell ZF, Oremland K, Kearns DB, Babitzke P, et al. 2021, eLife 10:e61880,
             doi:10.7554/eLife.61880. Term-seq 3' ends in wild type and in NusA-depleted,
             nusG-deleted and double backgrounds, plus the intrinsic terminators called
             from them. Published under **CC0**, so redistribution needs no permission;
             attribution is given anyway. Already on NC_000964.3.

  bsgatlas   BSGatlas v1.1 start sites and terminators (Geissler et al. 2021, Microb Genom
             7:000524). **Not redistributable**, and the arithmetic is stark: of its 3,390
             start sites only 7 come from sources cleared for reuse. 2,684 are derived from
             Nicolas et al. 2012 alone, which is AAAS copyright, and most of the rest name
             DBTBS, which carries its authors' copyright and no licence. So unlike the
             operon track, where filtering by provenance was at least arguable, there is
             nothing worth filtering to here: the set is marked redistribute: false whole,
             `ocb build --public` leaves it out, and it exists for local builds only.

Why no openly-licensed genome-wide TSS set: there is not one for this organism. The
Cappable-seq study that supplies E. coli's start sites covered B. subtilis too
(ArrayExpress E-MTAB-8582) but deposited only raw reads, no TSS coordinate table. Mapping
them would mean reprocessing the sequencing, which is a different job from assembling a
browser and is not done here.

Downloaded files are only parsed, never executed. Run with ``python -I``.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from ocb.sources import Provenance, read_gff, write_site_set, write_summary  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "sites"
RAW = OUT / "raw"
GENES = HERE / "work" / "bsu.genes.tsv"
REPLICON = "NC_000964.3"
CHROM_LEN = 4215606  # BSGatlas lets origin-spanning features run past the end

ELIFE = "https://cdn.elifesciences.org/articles/61880/elife-61880-supp{}-v2.xlsx"
BSGATLAS_URL = "https://rth.dk/resources/bsgatlas/annotation/BSGatlas_v1.1.gff"


def first(cols: dict[str, str], *names: str) -> str | None:
    for n in names:
        if n in cols:
            return cols[n]
    return None


def relative_class(value: str) -> str:
    """Mandell's "Relative Position" into a small vocabulary the legend can hold.

    It is written per gene: ``dnaA_CDS`` for an end inside that coding sequence,
    ``dnaA+89`` for one 89 nt past it, ``misc.`` for the rest. Taken literally that is
    2,953 distinct labels for 4,657 rows, which is a legend nobody can read; what the
    viewer needs is the three kinds of position those labels encode.
    """
    v = str(value or "").strip()
    if not v or v.lower().startswith("misc"):
        return "other"
    if re.search(r"_CDS$", v, re.I):
        return "internal"
    if re.search(r"[+-]\d+$", v):
        return "gene 3' end"
    return "other"


def mandell(prov: Provenance, refresh: bool):
    rows = []
    p1 = prov.fetch("mandell", "elife-61880-supp1.xlsx", ELIFE.format(1), RAW / "mandell",
                    note="Mandell 2021 Term-seq 3' ends (CC0)", refresh=refresh)  # fmt: skip
    for sheet, frame in pd.read_excel(p1, sheet_name=None).items():
        cols = {str(c).strip().lower(): c for c in frame.columns}
        pos = first(cols, "3' end", "3´ end", "3′ end")
        if pos is None:
            continue
        for _, r in frame.iterrows():
            if pd.isna(r[pos]):
                continue
            klass = relative_class(r.get(cols.get("relative position"), ""))
            rows.append([REPLICON, int(float(r[pos])), str(r[cols["strand"]]).strip(), "end",
                         klass, sheet.strip(), r.get(cols.get("%t"), "")])  # fmt: skip
    p2 = prov.fetch("mandell", "elife-61880-supp2.xlsx", ELIFE.format(2), RAW / "mandell",
                    note="Mandell 2021 intrinsic terminators (CC0)", refresh=refresh)  # fmt: skip
    for sheet, frame in pd.read_excel(p2, sheet_name=None).items():
        if sheet.strip().lower() == "legend":
            continue
        cols = {str(c).strip().lower(): c for c in frame.columns}
        pos = first(cols, "pot", "3' end")
        if pos is None or "strand" not in cols:
            continue
        for _, r in frame.iterrows():
            if pd.isna(r[pos]):
                continue
            rows.append([REPLICON, int(float(r[pos])), str(r[cols["strand"]]).strip(), "end",
                         "intrinsic terminator", sheet.strip(),
                         r.get(cols.get("%t (wt)"), "")])  # fmt: skip
    return write_site_set(OUT, "mandell", rows)


def bsgatlas(prov: Provenance, refresh: bool):
    """BSGatlas TSS and terminators. Kept whole and marked not for redistribution.

    The seqid column reads ``basu168`` rather than NC_000964.3, and origin-spanning
    features run past the end of the chromosome instead of wrapping, so both are corrected
    here rather than left for the viewer to trip over.
    """
    path = prov.fetch("bsgatlas", "BSGatlas_v1.1.gff", BSGATLAS_URL, RAW / "bsgatlas",
                      note="BSGatlas v1.1 annotation", refresh=refresh)  # fmt: skip
    rows = []
    for f in read_gff(path, want={"TSS", "terminator"}):
        pos = f["start"] if f["type"] == "TSS" else f["end"]
        if pos > CHROM_LEN:
            pos -= CHROM_LEN  # origin-spanning: wrap it properly
        comment = f["attrs"].get("comment", "")
        sigma = ""
        if "Sigma:" in comment:
            sigma = comment.split("Sigma:")[1].split(",")[0].strip()
        rows.append([REPLICON, pos, f["strand"],
                     "start" if f["type"] == "TSS" else "end",
                     sigma if f["type"] == "TSS" else "BSGatlas terminator", "",
                     f["score"] if f["score"] != "." else ""])  # fmt: skip
    return write_site_set(OUT, "bsgatlas", rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--refresh", action="store_true")
    args = ap.parse_args()
    if not GENES.exists():
        raise SystemExit(f"{GENES} not found: run `ocb build --stage ingest config.yaml` first")
    prov = Provenance(OUT / "PROVENANCE.tsv")
    stats = [mandell(prov, args.refresh), bsgatlas(prov, args.refresh)]
    prov.write()
    write_summary(OUT / "SUMMARY.tsv", stats)
    for s in stats:
        kinds = {k[2:]: v for k, v in s.items() if k.startswith("n_")}
        print(f"{s['key']}: {s['sites']} sites  {kinds}")


if __name__ == "__main__":
    main()
