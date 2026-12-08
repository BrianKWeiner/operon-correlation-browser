"""Download published E. coli K-12 transcription start and 3' end maps, and convert them.

Usage:  python -I fetch_sites.py [--refresh]

Raw downloads go to ./data/sites/raw/<key>/ (git-ignored); each file's URL, access date and
SHA256 land in ./data/sites/PROVENANCE.tsv. Converted sets are written to
./data/sites/<key>.tsv with the columns the viewer reads:

  replicon  position  strand  type  class  condition  score

Both sets below are redistributable, which is why they were chosen over better-known
alternatives. Licences were read, not assumed.

  cappable   Ettwiller et al. 2016, BMC Genomics 17:199, doi:10.1186/s12864-016-2539-z.
             Cappable-seq enriches 5'-triphosphate RNA, so these are genuine initiation
             sites rather than processed ends. 16,359 TSS with a relative-abundance score.
             CC BY 4.0, and the article carries the Creative Commons Public Domain
             Dedication waiver for its data, so the GTF itself is effectively CC0.

             Coordinates are on U00096.2 = NC_000913.2, which is 1,977 bp shorter than the
             NC_000913.3 everything else here uses, so every position is lifted by flanking
             sequence (ocb.sources.Liftover). Positions whose flanks are not unique are
             dropped and counted rather than placed approximately.

  adams      Adams et al. 2021, eLife 10:e62438, doi:10.7554/eLife.62438. Term-seq 3' ends
             in three growth conditions, plus Rho-dependent termination regions called with
             and without bicyclomycin. Published under CC0, so no attribution is legally
             required; it is given anyway. Already on NC_000913.3, so no lifting.

Deliberately not used:
  SEnd-seq (Ju et al. 2019) is already on NC_000913.3 and has 5,512 TSS and 1,540 TTS, but
  Springer grants only viewing and text-mining "for the purposes of academic research", not
  redistribution. Thomason et al. 2015 is ASM all-rights-reserved and its supplement is not
  retrievable. RegulonDB promoters are barred by its EULA.

Downloaded files are only parsed, never executed. Run with ``python -I``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from ocb.sources import Liftover, Provenance, write_site_set, write_summary  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "sites"
RAW = OUT / "raw"
GENES = HERE / "work" / "eco.genes.tsv"
REPLICON = "NC_000913.3"
OLD_ACC = "U00096.2"

CAPPABLE_URL = (
    "https://static-content.springer.com/esm/art%3A10.1186%2Fs12864-016-2539-z/"
    "MediaObjects/12864_2016_2539_MOESM1_ESM.gtf"
)
ELIFE = "https://cdn.elifesciences.org/articles/62438/elife-62438-{}-v2.xlsx"
EFETCH = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id={acc}&rettype=fasta&retmode=text&tool=ocb"
)
UPSTREAM = 300  # nt upstream of a start codon still counted as that gene's promoter


def fasta(acc: str, prov: Provenance, refresh: bool) -> str:
    dest = prov.fetch("genome", f"{acc}.fasta", EFETCH.format(acc=acc), RAW / "genome",
                      note=f"{acc} sequence, for lifting coordinates", refresh=refresh)  # fmt: skip
    return "".join(ln.strip() for ln in dest.read_text().splitlines() if not ln.startswith(">"))


def ref_sequence() -> str:
    """NC_000913.3 from the GenBank file fetch_data.py already downloaded."""
    path = HERE / "data" / "NC_000913.3.gbk.gz"
    seq, on = [], False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("ORIGIN"):
                on = True
            elif on:
                if line.startswith("//"):
                    break
                seq.append("".join(c for c in line if c.isalpha()))
    return "".join(seq).upper()


def load_genes() -> list[tuple[int, int, str]]:
    rows = []
    with open(GENES, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["replicon"] == REPLICON:
                rows.append((int(r["start"]), int(r["end"]), r["strand"]))
    return sorted(rows)


def classify(pos: int, strand: str, genes: list[tuple[int, int, str]]) -> str:
    """Where a start site sits relative to the genes, in the viewer's vocabulary.

    The GTF carries no classification, so it is computed here rather than left blank: a
    start inside a gene means something very different from one in front of it, and the
    viewer already draws that distinction for the tuberculosis sets.
    """
    anti = False
    for start, end, gstrand in genes:
        if start - UPSTREAM > pos:
            break
        if start <= pos <= end:
            if gstrand == strand:
                return "internal"
            anti = True
        elif gstrand == strand == "+" and start - UPSTREAM <= pos < start:
            return "primary"
        elif gstrand == strand == "-" and end < pos <= end + UPSTREAM:
            return "primary"
    return "antisense" if anti else "orphan"


def cappable(prov: Provenance, refresh: bool, genes):
    path = prov.fetch("cappable", "cappable_seq_TSS.gtf", CAPPABLE_URL, RAW / "cappable",
                      note="Cappable-seq TSS, U00096.2", refresh=refresh)  # fmt: skip
    print("  lifting U00096.2 -> NC_000913.3 by flanking sequence ...", flush=True)
    lift = Liftover(fasta(OLD_ACC, prov, refresh).upper(), ref_sequence())
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7 or f[2] != "TSS":
                continue
            new = lift(int(f[3]))
            if new is None:
                continue
            rows.append([REPLICON, new, f[6], "start", classify(new, f[6], genes), "", f[5]])
    stats = write_site_set(OUT, "cappable", rows)
    stats["not_lifted"] = lift.dropped
    return stats


def adams(prov: Provenance, refresh: bool):
    rows = []
    p1 = prov.fetch("adams", "elife-62438-supp1-v2.xlsx", ELIFE.format("supp1"), RAW / "adams",
                    note="Adams 2021 Term-seq 3' ends, NC_000913.3", refresh=refresh)  # fmt: skip
    for sheet, frame in pd.read_excel(p1, sheet_name=None, header=1).items():
        cols = {str(c).strip().lower(): c for c in frame.columns}
        pos = cols.get("3´ end position") or cols.get("3′ end position")
        if pos is None:
            continue
        for _, r in frame.iterrows():
            if pd.isna(r[pos]):
                continue
            klass = str(r.get(cols.get("classification"), "")).strip().strip(",").strip()
            rows.append([REPLICON, int(float(r[pos])), str(r[cols["strand"]]).strip(), "end",
                         klass, sheet.strip(),
                         r.get(cols.get("term-seq avg read count"), "")])  # fmt: skip
    p2 = prov.fetch("adams", "elife-62438-supp2-v2.xlsx", ELIFE.format("supp2"), RAW / "adams",
                    note="Adams 2021 Rho termination regions", refresh=refresh)  # fmt: skip
    for sheet, frame in pd.read_excel(p2, sheet_name=None, header=1).items():
        cols = {str(c).strip().lower(): c for c in frame.columns}
        pos = cols.get("3′ end position") or cols.get("3´ end position")
        if pos is None:
            continue
        for _, r in frame.iterrows():
            if pd.isna(r[pos]):
                continue
            rows.append([REPLICON, int(float(r[pos])), str(r[cols["strand"]]).strip(), "end",
                         "Rho-dependent", sheet.strip(), ""])  # fmt: skip
    return write_site_set(OUT, "adams", rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--refresh", action="store_true", help="re-download even if present")
    args = ap.parse_args()
    if not GENES.exists():
        raise SystemExit(f"{GENES} not found: run `ocb build --stage ingest config.yaml` first")
    genes = load_genes()
    prov = Provenance(OUT / "PROVENANCE.tsv")
    stats = [cappable(prov, args.refresh, genes), adams(prov, args.refresh)]
    prov.write()
    write_summary(OUT / "SUMMARY.tsv", stats)
    for s in stats:
        extra = f", {s['not_lifted']} not lifted" if s.get("not_lifted") else ""
        kinds = {k[2:]: v for k, v in s.items() if k.startswith("n_")}
        print(f"{s['key']}: {s['sites']} sites{extra}  {kinds}")


if __name__ == "__main__":
    main()
