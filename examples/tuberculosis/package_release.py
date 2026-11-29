"""Package the processed tuberculosis data and the public site for a GitHub release.

Usage:  python -I package_release.py

Run after the full build (see the README), including the public site:
    ocb build config.yaml --public --output site_public

Writes to ./data/release/ (git-ignored):
  ocb-tuberculosis-data.zip   processed inputs, laid out as config.yaml expects
                              (unzip here, then run the correlate, operons and bundle stages)
  ocb-tuberculosis-site.zip   the public site (what scripts/get_demo.sh downloads)
  SHA256SUMS.txt              checksums of both

Only redistributable data go in: the REMap operon maps (redistribute: false in
config.yaml) are left out, and so are site sets the browser does not use.
"""

from __future__ import annotations

import hashlib
import sys
import time
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "release"
KEYS = ["mtb", "mlep", "mav", "msmeg", "rha1", "sav"]

DATA_FILES = (
    sorted(p.relative_to(HERE).as_posix() for p in (HERE / "data").glob("NC_*.gbk.gz"))
    + [f"data/expression_{d}{s}" for d in ("microarray", "rnaseq", "combined")
       for s in (".tsv.gz", "_samples.tsv", "_categories.tsv")]
    + ["data/expression_microarray_series.tsv", "data/expression_rnaseq_series.tsv"]
    + ["data/operons/roback2007.tsv", "data/operons/uplekar2013.tsv"]
    + ["data/sites/cortes2013.tsv", "data/sites/dhalluin2023.tsv", "data/sites/ju2024.tsv"]
    + ["data/sites/shell2015.tsv", "data/junctions/junctions.tsv", "data/genes/essentiality.tsv",
       "data/expression_rnaseq_flags.tsv"]
    + ["data/regulators/targets.tsv", "data/regulators/motifs.tsv",
       "data/regulators/predicted_sites.tsv", "data/regulators/enrichment.tsv"]
    + [f"work/{k}.{s}" for k in KEYS
       for s in ("genes.tsv", "replicons.tsv", "proteins.faa", "pfam.tsv", "cog.tsv",
                 "alphafold.tsv")]
    + ["work/orthologs.tsv", "work/ortholog_methods.tsv", "work/cog_categories.tsv"]
)  # fmt: skip

README = """\
Operon Correlation Browser: processed data for the M. tuberculosis H37Rv example
Built {date} with https://github.com/BrianKWeiner/operon-correlation-browser

Unzip into examples/tuberculosis/ of a clone of the repository, then:
    ocb build config.yaml --stage correlate
    ocb build config.yaml --stage operons
    ocb build config.yaml --stage bundle
This skips the downloads, DIAMOND and the domain databases. The full rebuild from
the original sources is described in the repository README.

CONTENTS
data/NC_*.gbk.gz                  Genomes from NCBI RefSeq (H37Rv NC_000962.3 and five
                                  related genomes). Public domain (NCBI).
data/expression_microarray.tsv.gz Genes (H37Rv Rv locus tags) x GEO samples (GSM). Values
                                  are the submitters' processed values from each GEO series
                                  matrix, on a log2 scale (linear values log2-transformed,
                                  log10/ln rescaled to log2); several probes per gene averaged;
                                  blank = missing. Not normalized across series: the browser
                                  z-scores each gene within each series.
data/expression_rnaseq.tsv.gz     The same for processed RNA-seq tables from GEO: counts as
                                  log2(CPM+1), TPM/FPKM as log2(x+1).
data/expression_combined.tsv.gz   Both side by side.
*_samples.tsv                     One row per GSM: series, platform, channel type, value type
                                  as GEO declares it, transform applied, strain call and text,
                                  whether used and why not.
*_series.tsv                      One row per GEO series (and platform) considered, with the
                                  reason for any rejection.
*_categories.tsv                  Condition class per sample (keyword rules).
data/operons/                     Roback et al. 2007 and Uplekar et al. 2013 operon maps as
                                  gene/operon tables. CC BY-NC (as published).
data/sites/                       Transcription start sites and 3' ends: Cortes et al. 2013,
                                  D'Halluin et al. 2023, Ju et al. 2024; Shell et al. 2015
                                  start sites (used for the junction table). CC BY.
data/junctions/junctions.tsv      Same-strand neighbor junctions (gap <= 300 bp): start-site
                                  class, antisense start, predicted hairpin (ViennaRNA) and
                                  SEnd-seq readthrough (Ju et al. 2024 reads, GEO GSE211992).
                                  Built by build_extras.py; provenance in the file header.
data/genes/essentiality.tsv       TnSeq calls (DeJesus et al. 2017) and CRISPRi calls and
                                  vulnerability index (Bosch et al. 2021), with a possible
                                  polar-effect note. CC BY 4.0.
data/expression_rnaseq_flags.tsv  RNA-seq series flagged for read sharing between
                                  overlapping genes.
data/regulators/                  Regulator binding from ChIP-seq and the matched overexpression
                                  experiments (Minch et al. 2015, Nat Commun 6:5829, CC BY 4.0):
                                  targets.tsv one row per regulator-target pair in the promoter
                                  window; motifs.tsv the published consensus plus matrices
                                  re-derived from the released peak sequences with MEME;
                                  predicted_sites.tsv a FIMO scan of every promoter, each site
                                  carrying how often that regulator's predictions the ChIP
                                  experiment confirmed; enrichment.tsv COG and KEGG enrichment of
                                  each bound set, Benjamini-Hochberg corrected.
work/*.genes.tsv, *.replicons.tsv, *.proteins.faa
                                  Genes and proteins read from the GenBank files.
work/orthologs.tsv                Reciprocal best hits (DIAMOND) to each related genome.
work/*.pfam.tsv, *.cog.tsv        Pfam 39.0 domains (gathering thresholds) and COG (CDD 3.22).
work/*.alphafold.tsv              UniProt accessions with an AlphaFold DB prediction.

NOT INCLUDED
The REMap operon maps (Pelly et al. 2016): their supplement carries no reuse licence.
fetch_operons.py in the repository downloads them for a local build.

LICENSES AND CITATION
GEO data are public; no series used carries an explicit reuse restriction. Cite the
original GEO series (listed in the *_series.tsv files, with PubMed IDs) and the
publications above when you use their data.
"""


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def add(zf: zipfile.ZipFile, src: Path, arc: str) -> None:
    # gzip is already compressed; storing it is faster and no larger.
    method = zipfile.ZIP_STORED if src.suffix == ".gz" else zipfile.ZIP_DEFLATED
    zf.write(src, arc, compress_type=method)


def main() -> int:
    missing = [f for f in DATA_FILES if not (HERE / f).exists()]
    site = HERE / "site_public"
    if missing:
        print("missing (run the full build first):\n  " + "\n  ".join(missing), file=sys.stderr)
        return 1
    if not (site / "index.html").exists():
        print("missing site_public/: run  ocb build config.yaml --public --output site_public",
              file=sys.stderr)  # fmt: skip
        return 1
    OUT.mkdir(parents=True, exist_ok=True)

    data_zip = OUT / "ocb-tuberculosis-data.zip"
    sums = []
    with zipfile.ZipFile(data_zip, "w") as zf:
        for f in DATA_FILES:
            add(zf, HERE / f, f)
            sums.append(f"{sha256(HERE / f)}  {f}")
        zf.writestr("DATA_README.txt", README.format(date=time.strftime("%Y-%m-%d")))
        zf.writestr("SHA256SUMS.txt", "\n".join(sums) + "\n")

    site_zip = OUT / "ocb-tuberculosis-site.zip"
    with zipfile.ZipFile(site_zip, "w") as zf:
        for p in sorted(site.rglob("*")):
            if p.is_file():
                add(zf, p, p.relative_to(site).as_posix())

    lines = [f"{sha256(z)}  {z.name}" for z in (data_zip, site_zip)]
    (OUT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
    for z in (data_zip, site_zip):
        print(f"{z}  {z.stat().st_size / 1e6:.1f} MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
