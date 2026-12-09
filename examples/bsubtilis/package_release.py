"""Package the processed B. subtilis data and the public site for a GitHub release.

Usage:  python -I package_release.py

Run after the full build, including the public site:
    ocb build config.yaml --public --output site_public

Writes to ./data/release/ (git-ignored):
  ocb-bsubtilis-data.zip   processed inputs, laid out as config.yaml expects, with
                       DATA_README.txt and a per-file SHA256SUMS.txt inside
  ocb-bsubtilis-site.zip   the public site
  SHA256SUMS.txt       checksums of both

Unlike the tuberculosis example, nothing here has to be withheld: every source was chosen
for a licence that permits redistribution, so the public bundle and the full one hold the
same data. That was a constraint on which sources were used, not an afterthought.
"""

from __future__ import annotations

import hashlib
import sys
import time
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "release"
KEYS = ["bsu", "bli", "ban", "lmo", "sau", "efa", "cdi", "spn"]

DATA_FILES = (
    sorted(p.relative_to(HERE).as_posix() for p in (HERE / "data").glob("NC_*.gbk.gz"))
    + [f"data/expression_rnaseq{s}"
       for s in (".tsv.gz", "_samples.tsv", "_categories.tsv", "_series.tsv")]
    # BSGatlas operons and sites carry redistribute: false, so they are not packaged.
    + ["data/operons/odb4.tsv", "data/sites/mandell.tsv"]
    + ["data/regulators/targets.tsv"]
    + [f"work/{k}.{s}" for k in KEYS
       for s in ("genes.tsv", "replicons.tsv", "proteins.faa", "pfam.tsv", "cog.tsv")]
    + ["work/orthologs.tsv", "work/ortholog_methods.tsv", "work/cog_categories.tsv"]
)  # fmt: skip

README = """\
Operon Correlation Browser: processed data for the Bacillus subtilis 168 example
Built {date} with https://github.com/BrianKWeiner/operon-correlation-browser

Unzip into examples/bsubtilis/ of a clone of the repository, then:
    ocb build config.yaml --stage correlate
    ocb build config.yaml --stage operons
    ocb build config.yaml --stage bundle

CONTENTS
data/NC_*.gbk.gz          RefSeq genomes: B. subtilis 168 (NC_000964.3) and seven
                          relatives, ordered by orthologs retained. Public domain. Note
                          the locus tags: the classic BSU00010 form survives only as
                          old_locus_tag, RefSeq having renamed it BSU_00010.
data/expression_rnaseq*   Genes x GEO samples on a log2 scale, from 22 public RNA-seq
                          series, 548 samples; plus per-sample metadata with
                          column_order_unverified, every series considered with the
                          reason for any rejection, and a condition class per sample.
                          Not normalised across series: the browser z-scores each gene
                          within each series.
data/operons/odb4.tsv     658 literature-curated operons, Operon DataBase v4, CC BY 4.0.
data/sites/mandell.tsv    23,456 transcript 3' ends in wild type and in NusA-depleted,
                          nusG-deleted and double backgrounds, plus 4,200 intrinsic
                          terminators (Mandell et al. 2021, eLife 10:e61880). CC0.
data/regulators/          3,040 curated regulator-target interactions over 153
                          regulators, signed activation or repression (Arrieta-Ortiz et
                          al. 2015, Mol Syst Biol 11:839). CC BY 4.0.
work/*                    Parsed annotation, Pfam domains, COG categories and reciprocal
                          best hits for all eight genomes.

MEASURED, NOT ASSUMED
Operon-pair AUC 0.909, from `python -m ocb.check_null config.yaml`: the chance that a
co-transcribed adjacent pair out-correlates an adjacent opposite-strand pair. Median r
0.803 operon-like, 0.322 opposite-strand, 0.149 random. That is higher than the E. coli
compendium reaches with four times the samples, so sample count is not what decides
whether a compendium can see operons.

CAVEATS THAT TRAVEL WITH THE DATA
One series, GSE206047, is 36% of the samples. 48% of samples had their table column
matched to a sample by order rather than by name, flagged per sample. Both change how a
single correlation should be read.

WHAT IS NOT HERE, AND WHY
No transcription start sites and no binding-site track. BSGatlas has 3,390 start sites
but only 7 come from sources cleared for reuse: 2,684 derive from Nicolas et al. 2012
alone, which is AAAS copyright, and most of the rest name DBTBS. It is therefore excluded
whole from this bundle, though the repository still builds it locally. For binding, no
redistributable genome-wide map exists for this organism: DBTBS holds 1,475 relations
with motif positions but carries its authors' copyright and offers no bulk download, and
GEO has only four sequence-specific transcription-factor ChIP-seq series. The browser
says so in place of the track rather than leaving an empty toggle.

LICENCES
Everything here permits redistribution; per-file terms are above.
"""


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(zf: zipfile.ZipFile, path: Path, arc: str) -> None:
    zf.write(path, arc)


def main() -> int:
    missing = [f for f in DATA_FILES if not (HERE / f).exists()]
    if missing:
        print("missing inputs, run the full build first:", file=sys.stderr)
        for m in missing[:12]:
            print("  " + m, file=sys.stderr)
        return 1
    site = HERE / "site_public"
    if not site.is_dir():
        print(f"{site} not found: run `ocb build config.yaml --public --output site_public`",
              file=sys.stderr)  # fmt: skip
        return 1
    OUT.mkdir(parents=True, exist_ok=True)
    date = time.strftime("%Y-%m-%d")

    data_zip = OUT / "ocb-bsubtilis-data.zip"
    sums = []
    with zipfile.ZipFile(data_zip, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for f in DATA_FILES:
            add(zf, HERE / f, f)
            sums.append(f"{sha256(HERE / f)}  {f}")
        # Names match the tuberculosis bundle: scripts/get_data.sh verifies the inner
        # SHA256SUMS.txt after unpacking, so renaming either file breaks that check.
        zf.writestr("DATA_README.txt", README.format(date=date))
        zf.writestr("SHA256SUMS.txt", "\n".join(sums) + "\n")

    site_zip = OUT / "ocb-bsubtilis-site.zip"
    with zipfile.ZipFile(site_zip, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in sorted(site.rglob("*")):
            if p.is_file():
                add(zf, p, p.relative_to(site).as_posix())

    lines = []
    for z in (data_zip, site_zip):
        lines.append(f"{sha256(z)}  {z.name}")
        print(f"{z.name}: {z.stat().st_size / 1e6:.1f} MB")
    (OUT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
