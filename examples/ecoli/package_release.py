"""Package the processed E. coli data and the public site for a GitHub release.

Usage:  python -I package_release.py

Run after the full build, including the public site:
    ocb build config.yaml --public --output site_public

Writes to ./data/release/ (git-ignored):
  ocb-ecoli-data.zip   processed inputs, laid out as config.yaml expects, with
                       DATA_README.txt and a per-file SHA256SUMS.txt inside
  ocb-ecoli-site.zip   the public site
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
KEYS = ["eco", "sfl", "stm", "kpn", "ype", "pae", "vch", "bps"]

DATA_FILES = (
    sorted(p.relative_to(HERE).as_posix() for p in (HERE / "data").glob("NC_*.gbk.gz"))
    + [f"data/expression_rnaseq{s}"
       for s in (".tsv.gz", "_samples.tsv", "_categories.tsv", "_series.tsv")]
    + ["data/operons/odb4.tsv", "data/sites/cappable.tsv", "data/sites/adams.tsv"]
    + ["data/regulators/targets.tsv", "data/regulators/sites.tsv"]
    + [f"work/{k}.{s}" for k in KEYS
       for s in ("genes.tsv", "replicons.tsv", "proteins.faa", "pfam.tsv", "cog.tsv")]
    + ["work/orthologs.tsv", "work/ortholog_methods.tsv", "work/cog_categories.tsv"]
)  # fmt: skip

README = """\
Operon Correlation Browser: processed data for the Escherichia coli K-12 MG1655 example
Built {date} with https://github.com/BrianKWeiner/operon-correlation-browser

Unzip into examples/ecoli/ of a clone of the repository, then:
    ocb build config.yaml --stage correlate
    ocb build config.yaml --stage operons
    ocb build config.yaml --stage bundle
This skips the GEO harvest, DIAMOND and the domain databases. The full rebuild from the
original sources is described in the repository README.

CONTENTS
data/NC_*.gbk.gz             Genomes from NCBI RefSeq: K-12 MG1655 (NC_000913.3) and seven
                             related genomes, ordered by orthologs retained rather than by
                             taxonomic distance, because the two disagree. Public domain.
data/expression_rnaseq.tsv.gz
                             Genes (b-numbers) x GEO samples (GSM), log2 scale, blank =
                             missing. 85 public RNA-seq series, 2,476 samples. Counts as
                             log2(CPM+1); TPM/FPKM as log2(x+1); values already on a log
                             scale left alone. Not normalized across series: the browser
                             z-scores each gene within each series, which is what lets
                             series from different labs be combined at all.
_samples.tsv                 One row per GSM: series, title, source, characteristics, the
                             value type inferred, and column_order_unverified.
_series.tsv                  One row per series considered, with the reason for any
                             rejection, so the compendium can be audited without re-running
                             the harvest.
_categories.tsv              Condition class per sample, from keyword rules over the
                             sample's own text and then its series title.
data/operons/odb4.tsv        2,843 literature-curated operons from Operon DataBase v4
                             (operondb.jp), each traced to a PMID. CC BY 4.0. Curation of
                             published experiments, not a genome-wide prediction: absence
                             of an operon call is not evidence against one.
data/sites/cappable.tsv      16,359 transcription start sites, Cappable-seq (Ettwiller et
                             al. 2016, BMC Genomics 17:199). CC BY 4.0 with the Creative
                             Commons Public Domain Dedication waiver over the data.
                             Published on U00096.2 and lifted here to NC_000913.3 by
                             flanking sequence; all placed, none dropped. The class
                             (primary/internal/antisense/orphan) is computed against the
                             RefSeq genes, not taken from the paper.
data/sites/adams.tsv         4,188 transcript 3' ends in three growth conditions plus
                             Rho-dependent termination regions (Adams et al. 2021, eLife
                             10:e62438). CC0. Already on NC_000913.3.
data/regulators/targets.tsv  26,668 regulator-target pairs for 49 regulators, from
data/regulators/sites.tsv    proChIPdb (Decker et al. 2022, NAR 50:D1077), SBRG/ChIPdb
                             pinned to commit cd0946db96ce, MIT licence. Binding only: there
                             is no matched overexpression experiment as there is for
                             M. tuberculosis, so a row means this regulator binds this
                             promoter, not that it changes that gene's transcription.
work/*.genes.tsv, *.proteins.faa, *.replicons.tsv
                             Parsed annotation per genome, from the GenBank files above.
work/*.pfam.tsv, *.cog.tsv   Pfam domains (pyhmmer against Pfam-A, gathering thresholds) and
                             COG categories (rpsblast against CDD).
work/orthologs.tsv           Reciprocal best hits (DIAMOND, >=25% identity, >=50% coverage),
                             with gene-order rescue; ortholog_methods.tsv records how each
                             call was made.

MEASURED, NOT ASSUMED
Operon-pair AUC 0.884: the chance that a co-transcribed adjacent pair out-correlates an
adjacent opposite-strand pair, computed by `python -m ocb.check_null config.yaml`. Median r
0.615 for operon-like pairs, 0.213 for opposite-strand neighbours, 0.089 for random pairs.
The opposite-strand control is matched for chromosomal position and batch, so the gap
between 0.615 and 0.213 is what co-transcription adds over proximity alone.

TWO CAVEATS WORTH KNOWING BEFORE READING ANY SINGLE CORRELATION
One series, GSE206047, contributes 46% of the samples, so this is not an even sample of
conditions. And 47 of the 85 series had their table columns matched to samples by column
order rather than by name; those samples carry column_order_unverified = 1 and can be
excluded from _samples.tsv if that matters for your use.

LICENCES
Every source here permits redistribution; see the per-file notes above and the `source`
strings in config.yaml. Two well-known sets were deliberately excluded for licence reasons
and are cited rather than bundled: RegulonDB, whose EULA forbids serving or deriving from
it, and Lally et al. 2025 (Nat Commun 16:4255), the larger 139-regulator binding compendium,
which is CC BY-NC-ND.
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

    data_zip = OUT / "ocb-ecoli-data.zip"
    sums = []
    with zipfile.ZipFile(data_zip, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for f in DATA_FILES:
            add(zf, HERE / f, f)
            sums.append(f"{sha256(HERE / f)}  {f}")
        # Names match the tuberculosis bundle: scripts/get_data.sh verifies the inner
        # SHA256SUMS.txt after unpacking, so renaming either file breaks that check.
        zf.writestr("DATA_README.txt", README.format(date=date))
        zf.writestr("SHA256SUMS.txt", "\n".join(sums) + "\n")

    site_zip = OUT / "ocb-ecoli-site.zip"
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
