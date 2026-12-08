"""Download the GenBank files for the Bacillus subtilis 168 demo from NCBI.

Usage:  python fetch_data.py [--update]

Files go to ./data/ (git-ignored), one gzipped GenBank flat file per replicon.
Checksums are compared against CHECKSUMS.sha256 next to this script: a mismatch
means NCBI has changed the record (for example a re-annotation) and is reported.
Pass --update to accept the new files and rewrite the checksum list.

Accessions were checked against NCBI on 2026-12-08 (assembly, version, replicons,
and the locus-tag qualifiers each record actually carries).
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import sys
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
CHECKSUMS = HERE / "CHECKSUMS.sha256"
EFETCH = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text&tool=ocb"
)

# (genome, RefSeq assembly, replicon accessions with version)
GENOMES = [
    ("Bacillus subtilis subsp. subtilis str. 168", "GCF_000009045.1", ["NC_000964.3"]),
    ("Bacillus licheniformis DSM 13", "GCF_000011645.1", ["NC_006270.3"]),
    ("Bacillus anthracis str. Ames Ancestor", "GCF_000008445.1", ["NC_007530.2"]),
    ("Listeria monocytogenes EGD-e", "GCF_000196035.1", ["NC_003210.1"]),
    ("Staphylococcus aureus subsp. aureus NCTC 8325", "GCF_000013425.1", ["NC_007795.1"]),
    ("Enterococcus faecalis V583", "GCF_000007785.1", ["NC_004668.1"]),
    ("Streptococcus pneumoniae TIGR4", "GCF_000006885.1", ["NC_003028.3"]),
    ("Clostridioides difficile 630", "GCF_000009205.2", ["NC_009089.1"]),
]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with gzip.open(path, "rb") as fh:  # hash the content, not the gzip wrapper
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(url: str, tries: int = 5) -> bytes:
    """GET with exponential backoff. NCBI answers 429 when the rate limit is hit."""
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as resp:
                return resp.read()
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503) or attempt == tries - 1:
                raise
            wait = 2.0 * 2**attempt
            print(f"  HTTP {exc.code}; retrying in {wait:.0f}s")
            time.sleep(wait)
    raise RuntimeError("unreachable")


def download(acc: str, dest: Path) -> None:
    text = fetch(EFETCH.format(acc=acc))
    if not text.startswith(b"LOCUS"):
        raise RuntimeError(f"{acc}: NCBI returned something other than a GenBank record")
    version = next(
        (ln.split()[1] for ln in text.decode().splitlines() if ln.startswith("VERSION")), ""
    )
    if version != acc:
        raise RuntimeError(f"{acc}: NCBI returned version {version}; update GENOMES")
    tmp = dest.with_suffix(".tmp")
    with gzip.open(tmp, "wb") as fh:
        fh.write(text)
    tmp.replace(dest)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--update", action="store_true", help="accept changed files")
    args = ap.parse_args()
    DATA.mkdir(exist_ok=True)
    known = {}
    if CHECKSUMS.exists():
        for line in CHECKSUMS.read_text().splitlines():
            digest, name = line.split(maxsplit=1)
            known[name] = digest
    current, problems = {}, []
    for genome, assembly, accs in GENOMES:
        for acc in accs:
            dest = DATA / f"{acc}.gbk.gz"
            if not dest.exists():
                print(f"downloading {acc} ({genome}, {assembly})")
                download(acc, dest)
                time.sleep(1.0)  # stay well under NCBI's 3 requests/second
            digest = sha256(dest)
            current[dest.name] = digest
            if dest.name in known and known[dest.name] != digest:
                problems.append(f"{dest.name}: checksum differs from CHECKSUMS.sha256")
    if problems and not args.update:
        print("\n".join(problems), file=sys.stderr)
        print("Re-run with --update to accept the new files.", file=sys.stderr)
        return 1
    if args.update or not known or set(current) - set(known):
        CHECKSUMS.write_text("".join(f"{d}  {n}\n" for n, d in sorted(current.items())))
    print(f"{len(current)} files in {DATA}, checksums OK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
