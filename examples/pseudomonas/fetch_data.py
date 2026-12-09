"""Download the GenBank files for the Pseudomonas aeruginosa PAO1 demo from NCBI.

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
    ("Pseudomonas aeruginosa PAO1", "GCF_000006765.1", ["NC_002516.2"]),
    ("Pseudomonas putida KT2440", "GCF_000007565.2", ["NC_002947.4"]),
    ("Pseudomonas syringae pv. tomato DC3000", "GCF_000007805.1", ["NC_004578.1"]),
    ("Acinetobacter baumannii ATCC 17978", "GCF_000015425.1", ["NC_009085.1"]),
    ("Stenotrophomonas maltophilia K279a", "GCF_000072485.1", ["NC_010943.1"]),
    ("Escherichia coli K-12 MG1655", "GCF_000005845.2", ["NC_000913.3"]),
    (
        "Burkholderia cenocepacia J2315",
        "GCF_000009485.1",
        ["NC_011000.1", "NC_011001.1", "NC_011002.1"],
    ),
    ("Bacillus subtilis subsp. subtilis str. 168", "GCF_000009045.1", ["NC_000964.3"]),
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
