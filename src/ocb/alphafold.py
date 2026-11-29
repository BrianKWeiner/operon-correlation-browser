"""Link proteins to AlphaFold DB structure predictions through UniProt.

For each genome, the NCBI taxon is read from the GenBank ``source`` feature and
UniProtKB is asked for that taxon's entries with their ordered locus names and
AlphaFoldDB cross-references (UniProt lists the cross-reference only when a
prediction exists). Ordered locus and ORF names are matched to the genome's gene ids and aliases,
ignoring case and punctuation. Output: ``<work_dir>/{key}.alphafold.tsv`` with
columns gene, uniprot; genes without a prediction are absent.

UniProt merges redundant proteomes, so some strains (for example M. avium 104)
have few entries of their own; their genes simply get no link.
"""

from __future__ import annotations

import csv
import gzip
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

from .ingest import read_tables

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
FIELDS = "accession,reviewed,gene_oln,gene_orf,xref_alphafolddb"


def _norm(s: str) -> str:
    return re.sub(r"[^A-Z0-9]", "", s.upper())


def taxon_of(genbank: Path) -> str | None:
    opener = gzip.open if str(genbank).endswith(".gz") else open
    with opener(genbank, "rt", errors="replace") as fh:
        for line in fh:
            m = re.search(r'/db_xref="taxon:(\d+)"', line)
            if m:
                return m.group(1)
            if line.startswith("ORIGIN"):
                break
    return None


def fetch_uniprot(taxon: str, dest: Path) -> None:
    query = urllib.parse.urlencode(
        {"query": f"organism_id:{taxon}", "fields": FIELDS, "format": "tsv"}
    )
    req = urllib.request.Request(f"{UNIPROT_STREAM}?{query}", headers={"User-Agent": "ocb"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=600) as resp:
                body = resp.read()
            break
        except Exception:
            if attempt == 2:
                raise
            time.sleep(5)
    if not body.startswith(b"Entry\t"):
        raise RuntimeError(f"UniProt returned an unexpected response for taxon {taxon}")
    tmp = dest.with_name(dest.name + ".part")
    tmp.write_bytes(body)
    tmp.replace(dest)


def link_genome(work_dir: Path, key: str, uniprot_tsv: Path) -> dict[str, str]:
    """Gene id -> UniProt accession with an AlphaFold prediction."""
    names: dict[str, tuple[int, str]] = {}  # normalized locus name -> (rank, accession)
    with open(uniprot_tsv, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r.get("AlphaFoldDB", "").strip():
                continue
            rank = 0 if r.get("Reviewed") == "reviewed" else 1
            text = r.get("Gene Names (ordered locus)", "") + " " + r.get("Gene Names (ORF)", "")
            for name in re.split(r"[\s/;,]+", text):
                if name:
                    k = _norm(name)
                    if k not in names or rank < names[k][0]:
                        names[k] = (rank, r["Entry"])
    out: dict[str, str] = {}
    for rep in read_tables(work_dir, key):
        for g in rep.genes:
            for ident in [g.id, *g.aliases]:
                hit = names.get(_norm(ident))
                if hit:
                    out[g.id] = hit[1]
                    break
    return out


def annotate(cfg, force: bool = False, log=print) -> None:
    for genome in [cfg.reference, *cfg.comparisons]:
        out_path = cfg.work_dir / f"{genome.key}.alphafold.tsv"
        genes_tsv = cfg.work_dir / f"{genome.key}.genes.tsv"
        raw = cfg.work_dir / f"{genome.key}.uniprot.tsv"
        # A UniProt download made with an older field list is stale.
        header = raw.read_text().split("\n", 1)[0] if raw.exists() else ""
        raw_ok = header.count("\t") == FIELDS.count(",")
        if (
            raw_ok
            and out_path.exists()
            and not force
            and out_path.stat().st_mtime >= max(genes_tsv.stat().st_mtime, raw.stat().st_mtime)
        ):
            log(f"[alphafold] {genome.key}: up to date")
            continue
        taxon = taxon_of(genome.genbank[0])
        if not taxon:
            log(f"[alphafold] {genome.key}: no NCBI taxon in the GenBank file; skipped")
            continue
        if force or not raw_ok:
            fetch_uniprot(taxon, raw)
        links = link_genome(cfg.work_dir, genome.key, raw)
        with open(out_path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["gene", "uniprot"])
            for gid, acc in links.items():
                w.writerow([gid, acc])
        n = sum(len(r.genes) for r in read_tables(cfg.work_dir, genome.key))
        log(f"[alphafold] {genome.key}: {len(links)} of {n} genes have an AlphaFold prediction "
            f"(taxon {taxon})")  # fmt: skip
