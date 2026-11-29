"""Map M. bovis BCG and M. bovis AF2122/97 locus tags to H37Rv Rv locus tags.

Used by build_expression_rnaseq.py (--strains extended+bcg) for RNA-seq tables keyed
by BCG_xxxx, BCG_RSxxxxx, Mbxxxx / BQ2027_MBxxxx or BQ2027_RSxxxxx tags. The map is
built from four GenBank records (downloaded once into data/annotation/bovis/):

  NC_008769.1  BCG Pasteur 1173P2, RefSeq: BCG_RS tags, old BCG_ tags, gene names and
               'similar to AA sequence:RefSeq:NP_...' inferences
  AM408590.1   BCG Pasteur 1173P2, original annotation: notes such as
               'Differs from Rv0001 by 1aa' or 'Differs from Mb0004 by 1aa'
  NC_002945.4  M. bovis AF2122/97, RefSeq: BQ2027_RS tags, old BQ2027_MB tags, names
  LT708304.1   M. bovis AF2122/97, original annotation: 'Equivalent to Rv0001' notes

Records that share a locus tag (a RefSeq tag and its old_locus_tag) are merged into one
locus. Evidence per locus, first applicable wins:
  note               a curated note names one Rv tag as its equivalent ('Equivalent to',
                     'Differs from', 'Identical to'), or names exactly one Rv tag
  via Mb             a BCG note names exactly one Mb tag, and that Mb locus maps by note
  identical protein  the translation equals that of exactly one H37Rv protein
  protein inference  the RefSeq inference names an H37Rv protein (NP_ of NC_000962.3)
  name               the gene name is the unique name of one H37Rv gene
The H37Rv side (protein accessions and translations) comes from data/NC_000962.3.gbk.gz
(fetch_data.py). Notes naming several Rv tags as equivalent (fused genes) give no
evidence. Two loci may map to one Rv gene (a gene split by a frameshift, or a duplicated
region); the RNA-seq builder then sums counts, or averages other values, as for any
repeated id.

Coverage with the records above (2026-11-28): BCG Pasteur 3803 of 3988 loci, covering
3688 of 3906 H37Rv genes; AF2122/97 3901 of 3994 loci, covering 3797 genes. Where
both exist, note and identical-protein evidence disagree for 3 of 2722 loci.

All files are read as text with Biopython; nothing downloaded is executed.
"""

from __future__ import annotations

import gzip
import re
from collections import Counter
from collections.abc import Callable, Iterable
from pathlib import Path

RECORDS = (
    ("NC_008769.1", "M. bovis BCG Pasteur 1173P2 (RefSeq)"),
    ("AM408590.1", "M. bovis BCG Pasteur 1173P2 (original annotation)"),
    ("NC_002945.4", "M. bovis AF2122/97 (RefSeq)"),
    ("LT708304.1", "M. bovis AF2122/97 (original annotation)"),
)
EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id={acc}&rettype=gbwithparts&retmode=text&tool=ocb")  # fmt: skip

# Identifiers of the two annotated M. bovis genomes, as found in deposited tables.
BOVIS_ID = re.compile(
    r"(?<![A-Za-z0-9])(BCG_RS\d{5}|BQ2027_RS\d{5}|BCG_\d{4}[A-Za-z]{0,2}|"
    r"(?:BQ2027_)?MB\d{4}[A-Za-z]{0,2})(?![A-Za-z0-9])",
    re.I,
)
# 'Equivalent to Rv0001', 'Equivalent to 5' end of Rv0107c', 'Differs from Mb0037c and
# Rv0036c by 1aa', 'identical to Rv1789'; not 'Equivalent to Rv1588 and Rv0095c' (fusion).
NOTE_LEAD = re.compile(
    r"(?:Equivalent to|Differs from|[Ii]dentical to)\s+"
    r"(?:(?:the )?(?:5'|3'|NH2|COOH|N-terminal|C-terminal)[ -]?(?:end|part|half) of\s+)?"
    r"(?:Mb\w+\s+and\s+)?(Rv\d{4}[A-Za-z]{0,2})(?![A-Za-z0-9])(?!\s*(?:and|,|/|-)\s*Rv)"
)
MB_IN_NOTE = re.compile(r"(?<![A-Za-z0-9])Mb(\d{4}[A-Za-z]{0,2})(?![A-Za-z0-9])")


def bovis_key(raw: str) -> str | None:
    """Canonical key of one BCG or Mb identifier, or None.

    Case is ignored, BQ2027_MB0001 and Mb0001 are the same, and the complement-strand
    'c' is dropped (BCG_0008c = BCG_0008) while variant letters stay (Mb3229A).
    """
    m = BOVIS_ID.fullmatch(raw.strip())
    if not m:
        return None
    s = m.group(1).upper()
    if s.startswith("BQ2027_MB"):
        s = s[len("BQ2027_") :]
    if "_RS" in s:
        return s
    m2 = re.fullmatch(r"(BCG_|MB)(\d{4})([A-Z]{0,2})", s)
    if not m2:
        return None
    prefix, digits, suf = m2.groups()
    if suf == "C":
        suf = ""
    elif len(suf) == 2 and "C" in suf:
        suf = suf.replace("C", "", 1)
    return prefix + digits + suf


def find_bovis_id(raw: str) -> str | None:
    """Canonical key of the single BCG/Mb identifier in a cell, or None (none or several)."""
    keys = {k for m in BOVIS_ID.finditer(raw) if (k := bovis_key(m.group(1)))}
    return keys.pop() if len(keys) == 1 else None


def _open(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def parse_loci(paths: Iterable[Path]) -> list[dict]:
    """One dict per gene locus over all records, merged by shared locus tags."""
    from Bio import SeqIO  # imported here: only BCG runs need it

    raw: list[dict] = []
    for path in paths:
        with _open(Path(path)) as fh:
            for rec in SeqIO.parse(fh, "genbank"):
                by_tag: dict[str, dict] = {}
                for f in rec.features:
                    if f.type not in ("gene", "CDS"):
                        continue
                    q = f.qualifiers
                    tags = {k for t in q.get("locus_tag", []) + q.get("old_locus_tag", [])
                            if (k := bovis_key(t))}  # fmt: skip
                    if not tags:
                        continue
                    first = sorted(tags)[0]
                    loc = by_tag.setdefault(first, {"tags": set(), "notes": [], "names": set(),
                                                    "proteins": set(), "seqs": set()})  # fmt: skip
                    loc["tags"] |= tags
                    loc["notes"] += q.get("note", [])
                    loc["names"] |= set(q.get("gene", []))
                    loc["seqs"] |= {x.rstrip("*") for x in q.get("translation", [])}
                    for inf in q.get("inference", []):
                        loc["proteins"] |= set(re.findall(r"RefSeq:(NP_\d+)", inf))
                raw.extend(by_tag.values())
    # merge loci that share any tag (RefSeq BCG_RS tag + old BCG_ tag + original record)
    owner: dict[str, int] = {}
    merged: list[dict | None] = []
    for loc in raw:
        hits = sorted({owner[t] for t in loc["tags"] if t in owner})
        if hits:
            idx, parts = hits[0], [merged[j] for j in hits[1:]] + [loc]
            for j in hits[1:]:
                merged[j] = None
        else:
            idx, parts = len(merged), [loc]
            merged.append({"tags": set(), "notes": [], "names": set(), "proteins": set(),
                           "seqs": set()})  # fmt: skip
        tgt = merged[idx]
        for part in parts:
            for k in ("tags", "names", "proteins", "seqs"):
                tgt[k] |= part[k]
            tgt["notes"] += part["notes"]
            for t in part["tags"]:
                owner[t] = idx
    return [m for m in merged if m is not None]


def build_map(
    loci: list[dict],
    rv_of: Callable[[str], str | None],
    h37rv: dict[str, dict],
) -> tuple[dict[str, str], list[dict]]:
    """(tag key -> Rv id, one row per locus with its evidence).

    rv_of resolves text naming one Rv tag to a reference id (None otherwise). h37rv
    holds 'protein' (NP_ accession without version -> id), 'sequence' (translation ->
    set of ids) and 'name' (unique lower-case gene name -> id) for the reference.
    """

    def note_rv(loc: dict) -> str | None:
        lead = {r for n in loc["notes"] for t in NOTE_LEAD.findall(n) if (r := rv_of(t))}
        if lead:
            return lead.pop() if len(lead) == 1 else None
        found = {r for n in loc["notes"] for t in re.findall(r"Rv\d{4}[A-Za-z]{0,2}", n)
                 if (r := rv_of(t))}  # fmt: skip
        return found.pop() if len(found) == 1 else None

    def note_mb(loc: dict) -> str | None:
        found = {bovis_key("Mb" + m) for n in loc["notes"] for m in MB_IN_NOTE.findall(n)}
        found.discard(None)
        return found.pop() if len(found) == 1 else None

    by_tag = {t: loc for loc in loci for t in loc["tags"]}
    rows = []
    for loc in loci:
        rv, how = note_rv(loc), "note"
        if rv is None and not any(t.startswith("MB") for t in loc["tags"]):
            mb = note_mb(loc)
            if mb and mb in by_tag:
                rv, how = note_rv(by_tag[mb]), "via Mb"
        if rv is None:
            hits = {r for q in loc["seqs"] for r in h37rv["sequence"].get(q, ())}
            rv, how = (hits.pop(), "identical protein") if len(hits) == 1 else (None, "")
        if rv is None:
            hits = {h37rv["protein"][p] for p in loc["proteins"] if p in h37rv["protein"]}
            rv, how = (hits.pop(), "protein inference") if len(hits) == 1 else (None, "")
        if rv is None:
            names = {re.sub(r"_\d+$", "", x).lower() for x in loc["names"]}
            hits = {h37rv["name"][n] for n in names if n in h37rv["name"]}
            rv, how = (hits.pop(), "name") if len(hits) == 1 else (None, "")
        rows.append({"tags": ",".join(sorted(loc["tags"])), "rv": rv or "",
                     "evidence": how if rv else "none"})  # fmt: skip
    out = {}
    for row in rows:
        if row["rv"]:
            for t in row["tags"].split(","):
                out[t] = row["rv"]
    return out, rows


def coverage(rows: list[dict], n_ref: int) -> str:
    """One-line summary per genome (BCG_ and Mb loci) of how many loci map, and how."""
    lines = []
    for label, prefix in (("BCG Pasteur 1173P2", "BCG_"), ("M. bovis AF2122/97", "MB")):
        sub = [r for r in rows if any(t.startswith(prefix) and "_RS" not in t
                                      for t in r["tags"].split(","))]  # fmt: skip
        mapped = [r for r in sub if r["rv"]]
        ev = Counter(r["evidence"] for r in mapped)
        n_rv = len({r["rv"] for r in mapped})
        lines.append(f"{label}: {len(mapped)}/{len(sub)} loci map to {n_rv}/{n_ref} Rv genes ("
                     + ", ".join(f"{k} {v}" for k, v in ev.most_common()) + ")")  # fmt: skip
    return "\n".join(lines)


def ensure_records(cache: Path, download: Callable[[str], bytes | None]) -> list[Path]:
    """Download the four GenBank records once (gzipped, version checked); return paths."""
    cache.mkdir(parents=True, exist_ok=True)
    paths = []
    for acc, _label in RECORDS:
        dest = cache / f"{acc}.gbk.gz"
        if not dest.exists():
            body = download(EFETCH.format(acc=acc)) or b""
            head = body[:2000].decode("ascii", "replace")
            version = re.search(r"^VERSION\s+(\S+)", head, re.M)
            if not body.startswith(b"LOCUS") or not version or version.group(1) != acc:
                raise RuntimeError(f"{acc}: NCBI did not return this GenBank record version")
            tmp = dest.with_name(dest.name + ".part")
            with gzip.open(tmp, "wb") as fh:
                fh.write(body)
            tmp.replace(dest)
        paths.append(dest)
    return paths


def h37rv_evidence(genbank: Path, rv_of: Callable[[str], str | None],
                   names: dict[str, str]) -> dict[str, dict]:  # fmt: skip
    """The reference side of build_map: NP_ accessions and translations of the H37Rv
    GenBank file (empty when the file is absent) plus the unique gene names given."""
    out: dict[str, dict] = {"protein": {}, "sequence": {}, "name": names}
    if not genbank.exists():
        return out
    from Bio import SeqIO

    with _open(genbank) as fh:
        for rec in SeqIO.parse(fh, "genbank"):
            for f in rec.features:
                if f.type != "CDS":
                    continue
                rv = rv_of((f.qualifiers.get("locus_tag") or [""])[0])
                if not rv:
                    continue
                for p in f.qualifiers.get("protein_id", []):
                    out["protein"][p.split(".")[0]] = rv
                for t in f.qualifiers.get("translation", []):
                    out["sequence"].setdefault(t.rstrip("*"), set()).add(rv)
    return out
