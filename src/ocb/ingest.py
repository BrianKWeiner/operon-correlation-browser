"""Read GenBank files into per-genome gene tables (plan sections 5.2 and 6.1).

Each genome becomes a list of replicons, each with its genes in coordinate
order. Genes come from CDS and RNA features, plus ``gene`` features that have
neither (usually pseudogenes), so the gene order is complete.

Identifier rule: the first qualifier in ``id_qualifiers`` that a gene has wins.
When that qualifier holds several values (``old_locus_tag`` sometimes does),
the first value is the identifier and the rest become search aliases. A gene
with no identifier, or a duplicate one, is kept under a generated placeholder
and reported; genes are never dropped.
"""

from __future__ import annotations

import csv
import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path

from Bio import SeqIO

from ocb.config import Genome

FEATURE_PRIORITY = {"CDS": 0, "RNA": 1, "gene": 2}  # lower wins when one locus has several


@dataclass
class Gene:
    id: str
    name: str
    product: str
    start: int  # 1-based, inclusive; for a gene spanning the origin start > end
    end: int
    strand: str
    type: str
    pseudo: bool
    aliases: list[str] = field(default_factory=list)
    protein: str = ""


@dataclass
class Replicon:
    id: str
    name: str
    topology: str
    length: int
    genes: list[Gene]


@dataclass
class IngestReport:
    genome: str
    placeholders: list[str] = field(default_factory=list)
    duplicates: list[str] = field(default_factory=list)
    multi_valued: list[str] = field(default_factory=list)

    def lines(self) -> list[str]:
        out = []
        if self.placeholders:
            out.append(f"{self.genome}: {len(self.placeholders)} genes had no identifier "
                       f"(placeholders such as {self.placeholders[0]})")  # fmt: skip
        if self.duplicates:
            out.append(f"{self.genome}: {len(self.duplicates)} duplicate identifiers renamed "
                       f"(e.g. {self.duplicates[0]})")  # fmt: skip
        if self.multi_valued:
            out.append(f"{self.genome}: {len(self.multi_valued)} genes had several identifier "
                       f"values; used the first (e.g. {self.multi_valued[0]})")  # fmt: skip
        return out


def _open(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else open(path)


def _kind(ftype: str) -> str | None:
    if ftype == "CDS":
        return "CDS"
    if ftype.endswith("RNA"):
        return "RNA"
    if ftype == "gene":
        return "gene"
    return None


def _coords(feature, length: int) -> tuple[int, int]:
    parts = sorted(feature.location.parts, key=lambda p: int(p.start))
    start, end = int(parts[0].start) + 1, int(parts[-1].end)
    if len(parts) > 1 and end - start > length / 2:  # spans the origin
        gap = max(range(len(parts) - 1), key=lambda i: int(parts[i + 1].start) - int(parts[i].end))
        start, end = int(parts[gap + 1].start) + 1, int(parts[gap].end)
    return start, end


def _replicon_name(record) -> str:
    for f in record.features:
        if f.type == "source":
            q = f.qualifiers
            if "plasmid" in q:
                return f"plasmid {q['plasmid'][0]}"
            if "chromosome" in q:
                return f"chromosome {q['chromosome'][0]}"
    return "chromosome"


def read_genome(genome: Genome) -> tuple[list[Replicon], IngestReport]:
    report = IngestReport(genome.name)
    replicons: list[Replicon] = []
    seen_ids: set[str] = set()
    for path in genome.genbank:
        with _open(path) as fh:
            for record in SeqIO.parse(fh, "genbank"):
                replicons.append(_read_record(record, genome, report, seen_ids))
    return replicons, report


def _read_record(record, genome: Genome, report: IngestReport, seen_ids: set[str]) -> Replicon:
    length = len(record.seq)
    rid = record.id
    topology = (
        genome.topology.get(rid)
        or genome.topology.get("*")
        or record.annotations.get("topology", "circular")
    )
    # Group features by locus: keep the best feature (CDS > RNA > gene) and the gene feature.
    loci: dict = {}
    for f in record.features:
        kind = _kind(f.type)
        if kind is None:
            continue
        q = f.qualifiers
        key = (
            q.get("locus_tag", [None])[0]
            or q.get("old_locus_tag", [None])[0]
            or (int(f.location.start), int(f.location.end), f.location.strand)
        )
        entry = loci.setdefault(key, {"best": None, "gene": None})
        if kind == "gene":
            entry["gene"] = f
        if entry["best"] is None or FEATURE_PRIORITY[kind] < FEATURE_PRIORITY[entry["best"][1]]:
            entry["best"] = (f, kind)

    genes = []
    for entry in loci.values():
        f, kind = entry["best"]
        gene_f = entry["gene"] if kind != "gene" else None
        q = dict(f.qualifiers)
        if gene_f is not None:  # gene-level qualifiers fill gaps (e.g. /gene, /old_locus_tag)
            for k, v in gene_f.qualifiers.items():
                q.setdefault(k, v)
        start, end = _coords(f, length)
        strand = "-" if f.location.strand == -1 else "+"
        values = []
        for qual in genome.id_qualifiers:
            vals = [v for raw in q.get(qual, []) for v in raw.replace(",", " ").split()]
            if vals:
                values = vals
                break
        if len(values) > 1:
            report.multi_valued.append(values[0])
        if values:
            gid = values[0]
            for pattern, repl in genome.id_rewrite:
                gid = re.sub(pattern, repl, gid)
        else:
            gid = f"{rid}:{start}"
            report.placeholders.append(gid)
        if gid in seen_ids:
            n = 2
            while f"{gid}_{n}" in seen_ids:
                n += 1
            report.duplicates.append(gid)
            gid = f"{gid}_{n}"
        seen_ids.add(gid)
        aliases = []
        for qual in ("locus_tag", "old_locus_tag", "gene", "gene_synonym"):
            for raw in q.get(qual, []):
                for v in (
                    raw.replace(",", " ").split() if qual != "gene_synonym" else raw.split(";")
                ):
                    v = v.strip()
                    if v and v != gid and v not in aliases:  # includes the pre-rewrite id
                        aliases.append(v)
        pseudo = "pseudo" in q or "pseudogene" in q
        gtype = f.type if kind != "gene" else ("pseudogene" if pseudo else "gene")
        genes.append(
            Gene(
                id=gid,
                name=q.get("gene", [""])[0],
                product=q.get("product", [""])[0] or q.get("note", [""])[0][:120],
                start=start,
                end=end,
                strand=strand,
                type=gtype,
                pseudo=pseudo,
                aliases=aliases,
                protein=q.get("translation", [""])[0] if kind == "CDS" and not pseudo else "",
            )
        )
    if genome.gene_row == "protein_coding":
        genes = [g for g in genes if g.type == "CDS" and not g.pseudo]
    genes.sort(key=lambda g: (g.start, g.end))
    return Replicon(rid, _replicon_name(record), topology, length, genes)


# ---- Intermediate files (one stage's output, another's input) -------------------

GENE_COLUMNS = ["replicon", "id", "name", "product", "start", "end", "strand", "type", "pseudo",
                "aliases"]  # fmt: skip


def write_tables(replicons: list[Replicon], workdir: Path, key: str) -> None:
    workdir.mkdir(parents=True, exist_ok=True)
    with open(workdir / f"{key}.replicons.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["id", "name", "topology", "length"])
        for r in replicons:
            w.writerow([r.id, r.name, r.topology, r.length])
    with open(workdir / f"{key}.genes.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(GENE_COLUMNS)
        for r in replicons:
            for g in r.genes:
                w.writerow([r.id, g.id, g.name, g.product, g.start, g.end, g.strand, g.type,
                            int(g.pseudo), ";".join(g.aliases)])  # fmt: skip
    with open(workdir / f"{key}.proteins.faa", "w") as fh:
        for r in replicons:
            for g in r.genes:
                if g.protein:
                    fh.write(f">{g.id}\n{g.protein}\n")


def read_tables(workdir: Path, key: str) -> list[Replicon]:
    reps: dict[str, Replicon] = {}
    with open(workdir / f"{key}.replicons.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            reps[row["id"]] = Replicon(
                row["id"], row["name"], row["topology"], int(row["length"]), []
            )
    with open(workdir / f"{key}.genes.tsv") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            reps[row["replicon"]].genes.append(
                Gene(
                    id=row["id"],
                    name=row["name"],
                    product=row["product"],
                    start=int(row["start"]),
                    end=int(row["end"]),
                    strand=row["strand"],
                    type=row["type"],
                    pseudo=row["pseudo"] == "1",
                    aliases=[a for a in row["aliases"].split(";") if a],
                )  # fmt: skip
            )
    return list(reps.values())
