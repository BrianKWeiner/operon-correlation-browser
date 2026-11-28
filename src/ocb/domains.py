"""Protein domain (Pfam) and functional category (COG) annotation.

The viewer shows, for a gene and its orthologs, each protein's domain architecture
and COG category, so that a hypothetical protein in the reference can borrow clues
from better-annotated orthologs.

Pfam: ``hmmsearch`` of Pfam-A against each proteome with pyhmmer, using Pfam's
curated gathering thresholds (GA) for inclusion. Overlapping hits from families
of the same clan within one protein are resolved as Pfam does: the hit with the
lower E-value is kept. Domain coordinates are envelope coordinates (1-based,
inclusive), the ones Pfam uses to draw domain graphics. E-values are computed with
Z = domZ = number of Pfam models, i.e. against the whole Pfam library per protein
(the ``hmmscan``/``pfam_scan`` convention), so they do not depend on proteome size or
on how proteomes are batched. Inclusion depends on bit scores only.

COG: ``rpsblast`` of each proteome against NCBI CDD's COG PSSMs, best hit per
protein by bit score among hits with E-value at most 1e-5. COG names and category
letters come from the COG definition tables (several releases may be given; the
first one listing a COG wins), with the CDD model title as a last resort.

Install: ``pip install "operon-correlation-browser[annotate]"`` for pyhmmer;
``conda install -c bioconda blast`` for rpsblast (or pass its path).

Command line, for a configured example::

    python -m ocb.domains examples/tuberculosis/config.yaml [--cpus N] [--skip-pfam] [--skip-cog]

or, as part of a build, the ``annotate`` stage (``annotation:`` section in the config).

downloads the databases to ``<config dir>/data/annotation/`` (with PROVENANCE.tsv)
and writes ``<work_dir>/{key}.pfam.tsv``, ``{key}.cog.tsv`` and ``cog_categories.tsv``.
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request
from collections.abc import Iterable, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

PFAM_COLUMNS = [
    "gene", "length", "pfam_acc", "pfam_name", "description", "clan", "start", "end",
    "hmm_start", "hmm_end", "hmm_length", "score", "evalue",
]  # fmt: skip
COG_COLUMNS = ["gene", "cog", "categories", "cog_name", "evalue", "score"]
COG_EVALUE = 1e-5

PFAM_FTP = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/"
CDD_FTP = "https://ftp.ncbi.nih.gov/pub/mmdb/cdd/"
COG_FTP = "https://ftp.ncbi.nih.gov/pub/COG/"

# (local name, URL, how the release is identified)
DOWNLOADS = [
    ("Pfam-A.hmm.gz", PFAM_FTP + "Pfam-A.hmm.gz", "pfam"),
    ("Pfam-A.clans.tsv.gz", PFAM_FTP + "Pfam-A.clans.tsv.gz", "pfam"),
    ("relnotes.txt", PFAM_FTP + "relnotes.txt", "pfam"),
    ("Cog_LE.tar.gz", CDD_FTP + "little_endian/Cog_LE.tar.gz", "cdd"),
    ("cdd.info", CDD_FTP + "cdd.info", "cdd"),
    ("cog-24.def.tab", COG_FTP + "COG2024/data/cog-24.def.tab", "COG2024"),
    ("cog-24.fun.tab", COG_FTP + "COG2024/data/cog-24.fun.tab", "COG2024"),
    ("cog-20.def.tab", COG_FTP + "COG2020/data/cog-20.def.tab", "COG2020"),
    ("fun-20.tab", COG_FTP + "COG2020/data/fun-20.tab", "COG2020"),
]

RPSBLAST_HINT = (
    "Install BLAST+ with `conda install -c bioconda blast` (provides rpsblast), "
    "or pass the rpsblast executable path."
)


class AnnotationError(RuntimeError):
    pass


# ---------------------------------------------------------------- FASTA


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    """(id, sequence) pairs; the id is the first word of the header."""
    out: list[tuple[str, str]] = []
    name, chunks = None, []
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(chunks)))
                name, chunks = line[1:].split()[0], []
            elif line:
                chunks.append(line)
    if name is not None:
        out.append((name, "".join(chunks)))
    return out


# ---------------------------------------------------------------- Pfam


@dataclass
class Domain:
    gene: str
    length: int
    pfam_acc: str
    pfam_name: str
    description: str
    clan: str  # "" when the family belongs to no clan
    start: int
    end: int
    hmm_start: int
    hmm_end: int
    hmm_length: int
    score: float
    evalue: float

    def row(self) -> list[str]:
        return [
            self.gene, str(self.length), self.pfam_acc, self.pfam_name, self.description,
            self.clan, str(self.start), str(self.end), str(self.hmm_start), str(self.hmm_end),
            str(self.hmm_length), f"{self.score:.1f}", f"{self.evalue:.2e}",
        ]  # fmt: skip


def _text(value) -> str:
    if value is None:
        return ""
    return value.decode() if isinstance(value, bytes) else str(value)


def strip_version(acc: str) -> str:
    return acc.split(".")[0]


def read_clans(path: str | Path | None) -> dict[str, str]:
    """Pfam accession (unversioned) -> clan accession, from Pfam-A.clans.tsv(.gz)."""
    if path is None:
        return {}
    opener = gzip.open if str(path).endswith(".gz") else open
    clans = {}
    with opener(path, "rt") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[1]:
                clans[strip_version(parts[0])] = parts[1]
    return clans


def resolve_clan_overlaps(domains: Iterable[Domain]) -> list[Domain]:
    """Within each protein, drop a hit that overlaps a better hit from the same clan.

    "Better" is lower E-value, then higher bit score. Hits from families with no
    clan, and overlapping hits from different clans, are all kept (Pfam does the
    same; Pfam's short list of allowed nestings within a clan is not applied).
    Returns domains ordered by gene (first appearance) then start.
    """
    by_gene: dict[str, list[Domain]] = {}
    for d in domains:
        by_gene.setdefault(d.gene, []).append(d)
    out: list[Domain] = []
    for hits in by_gene.values():
        kept: list[Domain] = []
        for d in sorted(hits, key=lambda d: (d.evalue, -d.score, d.start)):
            if d.clan and any(
                k.clan == d.clan and d.start <= k.end and k.start <= d.end for k in kept
            ):
                continue
            kept.append(d)
        out.extend(sorted(kept, key=lambda d: (d.start, d.end)))
    return out


def _open_hmms(hmm_path: str | Path):
    from pyhmmer.plan7 import HMMFile

    if str(hmm_path).endswith(".gz"):
        return HMMFile(gzip.open(hmm_path, "rb"))
    return HMMFile(hmm_path)


def load_hmms(hmm_path: str | Path) -> list:
    with _open_hmms(hmm_path) as fh:
        return list(fh)


def search_pfam(
    proteomes: Mapping[str, Sequence[tuple[str, str]]],
    hmms: list,
    clans: Mapping[str, str],
    cpus: int = 0,
) -> dict[str, list[Domain]]:
    """hmmsearch every HMM against all proteomes in one pass; domains per proteome key.

    Uses gathering thresholds, so every HMM must carry GA lines (Pfam's do).
    """
    import pyhmmer
    from pyhmmer.easel import Alphabet, DigitalSequenceBlock, TextSequence

    alphabet = Alphabet.amino()
    index: list[tuple[str, str, int]] = []  # sequence number -> (key, gene, length)
    seqs = []
    for key, records in proteomes.items():
        for gene, seq in records:
            seq = seq.rstrip("*").upper()
            text = TextSequence(name=str(len(index)).encode(), sequence=seq)
            seqs.append(text.digitize(alphabet))
            index.append((key, gene, len(seq)))
    block = DigitalSequenceBlock(alphabet, seqs)
    z = float(len(hmms))
    raw: dict[str, list[Domain]] = {key: [] for key in proteomes}
    for top in pyhmmer.hmmer.hmmsearch(
        hmms, block, cpus=cpus, bit_cutoffs="gathering", Z=z, domZ=z
    ):
        hmm = top.query
        acc = strip_version(_text(hmm.accession))
        name, desc = _text(hmm.name), _text(hmm.description)
        for hit in top:
            if not hit.included:
                continue
            key, gene, length = index[int(_text(hit.name))]
            for dom in hit.domains:
                if not dom.included:
                    continue
                ali = dom.alignment
                raw[key].append(
                    Domain(
                        gene=gene,
                        length=length,
                        pfam_acc=acc,
                        pfam_name=name,
                        description=desc,
                        clan=clans.get(acc, ""),
                        start=dom.env_from,
                        end=dom.env_to,
                        hmm_start=ali.hmm_from,
                        hmm_end=ali.hmm_to,
                        hmm_length=hmm.M,
                        score=dom.score,
                        evalue=dom.i_evalue,
                    )  # fmt: skip
                )
    out = {}
    for key, records in proteomes.items():
        order = {gene: i for i, (gene, _) in enumerate(records)}
        doms = resolve_clan_overlaps(raw[key])
        out[key] = sorted(doms, key=lambda d: (order[d.gene], d.start, d.end))
    return out


def write_pfam(domains: Iterable[Domain], out_tsv: str | Path) -> None:
    tmp = Path(str(out_tsv) + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(PFAM_COLUMNS)
        for d in domains:
            w.writerow(d.row())
    tmp.replace(out_tsv)


def run_pfam_many(
    faas: Mapping[str, str | Path],
    hmm_path: str | Path,
    out_tsvs: Mapping[str, str | Path],
    cpus: int = 0,
    clans_tsv: str | Path | None = None,
) -> dict[str, int]:
    """Annotate several proteomes in one hmmsearch pass (the HMMs are parsed once).

    Returns the number of domains written per key.
    """
    proteomes = {key: read_fasta(path) for key, path in faas.items()}
    hmms = load_hmms(hmm_path)
    result = search_pfam(proteomes, hmms, read_clans(clans_tsv), cpus=cpus)
    for key, doms in result.items():
        write_pfam(doms, out_tsvs[key])
    return {key: len(doms) for key, doms in result.items()}


def run_pfam(
    faa: str | Path,
    hmm_path: str | Path,
    out_tsv: str | Path,
    cpus: int = 0,
    clans_tsv: str | Path | None = None,
) -> int:
    """Pfam domains of one proteome; returns the number of domains written."""
    return run_pfam_many({"_": faa}, hmm_path, {"_": out_tsv}, cpus, clans_tsv)["_"]


# ---------------------------------------------------------------- COG


@dataclass
class CogDef:
    categories: str
    name: str


def read_cog_defs(paths: str | Path | Sequence[str | Path]) -> dict[str, CogDef]:
    """COG id -> categories and name; with several files, the first listing a COG wins."""
    if isinstance(paths, (str, Path)):
        paths = [paths]
    defs: dict[str, CogDef] = {}
    for path in paths:
        # cog-20.def.tab is not UTF-8 (a few names carry Windows-1252 characters)
        with open(path, encoding="cp1252", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3 and parts[0].startswith("COG") and parts[0] not in defs:
                    defs[parts[0]] = CogDef(categories=parts[1].strip(), name=parts[2].strip())
    return defs


def read_cog_categories(paths: str | Path | Sequence[str | Path]) -> dict[str, str]:
    """Category letter -> description, from fun-20.tab or cog-24.fun.tab (first file wins).

    fun-20.tab rows are ``letter, color, description``; cog-24.fun.tab adds a group
    column and group header rows (``1  INFORMATION STORAGE ...``), which are skipped.
    """
    if isinstance(paths, (str, Path)):
        paths = [paths]
    cats: dict[str, str] = {}
    for path in paths:
        with open(path, encoding="cp1252", errors="replace") as fh:
            for line in fh:
                parts = [p.strip() for p in line.rstrip("\n").split("\t")]
                if len(parts) >= 2 and re.fullmatch(r"[A-Z]", parts[0]):
                    cats.setdefault(parts[0], parts[-1])
    return dict(sorted(cats.items()))


_TITLE = re.compile(r"^(COG\d{4}),\s*(?:[^,]*,\s*)?(.*?)\s*\[(.*?)\]\.")


def parse_cdd_title(title: str, categories: Mapping[str, str]) -> tuple[str, CogDef | None]:
    """COG id and a fallback definition from a CDD title.

    "COG0001, HemL, Glutamate-1-semialdehyde aminotransferase [Coenzyme transport and
    metabolism].  ..." -> ("COG0001", CogDef("H", "Glutamate-1-semialdehyde ...")).
    """
    cog = title.split(",")[0].strip()
    m = _TITLE.match(title)
    if not m:
        return cog, None
    by_desc = {d.lower(): letter for letter, d in categories.items()}
    bracket = m.group(3).lower()
    letters = "".join(
        letter for desc, letter in sorted(by_desc.items(), key=lambda x: bracket.find(x[0]))
        if desc in bracket
    )  # fmt: skip
    return cog, CogDef(categories=letters, name=m.group(2))


def find_rpsblast(executable: str | None = None) -> str:
    exe = executable or shutil.which("rpsblast")
    if not exe:
        conda = Path.home() / "miniconda3/envs/ocb-tools/bin/rpsblast"
        if conda.exists():
            exe = str(conda)
    if not exe or not Path(exe).exists() and not shutil.which(exe):
        raise AnnotationError(f"rpsblast not found. {RPSBLAST_HINT}")
    return exe


@dataclass
class CogHit:
    gene: str
    cog: str
    title: str
    evalue: float
    score: float


def parse_rpsblast(lines: Iterable[str], names: Sequence[str], max_evalue: float) -> list[CogHit]:
    """Best hit per query (highest bit score, then lowest E-value) from rpsblast outfmt 6.

    Lines are ``qseqid stitle evalue bitscore``; qseqid is "q<number>" indexing ``names``.
    """
    best: dict[int, CogHit] = {}
    for line in lines:
        if not line.strip():
            continue
        qid, title, evalue, score = line.rstrip("\n").split("\t")[:4]
        ev, sc = float(evalue), float(score)
        if ev > max_evalue:
            continue
        i = int(qid[1:])
        cur = best.get(i)
        if cur is None or (sc, -ev) > (cur.score, -cur.evalue):
            best[i] = CogHit(names[i], title.split(",")[0].strip(), title, ev, sc)
    return [best[i] for i in sorted(best)]


def search_cog(
    records: Sequence[tuple[str, str]],
    cdd_db: str | Path,
    cpus: int = 1,
    max_evalue: float = COG_EVALUE,
    rpsblast: str | None = None,
) -> list[CogHit]:
    """rpsblast the proteins in ``cpus`` single-threaded chunks; best COG per protein."""
    exe = find_rpsblast(rpsblast)
    names = [gene for gene, _ in records]
    n = max(1, min(cpus or os.cpu_count() or 1, len(records)))
    fields = "6 qseqid stitle evalue bitscore"
    with tempfile.TemporaryDirectory(prefix="ocb_cog_") as tmp:
        jobs = []
        for c in range(n):
            q = Path(tmp) / f"chunk{c}.faa"
            with open(q, "w") as fh:
                for i in range(c, len(records), n):
                    fh.write(f">q{i}\n{records[i][1].rstrip('*')}\n")
            jobs.append((q, Path(tmp) / f"chunk{c}.tsv"))

        def run(job):
            q, out = job
            cmd = [exe, "-query", str(q), "-db", str(cdd_db), "-evalue", str(max_evalue),
                   "-outfmt", fields, "-max_target_seqs", "10", "-num_threads", "1",
                   "-out", str(out)]  # fmt: skip
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode != 0:
                raise AnnotationError(f"rpsblast failed on {q.name}: {proc.stderr.strip()}")
            return out

        with ThreadPoolExecutor(max_workers=n) as pool:
            outs = list(pool.map(run, jobs))
        lines: list[str] = []
        for out in outs:
            lines.extend(out.read_text().splitlines())
    return parse_rpsblast(lines, names, max_evalue)


def cog_rows(
    hits: Iterable[CogHit], defs: Mapping[str, CogDef], categories: Mapping[str, str]
) -> list[list[str]]:
    rows = []
    for h in hits:
        d = defs.get(h.cog)
        if d is None:
            d = parse_cdd_title(h.title, categories)[1] or CogDef("", "")
        rows.append([h.gene, h.cog, d.categories, d.name, f"{h.evalue:.2e}", f"{h.score:.1f}"])
    return rows


def write_tsv(rows: Iterable[Sequence[str]], header: Sequence[str], out_tsv: str | Path) -> None:
    tmp = Path(str(out_tsv) + ".tmp")
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    tmp.replace(out_tsv)


def run_cog(
    faa: str | Path,
    cdd_db: str | Path,
    defs: str | Path | Sequence[str | Path],
    out_tsv: str | Path,
    cpus: int = 1,
    fun: str | Path | Sequence[str | Path] | None = None,
    max_evalue: float = COG_EVALUE,
    rpsblast: str | None = None,
) -> int:
    """Best COG per protein of one proteome; returns the number of proteins with a COG.

    ``cdd_db`` is the BLAST database prefix of the extracted Cog_LE.tar.gz (``.../Cog``).
    ``defs`` are COG definition tables, ``fun`` the category tables (used only to
    decode CDD titles of COGs missing from ``defs``).
    """
    categories = read_cog_categories(fun) if fun else {}
    hits = search_cog(read_fasta(faa), cdd_db, cpus, max_evalue, rpsblast)
    write_tsv(cog_rows(hits, read_cog_defs(defs), categories), COG_COLUMNS, out_tsv)
    return len(hits)


def write_cog_categories(fun: str | Path | Sequence[str | Path], out_tsv: str | Path) -> None:
    cats = read_cog_categories(fun)
    write_tsv(cats.items(), ["letter", "description"], out_tsv)


# ---------------------------------------------------------------- downloads


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url: str, dest: Path, parts: int = 8) -> None:
    """Download with parallel HTTP range requests when the server supports them.

    The EBI FTP serves a single stream at a few hundred KB/s; Pfam-A.hmm.gz is ~650 MB.
    """
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=60) as resp:
        size = int(resp.headers.get("Content-Length") or 0)
        ranged = resp.headers.get("Accept-Ranges") == "bytes"
    tmp = dest.with_name(dest.name + ".part")
    if not ranged or size < (16 << 20):
        with urllib.request.urlopen(url, timeout=300) as resp, open(tmp, "wb") as fh:
            shutil.copyfileobj(resp, fh, 1 << 20)
    else:
        step = -(-size // parts)

        def fetch(i: int) -> bytes:
            lo, hi = i * step, min(size, (i + 1) * step) - 1
            r = urllib.request.Request(url, headers={"Range": f"bytes={lo}-{hi}"})
            with urllib.request.urlopen(r, timeout=600) as resp:
                data = resp.read()
            if len(data) != hi - lo + 1:
                raise AnnotationError(f"{url}: short range read")
            return data

        with ThreadPoolExecutor(max_workers=parts) as pool, open(tmp, "wb") as fh:
            for data in pool.map(fetch, range(parts)):
                fh.write(data)
    if size and tmp.stat().st_size != size:
        raise AnnotationError(f"{url}: expected {size} bytes, got {tmp.stat().st_size}")
    tmp.replace(dest)


def _releases(data: Path) -> dict[str, str]:
    rel = {"COG2020": "COG 2020", "COG2024": "COG 2024"}
    notes = data / "relnotes.txt"
    if notes.exists():
        m = re.search(r"RELEASE\s+(\S+)", notes.read_text(errors="replace"))
        rel["pfam"] = f"Pfam {m.group(1)}" if m else "Pfam (unknown release)"
    info = data / "cdd.info"
    if info.exists():
        m = re.search(r"cdd version\s+(\S+)", info.read_text(errors="replace"))
        cog = re.search(r"models from COG\s+(\S+)", info.read_text(errors="replace"))
        rel["cdd"] = f"CDD {m.group(1) if m else '?'} (COG {cog.group(1) if cog else '?'})"
    return rel


def fetch_databases(data: Path, log=print) -> dict[str, Path]:
    """Download missing files, extract the CDD COG database, write PROVENANCE.tsv."""
    data.mkdir(parents=True, exist_ok=True)
    prov_path = data / "PROVENANCE.tsv"
    prov: dict[str, list[str]] = {}
    if prov_path.exists():
        with open(prov_path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                prov[row["file"]] = [row["url"], row["date"], row["release"], row["sha256"]]
    for name, url, _ in DOWNLOADS:
        dest = data / name
        if not dest.exists():
            log(f"downloading {url}")
            t0 = time.time()
            download(url, dest)
            log(f"  {dest.stat().st_size / 1e6:.1f} MB in {time.time() - t0:.0f} s")
            prov.pop(name, None)
    releases = _releases(data)
    for name, url, rel_key in DOWNLOADS:
        if name not in prov:
            dest = data / name
            date = _dt.date.fromtimestamp(dest.stat().st_mtime).isoformat()
            prov[name] = [url, date, releases.get(rel_key, ""), sha256_file(dest)]
    with open(prov_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["file", "url", "date", "release", "sha256"])
        for name, _, _ in DOWNLOADS:
            w.writerow([name, *prov[name]])
    cog_dir = data / "cdd_cog"
    if not (cog_dir / "Cog.pal").exists():
        cog_dir.mkdir(exist_ok=True)
        with tarfile.open(data / "Cog_LE.tar.gz") as tar:
            tar.extractall(cog_dir, filter="data")
    return {
        "hmm": data / "Pfam-A.hmm.gz",
        "clans": data / "Pfam-A.clans.tsv.gz",
        "cdd_db": cog_dir / "Cog",
        "defs": [data / "cog-24.def.tab", data / "cog-20.def.tab"],
        "fun": [data / "cog-24.fun.tab", data / "fun-20.tab"],
    }


# ---------------------------------------------------------------- pipeline entry


def annotate(
    cfg,
    pfam: bool = True,
    cog: bool = True,
    cpus: int | None = None,
    data_dir: str | Path | None = None,
    cog_evalue: float = COG_EVALUE,
    rpsblast: str | None = None,
    force: bool = False,
    log=print,
) -> None:
    """Pfam and COG annotation of every genome in a configuration (the annotate stage).

    A genome is re-annotated only when its output is missing or older than its protein
    FASTA (or ``force``). Databases are downloaded once to ``data_dir`` (default
    ``<config dir>/data/annotation``) with provenance and checksums.
    """
    cpus = cpus or max(1, (os.cpu_count() or 2) - 2)
    keys = [cfg.reference.key] + [c.key for c in cfg.comparisons]
    work = cfg.work_dir
    faas = {k: work / f"{k}.proteins.faa" for k in keys}
    missing = [str(p) for p in faas.values() if not p.exists()]
    if missing:
        raise AnnotationError(f"missing protein FASTA (run the ingest stage first): {missing}")

    def stale(out: Path, k: str) -> bool:
        return force or not out.exists() or out.stat().st_mtime < faas[k].stat().st_mtime

    todo_pfam = [k for k in keys if pfam and stale(work / f"{k}.pfam.tsv", k)]
    todo_cog = [k for k in keys if cog and stale(work / f"{k}.cog.tsv", k)]
    if not todo_pfam and not todo_cog:
        log("[annotate] up to date (Pfam and COG outputs newer than the protein files)")
        return
    data = Path(data_dir) if data_dir else cfg.path.resolve().parent / "data" / "annotation"
    db = fetch_databases(data, log=lambda m: log(f"[annotate] {m}"))
    if todo_pfam:
        try:
            import pyhmmer  # noqa: F401
        except ImportError as exc:
            raise AnnotationError(
                'Pfam annotation needs pyhmmer: pip install "operon-correlation-browser[annotate]"'
            ) from exc
        t0 = time.time()
        counts = run_pfam_many(
            {k: faas[k] for k in todo_pfam},
            db["hmm"],
            {k: work / f"{k}.pfam.tsv" for k in todo_pfam},
            cpus,
            db["clans"],
        )
        log(f"[annotate] Pfam: {counts} domains in {time.time() - t0:.0f} s")
    if todo_cog:
        write_cog_categories(db["fun"], work / "cog_categories.tsv")
        for k in todo_cog:
            t0 = time.time()
            n = run_cog(faas[k], db["cdd_db"], db["defs"], work / f"{k}.cog.tsv", cpus,
                        db["fun"], cog_evalue, rpsblast)  # fmt: skip
            log(f"[annotate] COG {k}: {n} proteins in {time.time() - t0:.0f} s")


# ---------------------------------------------------------------- command line


def main(argv: Sequence[str] | None = None) -> int:
    from .config import load_config

    ap = argparse.ArgumentParser(description="Annotate proteomes with Pfam domains and COGs.")
    ap.add_argument("config", help="configuration YAML (or the directory holding config.yaml)")
    ap.add_argument("--cpus", type=int, default=None)
    ap.add_argument("--skip-pfam", action="store_true")
    ap.add_argument("--skip-cog", action="store_true")
    ap.add_argument("--rpsblast", help="path to rpsblast (default: PATH, then ocb-tools env)")
    ap.add_argument("--cog-evalue", type=float, default=COG_EVALUE)
    ap.add_argument("--force", action="store_true", help="re-annotate even if outputs are current")
    args = ap.parse_args(argv)
    cfg_path = Path(args.config)
    if cfg_path.is_dir():
        cfg_path = cfg_path / "config.yaml"
    annotate(load_config(cfg_path), not args.skip_pfam, not args.skip_cog, args.cpus,
             cog_evalue=args.cog_evalue, rpsblast=args.rpsblast, force=args.force)  # fmt: skip
    return 0


if __name__ == "__main__":
    sys.exit(main())
