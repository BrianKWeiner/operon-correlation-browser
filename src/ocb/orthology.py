"""Orthologs by reciprocal best hits, or from a supplied table (plan section 6.2).

Gene A in the reference and gene B in a comparison genome are orthologs when B
is A's best hit and A is B's best hit, among hits passing the E-value, identity
and coverage thresholds. Each reference gene gets at most one ortholog per
comparison genome. Paralogs and gene families are a known limitation of
reciprocal best hits; this module does not try to resolve them.

DIAMOND is the default search tool: a single binary, installable with
``conda install -c bioconda diamond`` or ``apt install diamond-aligner``, and
fast enough to run a whole proteome against another in seconds to minutes.
"""

from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
from dataclasses import asdict, dataclass
from pathlib import Path

INSTALL_HINT = (
    "Install DIAMOND with `conda install -c bioconda diamond` or `apt install diamond-aligner`, "
    "or set orthology.executable in the configuration to its path."
)


class OrthologyError(RuntimeError):
    pass


@dataclass
class Thresholds:
    evalue: float = 1e-5
    min_identity: float = 25.0  # percent
    min_coverage: float = 50.0  # percent of both query and subject lengths
    sensitivity: str = "sensitive"  # DIAMOND mode: fast, sensitive, more-sensitive, ...


@dataclass
class Hit:
    query: str
    subject: str
    identity: float
    length: int
    qlen: int
    slen: int
    evalue: float
    bitscore: float


def find_diamond(executable: str | None = None) -> str:
    exe = executable or shutil.which("diamond")
    if not exe or not Path(exe).exists():
        raise OrthologyError(f"DIAMOND not found. {INSTALL_HINT}")
    return exe


def diamond_version(exe: str) -> str:
    out = subprocess.run([exe, "version"], capture_output=True, text=True, check=True)
    return out.stdout.strip()


FIELDS = ["qseqid", "sseqid", "pident", "length", "qlen", "slen", "evalue", "bitscore"]


def run_diamond(exe: str, query: Path, target: Path, out: Path, th: Thresholds) -> None:
    db = out.with_suffix(".dmnd")
    subprocess.run([exe, "makedb", "--in", str(target), "-d", str(db), "--quiet"], check=True)
    cmd = [exe, "blastp", "-q", str(query), "-d", str(db), "-o", str(out), "--quiet",
           "--evalue", str(th.evalue), "--max-target-seqs", "5",
           "--threads", str(os.cpu_count() or 1), "--outfmt", "6", *FIELDS]  # fmt: skip
    if th.sensitivity and th.sensitivity != "fast":
        cmd.append(f"--{th.sensitivity}")
    subprocess.run(cmd, check=True)


def read_hits(path: Path) -> list[Hit]:
    hits = []
    with open(path) as fh:
        for line in fh:
            q, s, pid, ln, ql, sl, ev, bs = line.rstrip("\n").split("\t")
            hits.append(Hit(q, s, float(pid), int(ln), int(ql), int(sl), float(ev), float(bs)))
    return hits


def best_hits(hits: list[Hit], th: Thresholds) -> dict[str, str]:
    """Best passing hit per query (highest bit score; ties broken by subject id)."""
    best: dict[str, Hit] = {}
    for h in hits:
        if h.evalue > th.evalue or h.identity < th.min_identity:
            continue
        if 100 * h.length / h.qlen < th.min_coverage or 100 * h.length / h.slen < th.min_coverage:
            continue
        cur = best.get(h.query)
        if cur is None or (h.bitscore, cur.subject) > (cur.bitscore, h.subject):
            best[h.query] = h
    return {q: h.subject for q, h in best.items()}


def reciprocal_best_hits(a_to_b: dict[str, str], b_to_a: dict[str, str]) -> dict[str, str]:
    return {a: b for a, b in a_to_b.items() if b_to_a.get(b) == a}


def compute(ref_faa: Path, comparisons: list[tuple[str, Path]], workdir: Path, th: Thresholds,
            executable: str | None = None, log=print) -> dict[str, dict[str, str]]:  # fmt: skip
    exe = find_diamond(executable)
    tmp = workdir / "orthology"
    tmp.mkdir(parents=True, exist_ok=True)
    result = {}
    for key, faa in comparisons:
        fwd, rev = tmp / f"ref_vs_{key}.tsv", tmp / f"{key}_vs_ref.tsv"
        run_diamond(exe, ref_faa, faa, fwd, th)
        run_diamond(exe, faa, ref_faa, rev, th)
        rbh = reciprocal_best_hits(best_hits(read_hits(fwd), th), best_hits(read_hits(rev), th))
        result[key] = rbh
        log(f"[orthology] {key}: {len(rbh)} reciprocal best hits")
    (workdir / "orthology_params.json").write_text(
        json.dumps({"tool": diamond_version(exe), **asdict(th)}, indent=2) + "\n"
    )
    return result


def write_table(path: Path, ref_ids: list[str], orth: dict[str, dict[str, str]], ref_key: str):
    keys = list(orth)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow([ref_key, *keys])
        for rid in ref_ids:
            w.writerow([rid, *(orth[k].get(rid, "") for k in keys)])


def read_table(path: Path, ref_ids: set[str], cmp_ids: dict[str, set[str]], log=print):
    """Load a supplied ortholog table; report identifiers that match no gene."""
    out: dict[str, dict[str, str]] = {k: {} for k in cmp_ids}
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        missing_cols = [k for k in cmp_ids if k not in header[1:]]
        if missing_cols:
            raise OrthologyError(
                f"{path}: no column for comparison genome(s) {missing_cols}; "
                f"columns are {header[1:]}"
            )
        cols = {k: header.index(k) for k in cmp_ids}
        bad_ref, bad_cmp = 0, {k: 0 for k in cmp_ids}
        for row in reader:
            if not row or not row[0]:
                continue
            if row[0] not in ref_ids:
                bad_ref += 1
                continue
            for k, i in cols.items():
                v = row[i].strip() if i < len(row) else ""
                if not v:
                    continue
                if v in cmp_ids[k]:
                    out[k][row[0]] = v
                else:
                    bad_cmp[k] += 1
    if bad_ref:
        log(f"[orthology] warning: {bad_ref} rows of {path.name} name no reference gene")
    for k, n in bad_cmp.items():
        if n:
            log(f"[orthology] warning: {n} {k} identifiers in {path.name} match no gene")
    return out
