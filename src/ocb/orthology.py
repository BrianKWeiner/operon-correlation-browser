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
    max_target_seqs: int = 25  # hits kept per protein; room for paralogs in gene families
    synteny_rescue: bool = True  # assign unmatched genes by conserved gene order
    synteny_correct: bool = True  # replace an isolated best hit by a well-placed paralog
    synteny_window: int = 5  # neighbors on each side used as anchors
    synteny_min_anchors: int = 2  # anchors that must sit near a candidate
    synteny_min_score_ratio: float = 0.5  # a correction's bit score vs the hit it replaces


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
           "--evalue", str(th.evalue), "--max-target-seqs", str(th.max_target_seqs),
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


def passes(h: Hit, th: Thresholds) -> bool:
    if h.evalue > th.evalue or h.identity < th.min_identity:
        return False
    return 100 * h.length / h.qlen >= th.min_coverage and 100 * h.length / h.slen >= th.min_coverage


def best_hits(hits: list[Hit], th: Thresholds) -> dict[str, str]:
    """Best passing hit per query (highest bit score; ties broken by subject id)."""
    best: dict[str, Hit] = {}
    for h in hits:
        if not passes(h, th):
            continue
        cur = best.get(h.query)
        if cur is None or (h.bitscore, cur.subject) > (cur.bitscore, h.subject):
            best[h.query] = h
    return {q: h.subject for q, h in best.items()}


def reciprocal_best_hits(a_to_b: dict[str, str], b_to_a: dict[str, str]) -> dict[str, str]:
    return {a: b for a, b in a_to_b.items() if b_to_a.get(b) == a}


@dataclass
class Layout:
    """Gene order of one genome: where each gene sits, for gene-order distances."""

    pos: dict[str, tuple[str, int]]  # gene id -> (replicon, index)
    size: dict[str, tuple[int, bool]]  # replicon -> (gene count, circular)
    order: dict[str, list[str]]  # replicon -> gene ids in order

    @classmethod
    def from_replicons(cls, replicons) -> Layout:
        pos, size, order = {}, {}, {}
        for r in replicons:
            ids = [g.id for g in r.genes]
            order[r.id] = ids
            size[r.id] = (len(ids), r.topology == "circular")
            for i, gid in enumerate(ids):
                pos[gid] = (r.id, i)
        return cls(pos, size, order)

    def distance(self, a: str, b: str) -> float:
        (ra, ia), (rb, ib) = self.pos[a], self.pos[b]
        if ra != rb:
            return float("inf")
        n, circular = self.size[ra]
        d = abs(ia - ib)
        return min(d, n - d) if circular else d

    def neighbors(self, gid: str, w: int) -> list[str]:
        rep, i = self.pos[gid]
        n, circular = self.size[rep]
        out = []
        for d in range(-w, w + 1):
            j = i + d
            if d == 0 or (not circular and not 0 <= j < n) or n <= 2 * w:
                continue
            out.append(self.order[rep][j % n])
        return out


def synteny_assign(
    rbh: dict[str, str], hits_fwd: list[Hit], hits_rev: list[Hit],
    ref: Layout, cmp_: Layout, th: Thresholds,
) -> tuple[dict[str, str], dict[str, str]]:  # fmt: skip
    """Add gene-order evidence to reciprocal best hits.

    Anchors for a reference gene are the reciprocal-best-hit orthologs of its
    neighbors within ``synteny_window`` genes. A candidate (any passing hit, in
    either search direction) is "supported" when at least ``synteny_min_anchors``
    anchors lie within ``synteny_window`` genes of it in the comparison genome.

    - Rescue: a gene with no ortholog takes its best-scoring supported candidate
      that is not already some other gene's ortholog.
    - Correct: a gene whose best hit has no anchor nearby, while it has enough
      anchors, takes a supported unassigned candidate scoring at least
      ``synteny_min_score_ratio`` of the best hit's bit score.

    Anchors are always the original reciprocal best hits, so the result does not
    depend on the order genes are processed in. Returns (orthologs, method per gene).
    """
    cand: dict[str, dict[str, float]] = {}
    for h in hits_fwd:
        if passes(h, th) and h.subject in cmp_.pos:
            c = cand.setdefault(h.query, {})
            c[h.subject] = max(c.get(h.subject, 0.0), h.bitscore)
    for h in hits_rev:
        if passes(h, th) and h.subject in ref.pos:
            c = cand.setdefault(h.subject, {})
            c[h.query] = max(c.get(h.query, 0.0), h.bitscore)

    orth = dict(rbh)
    method = {a: "rbh" for a in rbh}
    taken = set(rbh.values())
    w, need = th.synteny_window, th.synteny_min_anchors

    for a in ref.pos:
        anchors = [rbh[n] for n in ref.neighbors(a, w) if n in rbh and n != a]
        if len(anchors) < need:
            continue

        def support(b, anchors=anchors):
            return sum(cmp_.distance(x, b) <= w for x in anchors)

        options = sorted(
            ((bits, b) for b, bits in cand.get(a, {}).items() if b not in taken),
            key=lambda t: (-t[0], t[1]),
        )
        if a not in orth:
            if not th.synteny_rescue:
                continue
            pick = next((b for _, b in options if support(b) >= need), None)
            if pick:
                orth[a], method[a] = pick, "synteny_rescue"
                taken.add(pick)
        elif th.synteny_correct and method[a] == "rbh" and support(orth[a]) == 0:
            best = cand.get(a, {}).get(orth[a], 0.0)
            pick = next((b for bits, b in options
                         if support(b) >= need and bits >= th.synteny_min_score_ratio * best),
                        None)  # fmt: skip
            if pick:
                taken.discard(orth[a])
                orth[a], method[a] = pick, "synteny_correct"
                taken.add(pick)
    return orth, method


def compute(
    ref_faa: Path, comparisons: list[tuple[str, Path]], workdir: Path, th: Thresholds,
    executable: str | None = None, log=print,
    ref_layout: Layout | None = None, layouts: dict[str, Layout] | None = None,
) -> tuple[dict[str, dict[str, str]], dict[str, dict[str, str]]]:  # fmt: skip
    """Orthologs and the method behind each, per comparison genome."""
    exe = find_diamond(executable)
    tmp = workdir / "orthology"
    tmp.mkdir(parents=True, exist_ok=True)
    result, methods = {}, {}
    for key, faa in comparisons:
        fwd, rev = tmp / f"ref_vs_{key}.tsv", tmp / f"{key}_vs_ref.tsv"
        run_diamond(exe, ref_faa, faa, fwd, th)
        run_diamond(exe, faa, ref_faa, rev, th)
        hf, hr = read_hits(fwd), read_hits(rev)
        rbh = reciprocal_best_hits(best_hits(hf, th), best_hits(hr, th))
        if ref_layout and layouts and (th.synteny_rescue or th.synteny_correct):
            orth, meth = synteny_assign(rbh, hf, hr, ref_layout, layouts[key], th)
        else:
            orth, meth = rbh, {a: "rbh" for a in rbh}
        result[key], methods[key] = orth, meth
        n_res = sum(m == "synteny_rescue" for m in meth.values())
        n_cor = sum(m == "synteny_correct" for m in meth.values())
        log(f"[orthology] {key}: {len(rbh)} reciprocal best hits; gene order rescued {n_res}, "
            f"corrected {n_cor}")  # fmt: skip
    (workdir / "orthology_params.json").write_text(
        json.dumps({"tool": diamond_version(exe), **asdict(th)}, indent=2) + "\n"
    )
    return result, methods


def write_methods(path: Path, methods: dict[str, dict[str, str]], orth) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["reference_gene", "genome", "ortholog", "method"])
        for key, meth in methods.items():
            for a, m in sorted(meth.items()):
                w.writerow([a, key, orth[key][a], m])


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
