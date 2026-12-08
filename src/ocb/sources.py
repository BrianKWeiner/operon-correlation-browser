"""Shared helpers for the per-example data fetchers.

The tuberculosis example grew its own copies of all of this. Lifting it here keeps the
three examples from drifting apart and makes a fourth organism cheap, which is the point
of the tool: the browser is organism-general, so the conversion scaffolding should be too.

What belongs here: downloading with provenance, mapping source identifiers onto the
reference gene table, and writing the two track formats the build stage reads. What does
not: anything that knows about a particular paper or database. Each example keeps its own
parsers, because every supplement is irregular in its own way.

Downloaded files are only ever parsed, never executed. Run the fetchers with ``python -I``.
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import re
import sys
import time
import urllib.error
import urllib.request
from collections import Counter
from collections.abc import Callable, Iterable, Sequence
from pathlib import Path

UA = "Mozilla/5.0 (compatible; ocb-fetch/1.0)"
PROVENANCE_COLS = ["key", "file", "url", "accessed", "sha256", "bytes", "note"]
OPERON_COLS = ["gene", "operon", "condition"]
SITE_COLS = ["replicon", "position", "strand", "type", "class", "condition", "score"]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get(url: str, tries: int = 5, timeout: int = 300) -> bytes:
    """GET with exponential backoff. Servers answer 429 when a rate limit is hit."""
    for attempt in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as exc:
            if exc.code not in (429, 500, 502, 503) or attempt == tries - 1:
                raise
            wait = 2.0 * 2**attempt
            print(f"  HTTP {exc.code}; retrying in {wait:.0f}s", file=sys.stderr)
            time.sleep(wait)
    raise RuntimeError("unreachable")


class Provenance:
    """A TSV of what was downloaded, from where, when, and with which checksum.

    A changed checksum is reported, never silently accepted: it means the source edited
    the file after we recorded a count derived from it.
    """

    def __init__(self, path: Path):
        self.path = path
        self.rows: dict[tuple[str, str], dict] = {}
        if path.exists():
            with open(path, newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    self.rows[(r["key"], Path(r["file"]).name)] = r

    def fetch(self, key: str, name: str, url: str, dest_dir: Path, note: str = "",
              refresh: bool = False) -> Path:  # fmt: skip
        dest_dir.mkdir(parents=True, exist_ok=True)
        dest = dest_dir / name
        prev = self.rows.get((key, name))
        if refresh or not dest.exists():
            data = get(url)
            if data[:15].lower().startswith((b"<!doctype html", b"<html")) and not name.endswith(
                (".html", ".htm")
            ):
                raise RuntimeError(f"{url}: served an HTML page instead of the data file")
            dest.write_bytes(data)
            accessed = dt.date.today().isoformat()
        else:
            accessed = (prev or {}).get("accessed") or dt.date.today().isoformat()
        digest = sha256(dest)
        if prev and prev.get("sha256") and prev["sha256"] != digest:
            print(f"  NOTE {key}/{name}: checksum changed since {prev['accessed']}",
                  file=sys.stderr)  # fmt: skip
        self.rows[(key, name)] = {"key": key, "file": f"raw/{key}/{name}", "url": url,
                                  "accessed": accessed, "sha256": digest,
                                  "bytes": dest.stat().st_size, "note": note}  # fmt: skip
        return dest

    def write(self) -> None:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with open(self.path, "w", newline="") as fh:
            w = csv.DictWriter(fh, PROVENANCE_COLS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for k in sorted(self.rows):
                w.writerow({c: self.rows[k].get(c, "") for c in PROVENANCE_COLS})


class GeneMap:
    """Map identifiers as a source writes them onto the reference gene table's ids.

    Tried in order: exact, case-insensitive, caller-supplied spelling variants, then the
    alias column from the ingest stage. The alias path is what makes RefSeq re-tagging
    survivable: B. subtilis genes carry ``BSU_00010`` as an alias of ``BSU00010``, so a
    source using either spelling resolves without a per-example rewrite rule.

    ``variants`` returns alternative spellings to try for one lower-cased id, and exists
    for genuinely organism-specific renamings. The tuberculosis example uses it for the
    trailing ``c`` that TubercuList put on minus-strand inserted genes.
    """

    def __init__(self, path: Path, variants: Callable[[str], Iterable[str]] | None = None):
        self.ids: set[str] = set()
        self.order: dict[str, int] = {}
        self.lower: dict[str, str] = {}
        self.alias: dict[str, str] = {}
        self.variants = variants
        self.how: Counter[str] = Counter()
        with open(path, newline="") as fh:
            for n, row in enumerate(csv.DictReader(fh, delimiter="\t")):
                gid = row["id"]
                self.ids.add(gid)
                self.order[gid] = n
                self.lower.setdefault(gid.lower(), gid)
                for a in filter(None, (row.get("aliases") or "").split(";")):
                    self.alias.setdefault(a.strip().lower(), gid)

    def __call__(self, raw: str) -> str | None:
        s = str(raw).strip()
        if s in self.ids:
            self.how["exact"] += 1
            return s
        lo = s.lower()
        if lo in self.lower:
            self.how["case"] += 1
            return self.lower[lo]
        for alt in self.variants(lo) if self.variants else ():
            if alt in self.lower:
                self.how["spelling variant"] += 1
                return self.lower[alt]
        if lo in self.alias:
            self.how["alias"] += 1
            return self.alias[lo]
        return None


def write_operon_set(out: Path, key: str, units: Sequence[tuple[str, Sequence[str], str]],
                     gm: GeneMap, bad: Sequence[tuple[str, str]] = ()) -> dict:  # fmt: skip
    """Write ``<key>.tsv`` (gene, operon, condition) and ``<key>.unmapped.tsv``.

    ``units`` is (unit id, member source ids, condition). Members are mapped through ``gm``,
    de-duplicated, and sorted into chromosomal order so the viewer draws one contiguous bar.
    A unit whose members all fail to map is dropped and recorded, never silently skipped.
    """
    out.mkdir(parents=True, exist_ok=True)
    gm.how.clear()
    rows: list[tuple[str, str, str]] = []
    unmapped = list(bad)
    kept, multi, genes = 0, 0, set()
    for uid, members, cond in units:
        ids: list[str] = []
        for m in members:
            g = gm(m)
            if g is None:
                unmapped.append((m, f"{uid}: not in the reference gene table"))
            elif g not in ids:
                ids.append(g)
        if not ids:
            unmapped.append((uid, "whole unit unmapped"))
            continue
        kept += 1
        multi += len(ids) >= 2
        genes.update(ids)
        ids.sort(key=self_order(gm))
        rows += [(g, uid, cond) for g in ids]
    _write_tsv(out / f"{key}.tsv", OPERON_COLS, rows)
    _write_tsv(out / f"{key}.unmapped.tsv", ["source_id", "reason"], unmapped)
    ids_unmapped = sorted({u for u, why in unmapped if "whole unit" not in why})
    return {"key": key, "units": kept, "units_2plus": multi, "genes_covered": len(genes),
            "rows": len(rows), "unmapped_ids": len(ids_unmapped),
            "unmapped_examples": ",".join(ids_unmapped[:8]),
            "mapped_how": ";".join(
                f"{k}={v}" for k, v in gm.how.items() if k != "exact")}  # fmt: skip


def self_order(gm: GeneMap) -> Callable[[str], int]:
    return lambda g: gm.order.get(g, 0)


def write_site_set(out: Path, key: str, rows: Iterable[Sequence]) -> dict:
    """Write ``<key>.tsv`` with the site columns the viewer reads."""
    out.mkdir(parents=True, exist_ok=True)
    rows = list(rows)
    _write_tsv(out / f"{key}.tsv", SITE_COLS, rows)
    kinds = Counter(r[3] for r in rows)
    return {"key": key, "sites": len(rows), **{f"n_{k}": v for k, v in kinds.items()}}


def write_summary(path: Path, stats: Sequence[dict]) -> None:
    if not stats:
        return
    cols: list[str] = []
    for s in stats:
        for c in s:
            if c not in cols:
                cols.append(c)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for s in stats:
            w.writerow({c: s.get(c, "") for c in cols})


def _write_tsv(path: Path, cols: Sequence[str], rows: Iterable[Sequence]) -> None:
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        w.writerows(rows)


def parse_gff_attrs(field: str) -> dict[str, str]:
    """GFF3 column 9 into a dict. Values keep their commas, so ``Parent`` stays joinable."""
    out: dict[str, str] = {}
    for part in field.rstrip(";").split(";"):
        if "=" in part:
            k, _, v = part.partition("=")
            out[k.strip()] = v.strip().strip('"')
    return out


def read_gff(path: Path, want: set[str] | None = None) -> list[dict]:
    """Minimal GFF3 reader: returns one dict per feature line, attributes parsed."""
    feats: list[dict] = []
    opener = open
    if path.suffix == ".gz":
        import gzip

        opener = gzip.open  # type: ignore[assignment]
    with opener(path, "rt") as fh:  # type: ignore[call-arg]
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or (want and f[2] not in want):
                continue
            feats.append({"seqid": f[0], "source": f[1], "type": f[2], "start": int(f[3]),
                          "end": int(f[4]), "score": f[5], "strand": f[6],
                          "attrs": parse_gff_attrs(f[8])})  # fmt: skip
    return feats


_SOURCE_SPLIT = re.compile(r"[,;]\s*")


def based_on(comment: str) -> set[str]:
    """The sources named in a BSGatlas-style ``Based on: A,B,C`` comment.

    The real field runs ``Sigma: A, Resolution: 0, Based on: DBTBS,BsubCyc,Nicolas et al.,
    PubMed: 2846289,2987848``, so the source list has to be cut at ``PubMed`` before it is
    split: otherwise the bare ids after the first one arrive as source names, and a numeric
    "source" is in no clearance list, which would mark every feature restricted for the
    wrong reason.
    """
    m = re.search(r"Based on:\s*(.*)", comment or "", re.S)
    if not m:
        return set()
    listed = re.split(r"\b[Pp]ub[Mm]ed\s*:", m.group(1))[0]
    out = set()
    for part in _SOURCE_SPLIT.split(listed):
        part = part.strip().rstrip(".").strip()
        if part:
            out.add(part)
    return out


class Liftover:
    """Map 1-based positions from a closely related assembly onto the reference.

    Published coordinate tables are often on an older assembly: Cappable-seq is on
    NC_000913.2, which is 1,977 bp shorter than the NC_000913.3 everything else uses. The
    two differ by small indels, so a single global offset is wrong, but the sequence around
    any given base is almost always identical and unique.

    Each position is therefore located by its flanking sequence, 40 nt each side, then the
    left or right flank alone. A running offset keeps the search window near the answer, so
    this stays linear in practice. A position whose flanks are not found exactly once is
    dropped and counted rather than placed approximately: a site in the wrong place is worse
    than a site that is missing, because nothing downstream can tell it is wrong.
    """

    def __init__(self, src: str, ref: str, flank: int = 40, window: int = 5000):
        self.src, self.ref, self.k, self.w = src, ref, flank, window
        self.dropped = 0
        self.shift = 0  # running offset; the assemblies differ by small indels

    def _find(self, sub: str, guess: int) -> int | None:
        lo, hi = max(0, guess - self.w), min(len(self.ref), guess + self.w + len(sub))
        i = self.ref.find(sub, lo, hi)
        if i < 0 or self.ref.find(sub, i + 1, hi) >= 0:
            return None  # absent, or ambiguous: either way, not placeable
        return i

    def __call__(self, pos: int) -> int | None:
        p0, k = pos - 1, self.k
        guess = p0 + self.shift
        for a, b, off in ((p0 - k, p0 + k + 1, k), (p0 - k, p0 + 1, k), (p0, p0 + k + 1, 0)):
            if a < 0 or b > len(self.src):
                continue
            i = self._find(self.src[a:b], guess - off)
            if i is not None:
                new = i + off
                self.shift = new - p0
                return new + 1
        self.dropped += 1
        return None
