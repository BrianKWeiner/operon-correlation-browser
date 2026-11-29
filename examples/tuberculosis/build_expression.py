"""Build an M. tuberculosis H37Rv microarray expression compendium from NCBI GEO.

Usage:  python -I build_expression.py [--refresh-search] [--max-series N]

Inputs are downloaded into ./data/geo/ (git-ignored) and reused on later runs:
  gds_search.json             E-utilities esearch + esummary of candidate series
  platforms/GPLxxx.txt        platform header and table (GEO acc.cgi, form=text)
  series/GSExxx.listing.html  FTP listing of the series' matrix/ directory
  series/GSExxx-*_series_matrix.txt.gz   processed values (GEO series matrix)
  series/GSExxx.gsm_quick.txt GSM headers (one request per series; gives #VALUE)

Outputs in ./data/:
  expression_microarray.tsv.gz       gene x GSM, log scale, blank = missing
  expression_microarray_samples.tsv  one row per GSM seen (used or not, with reason)
  expression_microarray_series.tsv   one row per (GSE, GPL) used or rejected

Processing is deliberately minimal. Values are the submitters' processed VALUEs
from the series matrix. A (series, platform) block that is on a linear scale is
log2-transformed; log10 or natural-log values are rescaled to log2. Placeholder
values (|log2| > 40, e.g. -142) are blanked, and a block whose central 98% spans
more than 18 log2 units is rejected as being on a mis-declared scale. Probes are
mapped to H37Rv Rv locus tags through the platform table (the column is chosen
automatically and rejected if ambiguous); probes that map to no tag or to more
than one are dropped; several probes for one gene are averaged. There is no
normalization or centering, within or across series: the correlation stage does
per-series gene centering using the samples table.

All downloaded files are treated as untrusted data and only parsed as text.
NCBI is queried at most 3 times per second with tool=ocb and no API key.
"""

from __future__ import annotations

import argparse
import gzip
import io
import json
import math
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
GEO = DATA / "geo"
REF_GENES = HERE / "work" / "mtb.genes.tsv"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ACC_CGI = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
SEARCH_TERM = (
    '"Mycobacterium tuberculosis"[Organism] AND '
    '"Expression profiling by array"[DataSet Type] AND gse[Entry Type]'
)

MIN_PLATFORM_GENES = 1000  # a usable platform maps probes to at least this many Rv genes
MIN_SAMPLE_GENES = 1000  # a usable sample has values for at least this many genes
MAX_MAP_DISAGREE = 0.05  # two good mapping columns that disagree more than this: ambiguous
SENTINEL_LOG2 = 40  # |log2 value| beyond this is a placeholder (e.g. -142), not a measurement
MAX_CENTRAL_RANGE = 18  # log2 units spanned by the central 98% of a block; wider = wrong scale

# ---------------------------------------------------------------- downloading

_last_request = 0.0


def fetch(url: str, dest: Path | None = None, *, retries: int = 4) -> bytes:
    """GET a URL politely (<= 3 requests/s); optionally save atomically to dest."""
    global _last_request
    for attempt in range(retries):
        wait = 0.34 - (time.monotonic() - _last_request)
        if wait > 0:
            time.sleep(wait)
        _last_request = time.monotonic()
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "ocb"})
            with urllib.request.urlopen(req, timeout=600) as resp:
                body = resp.read()
            break
        except Exception as exc:  # network hiccups and HTTP 429/5xx
            code = getattr(exc, "code", None)
            if code == 404 or attempt == retries - 1:
                raise
            time.sleep(2 + 3 * attempt)
    if dest is not None:
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_name(dest.name + ".part")
        tmp.write_bytes(body)
        tmp.replace(dest)
    return body


def cached(url: str, dest: Path) -> bytes:
    if dest.exists():
        return dest.read_bytes()
    return fetch(url, dest)


def eutils(endpoint: str, **params) -> bytes:
    params["tool"] = "ocb"
    return fetch(EUTILS + endpoint + "?" + urllib.parse.urlencode(params))


def search_series(refresh: bool) -> dict:
    dest = GEO / "gds_search.json"
    if dest.exists() and not refresh:
        return json.loads(dest.read_text())
    res = json.loads(
        eutils("esearch.fcgi", db="gds", term=SEARCH_TERM, retmax=10000, retmode="json")
    )["esearchresult"]
    ids = res["idlist"]
    summaries = {}
    for i in range(0, len(ids), 200):
        part = json.loads(
            eutils("esummary.fcgi", db="gds", id=",".join(ids[i : i + 200]), retmode="json")
        )["result"]
        for uid in part.get("uids", []):
            summaries[uid] = part[uid]
    out = {
        "term": SEARCH_TERM,
        "date": time.strftime("%Y-%m-%d"),
        "count": res["count"],
        "summaries": summaries,
    }
    GEO.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out))
    return out


def series_dir_url(gse: str) -> str:
    num = gse[3:]
    stub = "GSE" + (num[:-3] if len(num) > 3 else "") + "nnn"
    return f"{GEO_FTP}{stub}/{gse}/matrix/"


def matrix_files(gse: str) -> list[str]:
    listing = cached(series_dir_url(gse), GEO / "series" / f"{gse}.listing.html").decode(
        "utf-8", "replace"
    )
    names = set(re.findall(r'href="(GSE\d+(?:-GPL\d+)?_series_matrix\.txt\.gz)"', listing))
    return sorted(n for n in names if n.startswith(gse + "-") or n.startswith(gse + "_"))


# ------------------------------------------------------------- reference genes


def tag_key(digits: str, suffix: str) -> str:
    """Canonical key for an Rv tag: 4 digits plus an optional variant letter, upper case.

    The trailing lower-case 'c' (complement strand) is not part of the identity:
    Rv0010c, RV0010C and Rv0010 are the same gene. Variant letters (Rv2237A,
    Rv1984a) are kept.
    """
    s = suffix
    if s.endswith(("c", "C")) and len(s) == 2:
        s = s[0]
    elif s in ("c", "C"):
        s = ""
    return "RV" + digits + s.upper()


TAG_RE = re.compile(r"(?<![A-Za-z0-9])R[Vv][ _]?(\d{4})([A-Za-z]{0,2})(?![A-Za-z0-9])")


def tags_in(text: str) -> set[str]:
    out = set()
    for digits, suffix in TAG_RE.findall(text):
        if len(suffix) == 2 and suffix[1] not in "cC":
            continue  # e.g. 'Rv0001ab' is not a locus tag
        out.add(tag_key(digits, suffix))
    return out


def load_reference() -> dict[str, str]:
    ref = pd.read_csv(REF_GENES, sep="\t", dtype=str)
    keys: dict[str, str] = {}
    for gid in ref["id"]:
        t = tags_in(gid)
        if len(t) == 1:
            keys[t.pop()] = gid
    return keys


# ------------------------------------------------------------------ platforms


def platform_header(gpl: str) -> dict[str, list[str]]:
    url = f"{ACC_CGI}?acc={gpl}&targ=self&form=text&view=brief"
    text = cached(url, GEO / "platforms" / f"{gpl}.brief.txt").decode("utf-8", "replace")
    header: dict[str, list[str]] = defaultdict(list)
    for ln in text.splitlines():
        if ln.startswith("!Platform_") and " = " in ln:
            k, v = ln.split(" = ", 1)
            header[k[1:]].append(v.strip())
    return header


def platform_text(gpl: str) -> str:
    dest = GEO / "platforms" / f"{gpl}.txt"
    url = f"{ACC_CGI}?acc={gpl}&targ=self&form=text&view=data"
    return cached(url, dest).decode("utf-8", "replace")


def parse_platform(text: str) -> pd.DataFrame | None:
    lines = text.splitlines()
    start = end = None
    for i, ln in enumerate(lines):
        if ln.startswith("!platform_table_begin"):
            start = i + 1
        elif ln.startswith("!platform_table_end"):
            end = i
            break
    if start is None or end is None or end - start < 2:
        return None
    return pd.read_csv(
        io.StringIO("\n".join(lines[start:end])),
        sep="\t",
        dtype=str,
        keep_default_na=False,
        quoting=3,
        on_bad_lines="skip",
    )


def map_probes(table: pd.DataFrame, ref: dict[str, str]) -> tuple[dict[str, str], str, str]:
    """Choose the platform column that maps probe IDs to Rv tags.

    Returns (probe id -> gene key, column name, problem or '').
    A probe maps only if its cell names exactly one Rv tag.
    """
    ids = table.iloc[:, 0].astype(str)
    scored = []
    for col in table.columns:
        mapping = {}
        for pid, cell in zip(ids, table[col].astype(str)):
            t = tags_in(cell)
            if len(t) == 1:
                mapping[pid] = t.pop()
        n_ref = len({g for g in mapping.values() if g in ref})
        scored.append((n_ref, col, mapping))
    scored.sort(key=lambda x: -x[0])
    best_n, best_col, best = scored[0]
    if best_n < MIN_PLATFORM_GENES:
        return (
            {},
            best_col,
            f"no column maps probes to >= {MIN_PLATFORM_GENES} Rv genes (best {best_col!r}: {best_n})",
        )
    for n, col, other in scored[1:]:
        if n < 0.5 * best_n:
            break
        shared = [p for p in best if p in other]
        if not shared:
            continue
        disagree = sum(best[p] != other[p] for p in shared) / len(shared)
        if disagree > MAX_MAP_DISAGREE:
            return (
                {},
                best_col,
                (
                    f"ambiguous probe mapping: columns {best_col!r} and {col!r} disagree on "
                    f"{disagree:.0%} of probes"
                ),
            )
    return best, best_col, ""


# ---------------------------------------------------------------- series data


def parse_matrix(path: Path) -> tuple[dict[str, list[list[str]]], pd.DataFrame | None]:
    """Series matrix -> (sample header fields, value table indexed by ID_REF)."""
    meta: dict[str, list[list[str]]] = defaultdict(list)
    table_lines: list[str] = []
    in_table = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith("!series_matrix_table_begin"):
                in_table = True
            elif ln.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                table_lines.append(ln)
            elif ln.startswith("!Sample_") or ln.startswith("!Series_"):
                parts = [p.strip().strip('"') for p in ln.split("\t")]
                meta[parts[0][1:]].append(parts[1:])
    if len(table_lines) < 2:
        return meta, None
    df = pd.read_csv(
        io.StringIO("\n".join(table_lines)), sep="\t", dtype=str, keep_default_na=False, quoting=0
    )
    df = df.set_index(df.columns[0])
    df.index = df.index.astype(str)
    df = df.apply(pd.to_numeric, errors="coerce")
    return meta, df


def gsm_value_descriptions(gse: str) -> dict[str, str]:
    url = f"{ACC_CGI}?acc={gse}&targ=gsm&form=text&view=quick"
    text = cached(url, GEO / "series" / f"{gse}.gsm_quick.txt").decode("utf-8", "replace")
    out, cur = {}, None
    for ln in text.splitlines():
        if ln.startswith("^SAMPLE = "):
            cur = ln.split(" = ", 1)[1].strip()
        elif cur and ln.startswith("#VALUE = "):
            out[cur] = ln.split(" = ", 1)[1].strip()
    return out


# ------------------------------------------------------------- strain calling

OTHER_STRAINS = re.compile(
    r"CDC[\s-]?1551|Erdman|H37\s?Ra\b|HN[\s-]?878|\bBCG\b|bovis|Beijing|clinical isolate|"
    r"smegmatis|marinum|canettii|africanum|\bavium\b|\bMT103\b|GC1237|Haarlem|\bCH\b strain|"
    r"\bW[\s-]?4\b|\bW-?Beijing|\b210 strain|lineage [1-7]\b",
    re.I,
)
H37RV = re.compile(r"H37\s?Rv", re.I)
DERIVED = re.compile(
    r"\bdelta\b|\u0394|::|mutant|knock[\s-]?out|deletion|deleted|\bKO\b|overexpress|"
    r"over-express|complement|recombinant|\bpMV|\bpEX|transposon|merodiploid|"
    r"\bmc\s?2?\s?(?:6206|6230|7000|6020|7902)\b",
    re.I,
)
# Attenuated auxotrophs built from H37Rv; their descriptions often omit "H37Rv".
H37RV_AUXOTROPH = re.compile(r"\bmc\s?(?:\^?2|\u00b2)?\s?(?:6206|6230|7000|6020|7902)\b", re.I)


def call_strain(text: str, series_text: str) -> tuple[str, bool]:
    """Return (call, usable). Calls: H37Rv, H37Rv-derived, other, unknown."""
    other = bool(OTHER_STRAINS.search(text))
    rv = bool(H37RV.search(text))
    if other:
        return "other", False
    if H37RV_AUXOTROPH.search(text):
        return "H37Rv-derived", True
    if rv:
        return ("H37Rv-derived" if DERIVED.search(text) else "H37Rv"), True
    s_other = bool(OTHER_STRAINS.search(series_text))
    s_rv = bool(H37RV.search(series_text))
    if s_rv and not s_other:
        return "H37Rv (series description)", True
    if s_other and not s_rv:
        return "other (series description)", False
    return "unknown", True


# ---------------------------------------------------------------- value scale


def scale_decision(values: np.ndarray, descriptions: list[str]) -> tuple[str, str]:
    """Decide how to put one (series, platform) block on a log2 scale.

    Returns (transform, problem). transform is one of
    'none', 'log2', 'log10->log2', 'ln->log2'; problem is '' when usable.
    """
    v = values[np.isfinite(values)]
    if v.size == 0:
        return "", "no numeric values in series matrix"
    desc = " ".join(descriptions).lower()
    says_log10 = bool(re.search(r"log\s?10|log\(10\)|log_10|\blg\b", desc))
    says_ln = bool(re.search(r"natural log|\bln\b|log\s?e\b|\bloge\b", desc))
    says_log = bool(re.search(r"log", desc))
    says_linear = bool(re.search(r"\bnot log|non-?log|unlogged|linear", desc))
    vmin, med, q99 = float(v.min()), float(np.median(v)), float(np.quantile(v, 0.99))
    q01 = float(np.quantile(v, 0.01))
    if vmin < 0:  # negative values: already on a log scale (or a broken linear scale)
        if q99 > 100 or (abs(med) > 20):
            return (
                "",
                f"negative values on what looks like a linear scale (median {med:.3g}, q99 {q99:.3g})",
            )
        if says_log10:
            return "log10->log2", ""
        if says_ln:
            return "ln->log2", ""
        return "none", ""
    # all values >= 0
    if q99 > 100 or med > 30:
        return "log2", ""  # linear intensities or counts
    if says_log and not says_linear:
        if says_log10:
            return "log10->log2", ""
        if says_ln:
            return "ln->log2", ""
        return "none", ""  # e.g. log2 intensities (RMA, 2..16)
    pos = v[v > 0]
    spread = float(np.quantile(pos, 0.99) / max(np.quantile(pos, 0.01), 1e-12)) if pos.size else 0
    if med < 5 and spread > 20:
        return "log2", ""  # linear ratios centered near 1
    if 3 <= med <= 20 and spread < 20 and q01 > 0.5:
        return "none", ""  # looks like log2 intensities
    return (
        "",
        f"cannot tell whether values are log scale (median {med:.3g}, q01 {q01:.3g}, q99 {q99:.3g})",
    )


def apply_transform(df: pd.DataFrame, transform: str) -> pd.DataFrame:
    if transform == "log2":
        return np.log2(df.where(df > 0))
    if transform == "log10->log2":
        return df * math.log2(10)
    if transform == "ln->log2":
        return df / math.log(2)
    return df


# ----------------------------------------------------------------------- main


def first(meta: dict, key: str, n: int, default: str = "") -> list[str]:
    rows = meta.get(key)
    if not rows:
        return [default] * n
    row = rows[0]
    return (row + [default] * n)[:n]


def sample_texts(meta: dict, n: int) -> list[str]:
    keys = [
        k
        for k in meta
        if k.startswith(
            (
                "Sample_characteristics",
                "Sample_source_name",
                "Sample_organism",
                "Sample_title",
                "Sample_description",
            )
        )
    ]
    texts = [[] for _ in range(n)]
    for k in sorted(keys):
        for row in meta[k]:
            for i in range(n):
                if i < len(row) and row[i]:
                    texts[i].append(row[i])
    return ["; ".join(t) for t in texts]


def strain_fields(meta: dict, n: int) -> list[str]:
    """Characteristics, source and organism only (the text shown in the samples table)."""
    keys = [
        k
        for k in meta
        if k.startswith(("Sample_characteristics", "Sample_source_name", "Sample_organism"))
    ]
    texts = [[] for _ in range(n)]
    for k in sorted(keys):
        tag = k.replace("Sample_", "")
        for row in meta[k]:
            for i in range(n):
                if i < len(row) and row[i]:
                    texts[i].append(f"{tag}={row[i]}")
    return [" | ".join(t) for t in texts]


def clean(s: str) -> str:
    return re.sub(r"[\t\r\n]+", " ", s).strip()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--refresh-search", action="store_true", help="re-run the GEO search")
    ap.add_argument("--max-series", type=int, default=0, help="debug: stop after N series")
    args = ap.parse_args()

    ref = load_reference()
    search = search_series(args.refresh_search)
    summaries = list(search["summaries"].values())
    print(f"search: {len(summaries)} series ({search['date']})", file=sys.stderr)

    # Subseries before SuperSeries (smaller first), so a GSM shared by both is
    # credited to the more homogeneous subseries; ties by accession number.
    summaries.sort(key=lambda r: (int(r.get("n_samples", 0)), int(r["accession"][3:])))
    if args.max_series:
        summaries = summaries[: args.max_series]

    platform_cache: dict[str, tuple[dict[str, str], str, str, dict]] = {}

    def platform(gpl: str):
        if gpl in platform_cache:
            return platform_cache[gpl]
        try:
            header = platform_header(gpl)
        except Exception as exc:
            platform_cache[gpl] = ({}, "", f"platform download failed: {exc}", {})
            return platform_cache[gpl]
        orgs = "; ".join(header.get("Platform_organism", []))
        info = {
            "title": "; ".join(header.get("Platform_title", [])),
            "technology": "; ".join(header.get("Platform_technology", [])),
            "organism": orgs,
        }
        table = None
        if "mycobacterium tuberculosis" in orgs.lower():
            try:
                table = parse_platform(platform_text(gpl))
            except Exception as exc:
                platform_cache[gpl] = ({}, "", f"platform download failed: {exc}", info)
                return platform_cache[gpl]
        if "mycobacterium tuberculosis" not in orgs.lower():
            res = ({}, "", f"platform organism is not M. tuberculosis ({orgs})", info)
        elif table is None:
            res = ({}, "", "platform has no data table", info)
        else:
            mapping, col, problem = map_probes(table, ref)
            res = (mapping, col, problem, info)
        platform_cache[gpl] = res
        return res

    series_rows, sample_rows = [], []
    columns: dict[str, pd.Series] = {}
    seen_gsm: dict[str, str] = {}

    for k, summ in enumerate(summaries, 1):
        gse = summ["accession"]
        series_text = clean(summ.get("title", "") + " " + summ.get("summary", ""))
        gpls_in_series = ["GPL" + g for g in summ.get("gpl", "").split(";") if g]
        base = {
            "gse": gse,
            "series_title": clean(summ.get("title", "")),
            "series_taxon": summ.get("taxon", ""),
            "pubmed": ",".join(map(str, summ.get("pubmedids", []))),
        }
        print(f"[{k}/{len(summaries)}] {gse} {','.join(gpls_in_series)}", file=sys.stderr)

        # Reject platforms first so host arrays cost only a platform lookup.
        eligible = {}
        for gpl in gpls_in_series:
            mapping, col, problem, info = platform(gpl)
            if problem:
                series_rows.append(
                    {
                        **base,
                        "gpl": gpl,
                        "platform_title": info.get("title", ""),
                        "technology": info.get("technology", ""),
                        "map_column": col,
                        "n_samples": "",
                        "n_used": 0,
                        "status": "rejected",
                        "reason": problem,
                    }
                )
            else:
                eligible[gpl] = (mapping, col, info)
        if not eligible:
            continue

        try:
            files = matrix_files(gse)
        except Exception as exc:
            for gpl, (_, col, info) in eligible.items():
                series_rows.append(
                    {
                        **base,
                        "gpl": gpl,
                        "platform_title": info["title"],
                        "technology": info["technology"],
                        "map_column": col,
                        "n_samples": "",
                        "n_used": 0,
                        "status": "rejected",
                        "reason": f"series matrix listing failed: {exc}",
                    }
                )
            continue
        by_gpl = {}
        for name in files:
            m = re.match(r"GSE\d+-(GPL\d+)_", name)
            by_gpl[m.group(1) if m else (gpls_in_series[0] if len(gpls_in_series) == 1 else "")] = (
                name
            )

        try:
            value_desc = gsm_value_descriptions(gse)
        except Exception:
            value_desc = {}

        for gpl, (mapping, col, info) in eligible.items():
            row = {
                **base,
                "gpl": gpl,
                "platform_title": info["title"],
                "technology": info["technology"],
                "map_column": col,
            }
            name = by_gpl.get(gpl)
            if not name:
                series_rows.append(
                    {
                        **row,
                        "n_samples": "",
                        "n_used": 0,
                        "status": "rejected",
                        "reason": "no series matrix file for this platform",
                    }
                )
                continue
            path = GEO / "series" / name
            try:
                cached(series_dir_url(gse) + name, path)
                meta, df = parse_matrix(path)
            except Exception as exc:
                series_rows.append(
                    {
                        **row,
                        "n_samples": "",
                        "n_used": 0,
                        "status": "rejected",
                        "reason": f"series matrix unreadable: {exc}",
                    }
                )
                continue
            gsms = (meta.get("Sample_geo_accession") or [[]])[0]
            n = len(gsms)
            if df is None or df.shape[1] == 0 or df.notna().sum().sum() == 0:
                series_rows.append(
                    {
                        **row,
                        "n_samples": n,
                        "n_used": 0,
                        "status": "rejected",
                        "reason": "series matrix has no VALUE data",
                    }
                )
                continue
            df = df[[g for g in df.columns if g in set(gsms)]]

            chan = first(meta, "Sample_channel_count", n)
            titles = first(meta, "Sample_title", n)
            texts = sample_texts(meta, n)
            stexts = strain_fields(meta, n)
            descs = [value_desc.get(g, "") for g in gsms]

            # Strain and duplicate filtering, per sample.
            keep, info_rows, dups = [], {}, []
            for i, g in enumerate(gsms):
                strain, usable = call_strain(texts[i], series_text)
                ct = (
                    "dual"
                    if chan[i].strip() == "2"
                    else ("single" if chan[i].strip() == "1" else chan[i])
                )
                r = {
                    "gsm": g,
                    "gse": gse,
                    "gpl": gpl,
                    "channel_type": ct,
                    "value_type": clean(descs[i]),
                    "transform": "",
                    "log_transformed": "",
                    "n_genes": 0,
                    "strain_call": strain,
                    "strain_text": clean(stexts[i]),
                    "title": clean(titles[i]),
                    "used": "no",
                    "reason": "",
                }
                if g in seen_gsm:
                    dups.append(g)
                    continue
                if not usable:
                    r["reason"] = "strain is not H37Rv"
                elif g not in df.columns:
                    r["reason"] = "no column in series matrix"
                else:
                    keep.append(g)
                info_rows[g] = r

            transform, problem = ("", "")
            if keep:
                vals = df[keep].to_numpy(dtype=float)
                transform, problem = scale_decision(
                    vals, [info_rows[g]["value_type"] for g in keep]
                )
            n_used, n_sentinel = 0, 0
            if keep and not problem:
                block = apply_transform(df[keep], transform)
                block = block.replace([np.inf, -np.inf], np.nan)
                n_sentinel = int((block.abs() > SENTINEL_LOG2).sum().sum())
                block = block.where(block.abs() <= SENTINEL_LOG2)
                genes = pd.Series(block.index.map(lambda p: mapping.get(p)), index=block.index)
                block = block[genes.notna().to_numpy()]
                block = block.groupby(genes.dropna().to_numpy()).mean()  # average probes per gene
                # Range check on gene-level values (control spots excluded).
                flat = block.to_numpy()
                flat = flat[np.isfinite(flat)]
                central = float(np.quantile(flat, 0.99) - np.quantile(flat, 0.01)) if flat.size else 0.0
                if central > MAX_CENTRAL_RANGE:
                    problem = (
                        f"implausible range after '{transform}' ({central:.0f} log2 units for the "
                        "central 98%): declared scale looks wrong"
                    )
            if keep and not problem:
                for g in keep:
                    col_vals = block[g].dropna()
                    r = info_rows[g]
                    r["transform"] = transform
                    r["log_transformed"] = "no" if transform == "none" else transform
                    r["n_genes"] = int(col_vals.index.isin(list(ref)).sum())
                    if r["n_genes"] < MIN_SAMPLE_GENES:
                        r["reason"] = f"fewer than {MIN_SAMPLE_GENES} reference genes with values"
                        continue
                    if col_vals.nunique() < 10:
                        r["reason"] = "values are (nearly) constant"
                        continue
                    r["used"] = "yes"
                    columns[g] = col_vals.astype("float32")
                    n_used += 1
            elif keep:
                for g in keep:
                    info_rows[g]["reason"] = problem
            sample_rows.extend(info_rows.values())
            for g in info_rows:
                seen_gsm.setdefault(g, gse)
            reasons = Counter(r["reason"] for r in info_rows.values() if r["used"] == "no")
            if dups:
                reasons[
                    f"samples listed under {', '.join(sorted({seen_gsm[g] for g in dups}))}"
                ] = len(dups)
            if n_used:
                status, reason = "used", "; ".join(f"{c} {r}" for r, c in reasons.most_common())
                if n_sentinel:
                    reason = "; ".join(
                        x for x in (reason, f"{n_sentinel} placeholder values (|log2| > {SENTINEL_LOG2}) blanked") if x
                    )
            else:
                status = "rejected"
                reason = problem or (
                    "; ".join(f"{c} {r}" for r, c in reasons.most_common()) or "no samples"
                )
            series_rows.append(
                {
                    **row,
                    "n_samples": n,
                    "n_used": n_used,
                    "status": status,
                    "transform": transform,
                    "reason": reason,
                }
            )

    # ------------------------------------------------------------- write out
    DATA.mkdir(exist_ok=True)
    if columns:
        mat = pd.DataFrame(columns)
    else:
        mat = pd.DataFrame()

    # Row names: reference spelling where the tag is a reference gene, else 'Rv' + key.
    def gene_name(key: str) -> str:
        return ref.get(key, "Rv" + key[2:])

    def sort_key(key: str):
        return (key[2:6], key[6:])

    mat = mat.loc[sorted(mat.index, key=sort_key)]
    mat.index = [gene_name(k) for k in mat.index]
    mat.index.name = "gene"
    mat.to_csv(
        DATA / "expression_microarray.tsv.gz",
        sep="\t",
        float_format="%.4g",
        na_rep="",
        compression={"method": "gzip", "mtime": 0},
    )
    smp_cols = [
        "gsm",
        "gse",
        "gpl",
        "channel_type",
        "value_type",
        "log_transformed",
        "n_genes",
        "strain_call",
        "strain_text",
        "title",
        "used",
        "reason",
    ]
    pd.DataFrame(sample_rows, columns=smp_cols + ["transform"])[smp_cols].to_csv(
        DATA / "expression_microarray_samples.tsv", sep="\t", index=False
    )
    ser_cols = [
        "gse",
        "gpl",
        "status",
        "n_samples",
        "n_used",
        "transform",
        "map_column",
        "platform_title",
        "technology",
        "series_taxon",
        "series_title",
        "pubmed",
        "reason",
    ]
    pd.DataFrame(series_rows, columns=ser_cols).to_csv(
        DATA / "expression_microarray_series.tsv", sep="\t", index=False
    )

    used = [r for r in series_rows if r["status"] == "used"]
    n_ref = int(mat.index.isin(list(ref.values())).sum())
    print(
        f"series used: {len({r['gse'] for r in used})}; platforms: {len({r['gpl'] for r in used})}; "
        f"samples: {mat.shape[1]}; genes: {mat.shape[0]} ({n_ref}/{len(ref)} reference)",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
