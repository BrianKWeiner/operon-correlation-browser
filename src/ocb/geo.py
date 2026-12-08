"""Build an expression compendium for any organism from public GEO RNA-seq series.

The tuberculosis example's `build_expression_rnaseq.py` does this already, but it is welded
to that organism: 1,432 lines carrying a strain-calling subsystem, an M. bovis locus-tag map
and a microarray companion. None of that generalizes, and copying it per organism would be
worse than useless.

This module keeps the parts that are about RNA-seq rather than about tuberculosis, and drops
the rest. In particular there is no strain calling: the GEO organism filter does that job for
organisms without a strain zoo, which covers E. coli K-12 and B. subtilis. Do not point this
at an organism where distinct strains share a taxon and carry incompatible locus tags without
first checking what the filter actually returns.

Processing is deliberately minimal and per sample, matching the TB compendium so the three
organisms stay comparable:

  raw or estimated counts    log2(CPM + 1); a sample with < MIN_READS assigned reads is dropped
  CPM/TPM/FPKM/RPKM/RPM      log2(x + 1)
  already log-transformed    unchanged
  DE results, p-values       rejected: not per-sample expression
  type undetermined          rejected, never guessed

Several rows for one gene are summed (counts) or averaged (anything else). Library size is the
sum over rows that map to reference genes, so unmapped and host rows do not inflate it. Nothing
is centered across samples: the correlate stage z-scores each gene within each series, which is
what makes series from different labs combinable at all.

Columns are tied to GSM accessions only when that can be done safely: an accession in the
header, or a per-sample file named GSMxxxxxxx_*. Where a table's column count exactly matches
the series' unused samples, columns are paired in accession order and every resulting sample is
flagged `column_order_unverified`, so a reader can exclude them. Anything else is skipped and
counted, never guessed at.

Downloaded files are only parsed, never executed. Run callers with ``python -I``.
"""

from __future__ import annotations

import gzip
import io
import json
import re
import sys
import tarfile
import time
import urllib.parse
import urllib.request
import zipfile
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from ocb.sources import UA, GeneMap, get

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
ACC_CGI = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"

MIN_GENES = 500  # a usable column has values for at least this many reference genes
MIN_READS = 1e5  # a count column with fewer assigned reads is dropped
MAX_BYTES = 300 * 1024 * 1024  # per downloaded file
# Per table, after decompression. A gene-level table for a bacterium is ~4,500 rows and a
# few MB; anything far larger is per-read, per-base or single-cell data that cannot be one.
# Without this the harvest stalls for minutes inflating a 48 MB gz of nanopore basecall
# errors into hundreds of MB of strings before rejecting it on content.
MAX_TABLE = 64 * 1024 * 1024
MIN_INTERVAL = 0.34  # seconds between request starts: at most 3 per second

SEARCH_FMT = (
    '"{organism}"[Organism] AND '
    '"Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]'
)

TABULAR = re.compile(r"\.(txt|tsv|csv|tab|xlsx|xls|tabular|counts?|rpkm|fpkm|tpm)(\.gz)?$", re.I)
NOT_GENE_LEVEL = re.compile(
    r"(\.bam|\.bai|\.sam|\.bw|bigwig|\.wig|\.bed|\.bedgraph|\.gff3?|\.gtf|\.fa|\.fna|"
    r"\.fasta|\.fastq|\.fq|\.vcf|\.mtx|\.h5|\.h5ad|\.rds|\.rdata|\.sra|\.pdf|\.png|\.jpg|"
    r"\.gb|\.gbk|\.json|\.html?|\.loom|\.mev|\.tdf|\.ptt|\.rnt)(\.gz|\.bz2|\.zip)?$",
    re.I,
)
# Column classification. These are about RNA-seq conventions, not about any organism, and
# are carried over from the tuberculosis builder where they were tuned against real series.
ANNOT_COL = re.compile(
    r"^(chr|chrom|chromosome|start|end|stop|strand|length|gene_?length|effective_?length|"
    r"width|position|pos|left|right|gc|gc_content|size|len|exon_?length|coordinates?)$",
    re.I,
)
DE_COL = re.compile(
    r"log2?_?fc|logfc|fold|^fc$|p[-_. ]?val|padj|q[-_. ]?val|fdr|adj|basemean|lfcse|"
    r"^stat$|t_stat|significan|^p$|^q$|\bratio\b|^diff|^l2fc|regulat|lfc|^de$|tstat|"
    r"\bwald\b|\blrt\b|probability",
    re.I,
)
COUNT_WORD = re.compile(
    r"count|reads|numreads|raw|htseq|featurecount|\bnum\b|expected_count|\bmapped\b|tally", re.I
)
NORM_WORD = re.compile(
    r"tpm|fpkm|rpkm|cpm|rpm|\brpk\b|normali[sz]ed|norm\b|abundance|\bfpk|nrpkm|vst|rlog", re.I
)
LOG_WORD = re.compile(r"\blog|log2|log10|vst|rlog|voom", re.I)
GSM_RE = re.compile(r"GSM\d{5,8}")

_last_request = 0.0


def _throttle() -> None:
    global _last_request
    wait = MIN_INTERVAL - (time.monotonic() - _last_request)
    if wait > 0:
        time.sleep(wait)
    _last_request = time.monotonic()


def fetch(url: str, timeout: int = 300) -> bytes:
    _throttle()
    return get(url, timeout=timeout)


def remote_size(url: str) -> int | None:
    """Content-Length without downloading the body.

    Applying the size cap only after the download means the harvest spends minutes pulling
    an archive it is about to discard, which was most of the wall clock on the first run.
    A server that refuses HEAD or omits the header returns None and is downloaded as before.
    """
    try:
        _throttle()
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=60) as resp:
            n = resp.headers.get("Content-Length")
            return int(n) if n and n.isdigit() else None
    except Exception:
        return None


def search_series(organism: str, retmax: int = 5000) -> list[str]:
    """GSE accessions of RNA-seq expression series for this organism, newest first."""
    term = SEARCH_FMT.format(organism=organism)
    url = EUTILS + "esearch.fcgi?" + urllib.parse.urlencode(
        {"db": "gds", "term": term, "retmax": retmax, "retmode": "json", "tool": "ocb"}
    )  # fmt: skip
    ids = json.loads(fetch(url))["esearchresult"]["idlist"]
    if not ids:
        return []
    out: list[str] = []
    for chunk in (ids[i : i + 300] for i in range(0, len(ids), 300)):
        url = EUTILS + "esummary.fcgi?" + urllib.parse.urlencode(
            {"db": "gds", "id": ",".join(chunk), "retmode": "json", "tool": "ocb"}
        )  # fmt: skip
        res = json.loads(fetch(url))["result"]
        for uid in res.get("uids", []):
            acc = res[uid].get("accession", "")
            if acc.startswith("GSE"):
                out.append(acc)
    return sorted(set(out), key=lambda a: -int(a[3:]))


@dataclass
class SeriesMeta:
    gse: str
    title: str = ""
    summary: str = ""
    processing: str = ""
    samples: dict[str, dict] = field(default_factory=dict)  # GSM -> {title, source, chars}

    def context(self) -> str:
        return f"{self.title} {self.summary} {self.processing}"


def series_meta(gse: str) -> SeriesMeta:
    """Sample titles and the data-processing text, from the GEO SOFT family record."""
    url = ACC_CGI + "?" + urllib.parse.urlencode({"acc": gse, "targ": "self", "form": "text",
                                                  "view": "brief"})  # fmt: skip
    text = fetch(url).decode("utf-8", "replace")
    meta = SeriesMeta(gse=gse)
    for line in text.splitlines():
        k, _, v = line.partition(" = ")
        k = k.strip().lstrip("!")
        if k == "Series_title":
            meta.title = v
        elif k == "Series_summary":
            meta.summary += " " + v
        elif k in ("Series_data_processing", "Series_overall_design"):
            meta.processing += " " + v
    url = ACC_CGI + "?" + urllib.parse.urlencode({"acc": gse, "targ": "gsm", "form": "text",
                                                  "view": "brief"})  # fmt: skip
    cur = None
    for line in fetch(url).decode("utf-8", "replace").splitlines():
        k, _, v = line.partition(" = ")
        k = k.strip().lstrip("!")
        if k == "Sample_geo_accession":
            cur = v.strip()
            meta.samples[cur] = {"title": "", "source": "", "chars": "", "supp": "",
                                 "organism": ""}  # fmt: skip
        elif cur:
            if k == "Sample_title":
                meta.samples[cur]["title"] = v
            elif k == "Sample_source_name_ch1":
                meta.samples[cur]["source"] = v
            elif k.startswith("Sample_characteristics"):
                meta.samples[cur]["chars"] += "; " + v
            elif k == "Sample_organism_ch1":
                meta.samples[cur]["organism"] = v.strip()
            elif k == "Sample_supplementary_file":
                meta.samples[cur]["supp"] += " " + v
    return meta


def supplementary_files(gse: str) -> list[tuple[str, str]]:
    """(file name, URL) for the series' supplementary files that might hold a gene table."""
    stem = gse[:-3] + "nnn" if len(gse) > 6 else gse
    base = f"{GEO_FTP}{stem}/{gse}/suppl/"
    try:
        html = fetch(base).decode("utf-8", "replace")
    except Exception:
        return []
    names = set(re.findall(r'href="([^"?/][^"]*)"', html))
    out = []
    for n in sorted(names):
        if NOT_GENE_LEVEL.search(n):
            continue
        if TABULAR.search(n) or n.lower().endswith((".tar", ".zip")):
            out.append((n, base + urllib.parse.quote(n)))
    return out


def _gunzip_capped(data: bytes, cap: int) -> bytes | None:
    """Decompress, or give up if the result would exceed cap. None means too big."""
    with gzip.GzipFile(fileobj=io.BytesIO(data)) as fh:
        out = fh.read(cap + 1)
    return None if len(out) > cap else out


def tables_in(name: str, data: bytes) -> Iterator[tuple[str, pd.DataFrame]]:
    """Yield (member name, DataFrame) for every gene-level table inside a download."""
    low = name.lower()
    try:
        if low.endswith(".tar") or low.endswith(".tar.gz"):
            with tarfile.open(fileobj=io.BytesIO(data), mode="r:*") as tf:
                for m in tf.getmembers():
                    if not m.isfile() or m.size > MAX_TABLE or NOT_GENE_LEVEL.search(m.name):
                        continue
                    if not TABULAR.search(m.name):
                        continue
                    f = tf.extractfile(m)
                    if f is None:
                        continue
                    yield from tables_in(m.name, f.read())
            return
        if low.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(data)) as zf:
                for n in zf.namelist():
                    if NOT_GENE_LEVEL.search(n) or not TABULAR.search(n):
                        continue
                    if zf.getinfo(n).file_size > MAX_TABLE:
                        continue
                    yield from tables_in(n, zf.read(n))
            return
        if low.endswith(".gz"):
            inner = _gunzip_capped(data, MAX_TABLE)
            if inner is None:
                print(f"    {name}: over {MAX_TABLE // 1024 // 1024} MB unpacked; skipped",
                      file=sys.stderr)  # fmt: skip
                return
            yield from tables_in(name[:-3], inner)
            return
        if low.endswith((".xlsx", ".xls")):
            for sheet, df in pd.read_excel(io.BytesIO(data), sheet_name=None, dtype=str).items():
                yield f"{name}:{sheet}", df
            return
        text = data.decode("utf-8", "replace")
        sep = "\t" if text.count("\t") >= text.count(",") else ","
        # The C parser is fast but dies on ragged rows, which real supplements have.
        # Fall back to the python engine, which can skip them. low_memory is a C-only
        # option, so passing both raises and silently costs every CSV in the harvest.
        try:
            df = pd.read_csv(io.StringIO(text), sep=sep, dtype=str, low_memory=False)
        except pd.errors.ParserError:
            df = pd.read_csv(
                io.StringIO(text), sep=sep, dtype=str, engine="python", on_bad_lines="skip"
            )
        yield name, df
    except Exception as exc:  # a malformed supplement is a skip, not a crash
        print(f"    cannot read {name}: {type(exc).__name__}", file=sys.stderr)


def to_float(s: pd.Series) -> pd.Series:
    t = s.astype(str).str.strip().str.replace(",", ".", regex=False)
    t = t.where(~t.str.fullmatch(r"(?i)na|nan|null|none|-|#n/a|inf|-inf|"), None)
    return pd.to_numeric(t, errors="coerce")


def column_type(name: str, v: pd.Series, context: str) -> tuple[str, str]:
    """('counts'|'linear'|'log'|'reject', why) for one numeric column.

    Carried over from the tuberculosis builder, where the thresholds were tuned against real
    GEO series. The logic is about RNA-seq conventions and holds for any organism.
    """
    x = v.dropna().to_numpy(dtype=float)
    if x.size < MIN_GENES:
        return "reject", "too few values"
    if ANNOT_COL.match(name.strip()):
        return "reject", "annotation column"
    if re.search(r"antisense|\bas[_ ]rpkm", name, re.I):
        return "reject", "antisense strand column"
    if DE_COL.search(name) and not NORM_WORD.search(name):
        return "reject", "DE statistic column"
    neg = (x < 0).mean()
    integer = bool(np.all(np.abs(x - np.round(x)) < 1e-9))
    mx, med = float(x.max()), float(np.median(x))
    if mx <= 1 and x.min() >= 0:
        return "reject", "values in [0, 1] (p-values or fractions)"
    if neg > 0:
        if neg > 0.25 and abs(med) < 1.0:
            return "reject", "centered log ratios or fold changes"
        if mx < 40 and x.min() > -40:
            return "log", "log values (negative entries)"
        return "reject", "negative values on a linear scale"
    hint = name + " " + context
    if integer and mx > 50:
        if NORM_WORD.search(name):
            return "linear", f"integer-valued normalized ({name})"
        return "counts", "integer counts"
    if LOG_WORD.search(name) or (LOG_WORD.search(context) and mx < 25):
        if mx < 30:
            return "log", "log values (header or protocol says log)"
    if mx <= 22 and med < 16:
        if NORM_WORD.search(name) and not LOG_WORD.search(hint) and mx > 15:
            return "linear", "normalized (small range)"
        return "log", f"values <= {mx:.3g}: read as log scale"
    if COUNT_WORD.search(name) and not NORM_WORD.search(name):
        return "counts", "estimated (non-integer) counts"
    return "linear", "normalized linear values (TPM/FPKM/RPKM/CPM or normalized counts)"


def map_index(df: pd.DataFrame, gm: GeneMap) -> tuple[pd.DataFrame, int]:
    """Find the column holding gene identifiers, map it, and index the frame by reference id.

    Every column is tried, so a table whose ids sit in the third column still works. The
    column mapping the most rows wins, and a table mapping fewer than MIN_GENES is rejected
    by the caller.
    """
    best, best_n, best_col = None, 0, None
    for col in df.columns:
        vals = df[col].astype(str)
        if vals.str.len().mean() > 64:
            continue
        # str() per value: a nullable string dtype carries NA through astype(str),
        # and the identifier column of a real supplement often has blanks in it.
        mapped = vals.map(lambda s: gm(str(s).split(".")[0].split("|")[0].strip()))
        n = int(mapped.notna().sum())
        if n > best_n:
            best, best_n, best_col = mapped, n, col
    if best is None or best_n < MIN_GENES:
        return pd.DataFrame(), best_n
    out = df.loc[best.notna()].copy()
    out.index = pd.Index(best[best.notna()].to_numpy(), name="gene")
    return out.drop(columns=[best_col]), best_n


def _normalize(v: pd.Series, kind: str) -> pd.Series | None:
    if kind == "counts":
        total = float(v.sum())
        if total < MIN_READS:
            return None
        return np.log2(v / total * 1e6 + 1.0)
    if kind == "linear":
        return np.log2(v + 1.0)
    return v  # already log


def _norm_label(s: str) -> str:
    """Collapse a label so the same sample written two ways compares equal."""
    return re.sub(r"[^a-z0-9]+", "", str(s).lower())


AFFIX = re.compile(
    r"(_|\b)(raw|counts?|reads|read_?counts?|numreads|expected_?count|tpm|fpkm|rpkm|cpm|rpm|"
    r"norm(alized)?|bam|sorted|sam|htseq|featurecounts|mapped|unique|trimmed|fastq|fq|txt|tsv|"
    r"csv|gz|out|tab|aligned|dedup|filtered|bowtie2?|bwa|star|rnaseq|rna_seq)(_|\b)",
    re.I,
)


def columns_to_gsm(cols: list[str], meta: SeriesMeta, used: set[str]) -> dict[str, str]:
    """Tie table columns to GSM accessions, by routes that cannot be wrong.

    In order: an accession written in the header; the sample's own title; the title with
    pipeline affixes such as ``_counts`` or ``.bam`` stripped from the column; the sample's
    supplementary file name. Order-based pairing is the caller's fallback and is flagged.

    Title matching is what makes multi-organism series usable: GSE291667 holds six E. coli
    and six Klebsiella samples in one series, so counting columns against samples refuses a
    perfectly good table, while the titles match exactly.
    """
    out: dict[str, str] = {}

    def claim(col: str, gsm: str) -> None:
        if gsm not in used and gsm not in out.values() and col not in out:
            out[col] = gsm

    for c in cols:
        m = GSM_RE.search(str(c))
        if m and m.group(0) in meta.samples:
            claim(c, m.group(0))
    if len(out) == len(cols):
        return out

    by_title: dict[str, str] = {}
    for gsm, s in meta.samples.items():
        for fld in ("title", "source"):
            key = _norm_label(s.get(fld, ""))
            if key and key not in by_title:
                by_title[key] = gsm
    for c in cols:
        if c in out:
            continue
        stem = Path(str(c)).name
        for cand in (stem, AFFIX.sub(" ", stem)):
            gsm = by_title.get(_norm_label(cand))
            if gsm:
                claim(c, gsm)
                break
    if out:
        return out
    if out:
        return out
    for c in cols:
        stem = Path(str(c)).name.lower()
        for gsm, s in meta.samples.items():
            if gsm in used or gsm in out.values():
                continue
            for f in s.get("supp", "").split():
                if f and Path(f).name.lower().startswith(stem[:24]) and len(stem) > 6:
                    out[c] = gsm
                    break
    return out


def same_organism(sample_org: str, target: str) -> bool:
    """Is this sample the organism we asked for?

    GEO's [Organism] filter matches at the series level, so a mixed-organism deposit brings
    every sample with it. GSE206047 ("Transcriptional Response to Inducers for E. coli and
    B. subtilis") is 1,120 E. coli and 224 B. subtilis in one series, and without this check
    189 B. subtilis samples land in the E. coli compendium with counts against E. coli gene
    rows, which is nonsense that nothing downstream can detect.

    Compared on genus and species only, so "Escherichia coli K-12" accepts
    "Escherichia coli str. K-12 substr. MG1655". A sample GEO gives no organism for is kept,
    since the series-level filter is then the only evidence either way.
    """
    if not sample_org:
        return True
    want = " ".join(target.lower().replace(".", " ").split()[:2])
    return want in " ".join(sample_org.lower().replace(".", " ").split())


@dataclass
class SeriesResult:
    gse: str
    frame: pd.DataFrame | None = None
    kind: str = ""
    detail: str = ""
    reason: str = ""
    unverified: bool = False
    n_samples: int = 0


def build_series(gse: str, gm: GeneMap, cache: Path, allow_order: bool = True,
                 organism: str | None = None) -> SeriesResult:  # fmt: skip
    """One series into a gene x GSM frame on a log scale, or a recorded reason why not."""
    meta = series_meta(gse)
    if organism:
        dropped = [g for g, s in meta.samples.items() if not same_organism(s["organism"], organism)]
        for g in dropped:
            del meta.samples[g]
        if dropped:
            print(f"    {len(dropped)} sample(s) of another organism excluded", file=sys.stderr)
    if not meta.samples:
        return SeriesResult(
            gse,
            reason="GEO lists no samples here (usually a SuperSeries; its "
            "subseries are searched separately)",
        )
    files = supplementary_files(gse)
    if not files:
        return SeriesResult(gse, reason="no tabular supplementary file")
    cache.mkdir(parents=True, exist_ok=True)
    best: SeriesResult = SeriesResult(gse, reason="no usable gene-level table")
    used: set[str] = set()
    pieces: list[pd.DataFrame] = []
    kinds: set[str] = set()
    unverified = False
    for name, url in files:
        dest = cache / name
        try:
            if not dest.exists():
                size = remote_size(url)
                if size is not None and size > MAX_BYTES:
                    print(f"    {gse}: skipping {name} ({size / 1e6:.0f} MB)", file=sys.stderr)
                    continue
                dest.write_bytes(fetch(url))
            data = dest.read_bytes()
        except Exception as exc:
            print(f"    {gse}: cannot fetch {name}: {type(exc).__name__}", file=sys.stderr)
            continue
        if len(data) > MAX_BYTES:
            continue
        for member, raw in tables_in(name, data):
            if raw is None or raw.empty or raw.shape[1] < 2:
                continue
            df, n_mapped = map_index(raw, gm)
            if df.empty:
                best.reason = f"gene ids not recognised (best {n_mapped} rows)"
                continue
            numeric: dict[str, tuple[pd.Series, str]] = {}
            for c in df.columns:
                v = to_float(df[c])
                if v.notna().sum() < MIN_GENES:
                    continue
                kind, why = column_type(str(c), v, f"{member} {meta.context()}")
                if kind != "reject":
                    numeric[str(c)] = (v, kind)
            if not numeric:
                continue
            # One value type per series, so z-scoring never mixes scales.
            kind = max({k for _, k in numeric.values()},
                       key=lambda k: sum(1 for _, kk in numeric.values() if kk == k))  # fmt: skip
            cols = [c for c, (_, k) in numeric.items() if k == kind]
            mapping = columns_to_gsm(cols, meta, used)
            if not mapping:
                free = [g for g in meta.samples if g not in used]
                if allow_order and len(cols) == len(free) and free:
                    mapping = dict(zip(sorted(cols), sorted(free), strict=True))
                    unverified = True
                else:
                    best.reason = (
                        f"{len(cols)} columns could not be tied to {len(free)} unused samples"
                    )
                    continue
            frame = pd.DataFrame(
                {mapping[c]: _normalize(numeric[c][0], kind) for c in cols if c in mapping}
            )
            frame = frame.loc[:, [c for c in frame.columns if frame[c].notna().sum() >= MIN_GENES]]
            if frame.empty:
                continue
            agg = "sum" if kind == "counts" else "mean"
            frame = frame.groupby(level=0).agg(agg)
            pieces.append(frame)
            kinds.add(kind)
            used.update(frame.columns)
    if not pieces:
        return best
    out = pd.concat(pieces, axis=1)
    out = out.loc[:, ~out.columns.duplicated()]
    return SeriesResult(gse, frame=out, kind="/".join(sorted(kinds)),
                        detail=f"{out.shape[0]} genes", unverified=unverified,
                        n_samples=out.shape[1])  # fmt: skip


def build_compendium(organism: str, genes: Path, out_dir: Path, cache: Path,
                     limit: int | None = None, series: list[str] | None = None,
                     min_samples: int = 2) -> dict:  # fmt: skip
    """Harvest every usable series and write the matrix, sample and series tables.

    Returns a summary dict. Every series that is skipped is written to the series table with
    the reason, so the compendium can be audited without re-running the harvest.
    """
    gm = GeneMap(genes)
    accs = series or search_series(organism)
    if limit:
        accs = accs[:limit]
    out_dir.mkdir(parents=True, exist_ok=True)
    frames: list[pd.DataFrame] = []
    series_rows: list[dict] = []
    sample_rows: list[dict] = []
    for n, gse in enumerate(accs, 1):
        print(f"[{n}/{len(accs)}] {gse}", flush=True)
        try:
            res = build_series(gse, gm, cache / gse, organism=organism)
        except Exception as exc:
            res = SeriesResult(gse, reason=f"{type(exc).__name__}: {exc}")
        if res.frame is None or res.frame.shape[1] < min_samples:
            if res.frame is not None:
                res.reason = f"only {res.frame.shape[1]} usable sample(s)"
            series_rows.append({"series": gse, "used": 0, "samples": 0, "reason": res.reason})
            print(f"    skipped: {res.reason}")
            continue
        meta = series_meta(gse)
        frames.append(res.frame)
        series_rows.append({"series": gse, "used": 1, "samples": res.frame.shape[1],
                            "value_type": res.kind, "genes": res.frame.shape[0],
                            "column_order_unverified": int(res.unverified),
                            "title": meta.title, "reason": ""})  # fmt: skip
        for gsm in res.frame.columns:
            s = meta.samples.get(gsm, {})
            # "gse" rather than "series": the correlate stage centres on this column name
            # (center_by: gse), and the tuberculosis tables already use it, so the three
            # organisms' sample tables stay interchangeable.
            sample_rows.append({"sample": gsm, "gse": gse, "title": s.get("title", ""),
                                "source": s.get("source", ""),
                                "characteristics": (s.get("chars", "") or "").lstrip("; "),
                                "value_type": res.kind,
                                "series_title": meta.title,
                                "column_order_unverified": int(res.unverified)})  # fmt: skip
        print(f"    {res.frame.shape[1]} samples, {res.frame.shape[0]} genes, {res.kind}"
              + ("  [column order unverified]" if res.unverified else ""))  # fmt: skip
    if not frames:
        raise SystemExit("no usable series: nothing written")
    matrix = pd.concat(frames, axis=1).sort_index()
    matrix = matrix.loc[:, ~matrix.columns.duplicated()]
    matrix.index.name = "gene"
    matrix.round(4).to_csv(out_dir / "expression_rnaseq.tsv.gz", sep="\t",
                           compression="gzip")  # fmt: skip
    pd.DataFrame(sample_rows).to_csv(out_dir / "expression_rnaseq_samples.tsv", sep="\t",
                                     index=False)  # fmt: skip
    pd.DataFrame(series_rows).to_csv(out_dir / "expression_rnaseq_series.tsv", sep="\t",
                                     index=False)  # fmt: skip
    used = [r for r in series_rows if r["used"]]
    return {"organism": organism, "series_considered": len(accs), "series_used": len(used),
            "samples": matrix.shape[1], "genes": matrix.shape[0],
            "unverified_series": sum(
                r.get("column_order_unverified", 0) for r in used)}  # fmt: skip
