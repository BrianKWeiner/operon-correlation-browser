"""Build an M. tuberculosis H37Rv RNA-seq expression compendium from processed GEO tables.

Usage:  python -I build_expression_rnaseq.py [--fetch-only | --build-only] [--limit N]
            [--strains {h37rv,extended,extended+bcg}] [--series GSE,...|@FILE]
            [--out-dir DIR] [--exclude-used SAMPLES.tsv ...] [--sample-details]

The options mean the same as in build_expression.py (see there). With --series or
--out-dir the combined dataset is not rewritten.

Stage 1 (fetch) finds every GEO series of M. tuberculosis "expression profiling by high
throughput sequencing" (E-utilities, cached in data/geo_rnaseq/gds_search.json). For each
series it downloads the series matrix files (sample metadata only, for RNA-seq), decides
per sample whether the strain is H37Rv or H37Rv-derived, and only for series with at least
one such sample downloads the processed supplementary tables into
data/geo_rnaseq/GSExxxxx/suppl/. It is resumable. Requests are throttled to at most three
per second and carry tool=ocb (no e-mail, no API key).

Stage 2 (build) reads the downloaded tables as untrusted data: nothing downloaded is
executed; tar, zip and gzip archives are read in memory, never extracted; spreadsheets
are read with openpyxl through pandas. It writes

  data/expression_rnaseq.tsv.gz          gene x GSM, log2 scale, blank = missing
  data/expression_rnaseq_samples.tsv     one row per GSM of an eligible series
  data/expression_rnaseq_series.tsv      one row per GEO series considered
  data/expression_rnaseq_categories.tsv  condition category per used GSM

Processing is deliberately minimal and per sample, like the microarray compendium:
  raw or estimated counts        log2(CPM + 1); samples with < 1e5 assigned reads
                                 (counts on reference genes) are dropped
  CPM, TPM, FPKM, RPKM, RPM      log2(x + 1)
  already log-transformed        unchanged
  DE results (fold change, p)    rejected: not per-sample expression
  type cannot be determined      rejected (never guessed)
Several rows for one gene are summed (counts) or averaged (other types) before the
transform. Library size is the sum over the table's rows that map to reference Rv genes
(protein-coding; rRNA, tRNA, ncRNA and host rows are excluded). Nothing is normalized or
centered across samples; the correlation stage z-scores each gene within each series.

Samples: H37Rv and H37Rv-derived strains only (strain call from build_expression.py;
--strains extended or extended+bcg widens this as described there). A sample whose own
text names no strain is used only if the series text and protocols name H37Rv and no
other strain, it is not clinical material, and any strain value it gives describes a
mutant or construct. Host-only samples and non-abundance libraries (5'-end/TSS mapping,
ChIP, ribosome footprints) are skipped. Array samples of a SuperSeries (no sequencing
library) are labeled 'array sample (not RNA-seq)' and do not count toward the reason
given for a rejected series. A GSM in several series is credited to the smallest one
(subseries before SuperSeries).

Table columns are tied to GSM ids, in this order, by: a GSM accession in the header; an
exact sample label (title, description, characteristics, supplementary file name); the
same after stripping affixes such as '_counts' or '.bam'; a mutual-best fuzzy match of
labels whose numbers agree; a mutual-best match of label tokens; per-sample files
(GSMxxx_*.txt). Failing all of these, when a table holds exactly as many columns as the
series has unmatched samples, all of them eligible, columns are paired with GSMs in
accession order; such samples are marked 'column order (unverified)', titled by their
column header, and categorized from that header and the series text. (The pairing does
not affect correlations, which use all samples of a series alike.) Columns of DE tables
are matched by exact labels only. One value type is used per series, so z-scoring never
mixes scales.

Gene identifiers are matched to work/mtb.genes.tsv: Rv tags (any case, trailing 'c'
optional, RVBD_ prefix), RefSeq RVBD_RS tags (via the NCBI feature table, downloaded
only if a table uses them) and unique gene names from the aliases column; MT (CDC1551)
and custom ids are not mapped. With --strains extended+bcg, M. bovis BCG Pasteur and
AF2122/97 locus tags (BCG_xxxx, BCG_RSxxxxx, Mbxxxx, BQ2027_MBxxxx, BQ2027_RSxxxxx) are
mapped as well, through a map built by bovis_map.py from four GenBank records that are
downloaded into data/annotation/bovis/ the first time a table uses such ids.
Transposed tables (samples as rows) are read too.

Finally the combined dataset (data/expression_combined*.tsv*) is written: the microarray
and RNA-seq matrices side by side, with concatenated sample and category tables.
"""

from __future__ import annotations

import argparse
import csv
import difflib
import gzip
import html
import io
import json
import re
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))  # -I drops the script directory; our own modules only

from build_expression import (  # noqa: E402
    BOVIS,
    DERIVED,
    EXTENDED_MODES,
    H37RV,
    NOT_BOVIS_OR_LAB,
    NOT_LAB_STRAIN,
    OTHER_STRAINS,
    STRAIN_MODES,
    TB_STRAIN,
    bovis_name,
    call_strain,
    lab_strains,
    missing_series,
    series_list,
    tag_key,
    tags_in,
    used_samples,
)  # fmt: skip
from bovis_map import (  # noqa: E402
    RECORDS as BOVIS_RECORDS,
    build_map,
    coverage,
    ensure_records,
    find_bovis_id,
    h37rv_evidence,
    parse_loci,
)  # fmt: skip
from categorize_samples import GENERIC, OTHER, classify  # noqa: E402

DATA = HERE / "data"
RAW = DATA / "geo_rnaseq"
GENES = HERE / "work" / "mtb.genes.tsv"
OUT_MATRIX = DATA / "expression_rnaseq.tsv.gz"
OUT_SAMPLES = DATA / "expression_rnaseq_samples.tsv"
OUT_SERIES = DATA / "expression_rnaseq_series.tsv"
OUT_CATS = DATA / "expression_rnaseq_categories.tsv"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GEO_FTP = "https://ftp.ncbi.nlm.nih.gov/geo/series/"
TERM = (
    '"Mycobacterium tuberculosis"[Organism] AND '
    '"Expression profiling by high throughput sequencing"[DataSet Type] AND gse[Entry Type]'
)
MAX_BYTES = 300 * 1024 * 1024  # per downloaded file
MAX_MEMBER = 300 * 1024 * 1024  # decompressed size of one table
MIN_INTERVAL = 0.34  # seconds between request starts: <= 3 per second
USER_AGENT = "ocb"
MIN_GENES = 1000  # a usable sample column has values for at least this many Rv genes
MIN_READS = 1e5  # a count column with fewer assigned reads is dropped
# Run options set by main(); the defaults reproduce the shipped compendium.
OPTS = {"strains": "h37rv", "series": None, "exclude_used": {}, "sample_details": False}

TABULAR = re.compile(
    r"\.(txt|tsv|csv|tab|xlsx|xls|tabular|counts?|rpkm|fpkm|tpm|diff)(\.gz)?$", re.I
)
NOT_GENE_LEVEL = re.compile(
    r"(\.bam|\.bai|\.sam|\.bw|bigwig|\.wig|\.bed|\.bedgraph|\.gff3?|\.gtf|\.fa|\.fna|"
    r"\.fasta|\.fastq|\.fq|\.vcf|\.mtx|\.h5|\.h5ad|\.rds|\.rdata|\.sra|\.pdf|\.png|\.jpg|"
    r"\.gb|\.gbk|\.json|\.html?|\.loom|\.mev|\.tdf|\.ptt|\.rnt)(\.gz|\.bz2|\.zip)?$",
    re.I,
)

# Series checked by hand. Value: category (str) for condition overrides.
DRUG, STRESS, MUT, TF = (
    "Drugs / antibiotics", "Stress: acid / oxidative / cell envelope",
    "Mutant vs wild type", "TF induction / overexpression",
)  # fmt: skip
INFECT, STARV, CARBON, METAL, GROWTH = (
    "Infection / host", "Starvation / nutrient limitation", "Carbon source / lipids",
    "Metals / iron", "Growth phase / time course",
)  # fmt: skip
SERIES_OVERRIDES: dict[str, str] = {
    "GSE113683": DRUG,  # AX-35 treatment ('infect' only in the summary)
    "GSE168467": DRUG,  # disulfiram
    "GSE280850": DRUG,  # lefamulin
    "GSE310713": DRUG,  # ClpC1-targeting peptides
    "GSE311988": DRUG,  # questiomycin A
    "GSE292332": DRUG,
    "GSE292636": DRUG,
    "GSE292409": DRUG,  # antibiotic exposure panels
    "GSE292408": DRUG,  # proton pump inhibitors
    "GSE159080": DRUG,  # cytochrome bd inhibition
    "GSE116859": CARBON,  # glucose, L-lactate, pyruvate ('uv' matched pyruvate)
    "GSE195959": MUT,  # inducible knockdown of serine/threonine kinases
    "GSE126286": MUT,  # CRISPRi depletion of degradosome components
    "GSE235293": MUT,  # hbhA knockout
    "GSE309365": MUT,  # CRISPRi depletion of cca
    "GSE214266": METAL,  # calcium
    "GSE183469": STARV,  # phosphate limitation
    "GSE267532": STARV,  # chemically induced alanine auxotrophy
    "GSE228998": INFECT,  # human alveolar lining fluid
    "GSE123267": INFECT,  # intra-phagosomal populations
    "GSE147345": GROWTH,  # cell-cycle time course in a synchronized dnaA mutant
}
# Series excluded by hand, with the reason (strain or content found on reading GEO).
SERIES_EXCLUDE: dict[str, str] = {
    "GSE74323": "values do not track gene identity (gene means uncorrelated with the compendium)",
}
# Series whose table columns follow the GEO sample order although some samples are of
# other strains (checked by hand: a second header row names the strain of each column).
ORDER_VERIFIED = {"GSE67670"}
# Series where generic keyword matches fall back to the series theme.
SERIES_DEFAULT: dict[str, str] = {
    "GSE161190": STRESS,  # AosR regulon under oxidative stress
}

# --------------------------------------------------------------------------- fetching

_last_request = [0.0]


def http_get(url: str, dest: Path | None = None, max_bytes: int = MAX_BYTES) -> bytes | None:
    """GET with throttle and retries; None on 404. Writes to dest (via .part) when given."""
    for attempt in range(5):
        wait = _last_request[0] + MIN_INTERVAL - time.monotonic()
        if wait > 0:
            time.sleep(wait)
        _last_request[0] = time.monotonic()
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=300) as resp:
                size = resp.headers.get("Content-Length")
                if size and int(size) > max_bytes:
                    raise ValueError(f"too large ({int(size)} bytes)")
                if dest is None:
                    return resp.read(max_bytes + 1)
                part = dest.with_name(dest.name + ".part")
                part.parent.mkdir(parents=True, exist_ok=True)
                n = 0
                with open(part, "wb") as fh:
                    while chunk := resp.read(1 << 20):
                        n += len(chunk)
                        if n > max_bytes:
                            fh.close()
                            part.unlink()
                            raise ValueError("too large (stream)")
                        fh.write(chunk)
                part.rename(dest)
                return b""
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if attempt == 4:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            if attempt == 4:
                raise
            print(f"  retry {url}: {e}", file=sys.stderr)
        time.sleep(3 * (attempt + 1))
    return None


def eutil(name: str, **params) -> dict:
    params.update(db="gds", retmode="json", tool="ocb")
    return json.loads(http_get(EUTILS + name + ".fcgi?" + urllib.parse.urlencode(params)))


def search_series() -> dict:
    """{uid: esummary record}; cached in RAW/gds_search.json."""
    cache = RAW / "gds_search.json"
    if cache.exists():
        return json.loads(cache.read_text())["summaries"]
    res = eutil("esearch", term=TERM, retmax=5000)["esearchresult"]
    ids = res["idlist"]
    summaries: dict = {}
    for i in range(0, len(ids), 100):
        batch = eutil("esummary", id=",".join(ids[i : i + 100]))["result"]
        for uid in batch.get("uids", []):
            summaries[uid] = batch[uid]
    RAW.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps({"term": TERM, "date": time.strftime("%Y-%m-%d"),
                                 "count": res["count"], "summaries": summaries}))  # fmt: skip
    return summaries


def series_dir_url(gse: str) -> str:
    stub = gse[:-3] + "nnn" if len(gse) > 6 else "GSEnnn"
    return f"{GEO_FTP}{stub}/{gse}/"


SIZE_RE = re.compile(r"^\s*(\d{4}-\d\d-\d\d \d\d:\d\d)\s+([\d.]+[KMG]?|-)\s*$")


def parse_listing(text: str) -> list[tuple[str, int]]:
    """(name, approximate size in bytes) from an NCBI https directory listing."""
    out = []
    for m in re.finditer(r'<a href="([^"?/][^"]*)">[^<]*</a>([^\n<]*)', text):
        name = html.unescape(m.group(1))
        if name.endswith("/"):
            continue
        sm = SIZE_RE.match(m.group(2))
        size = -1
        if sm and sm.group(2) != "-":
            s = sm.group(2)
            mult = {"K": 1024, "M": 1024**2, "G": 1024**3}.get(s[-1], 1)
            size = int(float(s.rstrip("KMG")) * mult)
        out.append((name, size))
    return out


def cached_listing(url: str, cache: Path) -> list[tuple[str, int]] | None:
    if not cache.exists():
        body = http_get(url)
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_bytes(body or b"")
    text = cache.read_text(errors="replace")
    return parse_listing(text) if text else None


def tar_members(filelist: str | None, archive: str) -> list[str]:
    """Member names of one archive from GEO's filelist.txt (Archive/File rows)."""
    out = []
    for line in (filelist or "").splitlines()[1:]:
        parts = line.split("\t")
        if len(parts) >= 2 and parts[0] == "File":
            out.append(parts[1])
    return out


def choose_suppl(listing, filelist) -> list[tuple[str, int, str]]:
    """For each supplementary file: (name, size, 'download' or a skip reason)."""
    out = []
    for name, size in listing:
        low = name.lower()
        if low == "filelist.txt" or "readme" in low:
            out.append((name, size, "skip: index/readme"))
        elif size > MAX_BYTES:
            out.append((name, size, "skip: larger than 300 MB"))
        elif low.endswith(".tar"):
            members = tar_members(filelist, name)
            if members and not any(TABULAR.search(m) for m in members):
                out.append((name, size, "skip: archive holds no tabular files"))
            else:
                out.append((name, size, "download"))
        elif low.endswith((".zip", ".tar.gz", ".tgz")):
            out.append((name, size, "download"))
        elif NOT_GENE_LEVEL.search(low):
            out.append((name, size, "skip: not a gene-level table"))
        elif TABULAR.search(low):
            out.append((name, size, "download"))
        else:
            out.append((name, size, "skip: not a tabular file"))
    return out


def fetch_meta(gse: str) -> None:
    """Series matrix files (sample metadata) for one series."""
    d = RAW / gse
    if (d / ".meta").exists():
        return
    base = series_dir_url(gse)
    for name, size in cached_listing(base + "matrix/", d / "matrix_index.html") or []:
        if name.endswith("_series_matrix.txt.gz") and not (d / "matrix" / name).exists():
            if size <= MAX_BYTES:
                http_get(base + "matrix/" + name, d / "matrix" / name)
    (d / ".meta").write_text("")


def fetch_suppl(gse: str) -> None:
    d = RAW / gse
    if (d / ".done").exists():
        return
    base = series_dir_url(gse)
    slist = cached_listing(base + "suppl/", d / "suppl_index.html") or []
    filelist = None
    if any(n == "filelist.txt" for n, _ in slist):
        fl = d / "filelist.txt"
        if not fl.exists():
            http_get(base + "suppl/filelist.txt", fl)
        filelist = fl.read_text(errors="replace") if fl.exists() else None
    for name, _size, action in choose_suppl(slist, filelist):
        dest = d / "suppl" / name
        if action == "download" and not dest.exists():
            try:
                http_get(base + "suppl/" + urllib.parse.quote(name), dest)
            except ValueError as e:
                print(f"  {gse} {name}: {e}", file=sys.stderr)
    (d / ".done").write_text("")


# --------------------------------------------------------------------------- metadata


def parse_series_matrix(path: Path) -> dict[str, list[list[str]]]:
    """All '!' header rows of a series matrix: key -> list of rows (values per sample)."""
    meta: dict[str, list[list[str]]] = {}
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!"):
                continue
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            meta.setdefault(parts[0][1:], []).append(parts[1:])
    return meta


def series_metadata(gse: str) -> tuple[dict[str, str], list[dict]]:
    """Series text and one dict per sample (gsm, gpl, title, texts...) over all matrix files."""
    series: dict[str, str] = {}
    samples: dict[str, dict] = {}
    for path in sorted((RAW / gse / "matrix").glob("*_series_matrix.txt.gz")):
        meta = parse_series_matrix(path)
        for k in ("Series_title", "Series_summary", "Series_overall_design"):
            if k in meta and k not in series:
                series[k] = " ".join(" ".join(r) for r in meta[k])
        gsms = meta.get("Sample_geo_accession", [[]])[0]
        for i, gsm in enumerate(gsms):

            def get(prefix: str, sep: str = " | ") -> str:
                vals = []
                for k, rows in meta.items():
                    if k.startswith(prefix):
                        vals += [r[i] for r in rows if i < len(r) and r[i]]
                return sep.join(vals)

            samples.setdefault(gsm, {
                "gsm": gsm,
                "gpl": get("Sample_platform_id"),
                "title": get("Sample_title"),
                "organism": get("Sample_organism"),
                "source": get("Sample_source_name"),
                "characteristics": get("Sample_characteristics"),
                "description": get("Sample_description"),
                "treatment": get("Sample_treatment_protocol"),
                "growth": get("Sample_growth_protocol"),
                "molecule": get("Sample_molecule"),
                "library_strategy": get("Sample_library_strategy"),
                "type": get("Sample_type"),
                "relation": get("Sample_relation"),
                "suppl": get("Sample_supplementary_file"),
                "data_processing": get("Sample_data_processing"),
            })  # fmt: skip
    return series, list(samples.values())


# Libraries that are not whole-transcript abundance: 5'-end/TSS mapping, ChIP, footprints.
NOT_EXPRESSION = re.compile(
    r"5'.?end mapping|5' ?end library|\bTSS\b|transcription start site|ChIP|Term-?seq|"
    r"ribosome profil|Ribo-?seq|footprint|\bCappable|\bdRNA|SEnd-?seq",
    re.I,
)


CLINICAL = re.compile(r"clinical|patient|sputum|isolate|lineage|human lung|tissue source", re.I)
# Samples of a SuperSeries that have no sequencing library (Sample_type RNA, no library
# strategy) are microarray hybridizations: labeled, and left out of the majority reason.
ARRAY_SAMPLE = "array sample (not RNA-seq)"


def is_array_sample(s: dict) -> bool:
    return not s.get("library_strategy") and s.get("type", "").upper() not in ("", "SRA")


def majority_reason(reasons: list[str], default: str) -> str:
    """Most common reason, not counting array samples; default when nothing else is left."""
    c = Counter(r for r in reasons if r != ARRAY_SAMPLE)
    return c.most_common(1)[0][0] if c else default


def resolve_unknown(samples: list[dict], series: dict, stext: str) -> None:
    """Decide samples whose own text names no strain (call 'unknown').

    Such a sample is used only when the series text and protocols name H37Rv (or an
    H37Rv auxotroph) and no other strain, the sample is not clinical material, and,
    any strain value it does give describes a mutant, clone or construct rather than
    another strain (e.g. 'H112', a clinical isolate). With --strains extended, series
    text naming CDC1551, Erdman or H37Ra (and no non-laboratory strain) counts as well;
    with extended+bcg, so does series text naming M. bovis or BCG and no strain of
    M. tuberculosis (the call then names the BCG strain, e.g. 'BCG Pasteur').
    """
    ext = " ".join([stext, series.get("Series_overall_design", "")] +
                   [x["growth"] + " " + x["treatment"] + " " + x["data_processing"]
                    for x in samples[:50]])  # fmt: skip
    names_rv = bool(H37RV.search(ext)) or "6206" in ext or "6230" in ext
    names_other = bool(OTHER_STRAINS.search(ext))
    accepted = "H37Rv"
    extended = OPTS["strains"] in EXTENDED_MODES
    if extended and (lab := lab_strains(ext)) and not NOT_LAB_STRAIN.search(ext):
        names_other = False
        accepted = " or ".join((["H37Rv"] if names_rv else []) + lab)
        names_rv = True
    elif (OPTS["strains"] == "extended+bcg" and BOVIS.search(ext) and not TB_STRAIN.search(ext)
          and not NOT_BOVIS_OR_LAB.search(ext)):  # fmt: skip
        names_other, names_rv, accepted = False, True, bovis_name(ext)
    for x in samples:
        lab_call = extended and x["strain_ok"] and x["strain_call"].endswith("(series description)")
        if x["strain_call"] not in ("unknown", "H37Rv (series description)") and not lab_call:
            continue
        own = " | ".join([x["title"], x["source"], x["characteristics"]])
        m = re.search(r"strain[^:|]*:\s*([^|]+)", x["characteristics"], re.I)
        if CLINICAL.search(own):
            x["strain_call"], x["strain_ok"] = "other (clinical material)", False
        elif not names_rv or names_other:
            x["strain_call"], x["strain_ok"] = "not stated", False
        elif (
            m
            and not DERIVED.search(own)
            and not re.search(
                r"control|wild|\bwt\b|parent|depleted|knock|sgrna|crispr|vector|clone|resistant|"
                r"mutant|strain$|6206|6230|7000|6020|7902",
                m.group(1).strip(),
                re.I,
            )
        ):
            x["strain_call"], x["strain_ok"] = f"other ({m.group(1).strip()[:30]})", False
        else:
            x["strain_call"], x["strain_ok"] = f"{accepted} (series protocols)", True


def strain_of(s: dict, series_text: str) -> tuple[str, bool]:
    text = " | ".join([s["title"], s["organism"], s["source"], s["characteristics"]])
    own = " | ".join([s["title"], s["source"], s["characteristics"]])
    return call_strain(text, series_text, OPTS["strains"], own=own, organism=s["organism"])


def is_eligible_series(gse: str, rec: dict) -> tuple[bool, str, list[dict], dict]:
    series, samples = series_metadata(gse)
    stext = " ".join([rec.get("title", ""), rec.get("summary", ""), series.get("Series_title", ""),
                      series.get("Series_summary", "")])  # fmt: skip
    if not samples:
        return False, "no series matrix", samples, series
    calls = [strain_of(s, stext) for s in samples]
    for s, (c, ok) in zip(samples, calls, strict=True):
        s["strain_call"], s["strain_ok"] = c, ok
        if NOT_EXPRESSION.search(" | ".join([s["title"], s["description"], s["library_strategy"],
                                             s["characteristics"]])):  # fmt: skip
            s["strain_call"], s["strain_ok"] = "not an expression library", False
        org = s["organism"].lower()
        if "mycobacterium tuberculosis" not in org and not (
            OPTS["strains"] == "extended+bcg" and "mycobacterium bovis" in org
        ):
            s["strain_call"], s["strain_ok"] = "host only", False
        if is_array_sample(s):
            s["strain_call"], s["strain_ok"] = ARRAY_SAMPLE, False
    resolve_unknown(samples, series, stext)
    if gse in SERIES_EXCLUDE:
        return False, SERIES_EXCLUDE[gse], samples, series
    if not any(s["strain_ok"] for s in samples):
        why = majority_reason([s["strain_call"] for s in samples], ARRAY_SAMPLE)
        what = "H37Rv" if OPTS["strains"] == "h37rv" else "accepted"
        return False, f"no {what} sample (strain: {why})", samples, series
    return True, "", samples, series


# --------------------------------------------------------------------------- gene ids

RS_RE = re.compile(r"(?<![A-Za-z0-9])RVBD_RS(\d{5})(?![0-9])", re.I)
RVBD_RE = re.compile(r"(?<![A-Za-z0-9])RVBD_?(\d{4})([A-Za-z]{0,2})(?![A-Za-z0-9])", re.I)
FEATURE_TABLE = DATA / "geo_rnaseq" / "GCF_000195955.2_feature_table.txt.gz"
BOVIS_CACHE = DATA / "annotation" / "bovis"  # BCG and M. bovis GenBank records (bovis_map.py)
H37RV_GENBANK = DATA / "NC_000962.3.gbk.gz"  # from fetch_data.py
FEATURE_URL = ("https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/195/955/GCF_000195955.2_ASM19595v2/"
               "GCF_000195955.2_ASM19595v2_feature_table.txt.gz")  # fmt: skip


class GeneMapper:
    """Map identifiers found in deposited tables to reference Rv tags."""

    def __init__(self) -> None:
        ref = pd.read_csv(GENES, sep="\t", dtype=str)
        ref = ref[ref["replicon"] == ref["replicon"].iloc[0]]
        self.ids = list(ref["id"])
        self.key: dict[str, str] = {}
        for gid in self.ids:
            t = tags_in(gid)
            if len(t) == 1:
                self.key[t.pop()] = gid
        # number -> ids, for tags whose letter suffix differs from the reference
        self.by_number: dict[str, list[str]] = {}
        for k, gid in self.key.items():
            self.by_number.setdefault(k[2:6], []).append(gid)
        names: dict[str, set[str]] = {}
        for gid, name, al in zip(ref["id"], ref["name"].fillna(""), ref["aliases"].fillna(""),
                                 strict=True):  # fmt: skip
            for a in {name, *al.split(";")}:
                a = a.strip()
                if a and not tags_in(a):
                    names.setdefault(a.lower(), set()).add(gid)
        self.names = {a: next(iter(g)) for a, g in names.items() if len(g) == 1}
        self.rs: dict[str, str] = {}
        self.bovis: dict[str, str] | None = None
        self.cache: dict[str, str | None] = {}
        self.used_kinds: Counter = Counter()

    def load_rs(self) -> None:
        """RefSeq RVBD_RS tags -> Rv tags from the NCBI feature table (one small download)."""
        if self.rs:
            return
        if not FEATURE_TABLE.exists():
            http_get(FEATURE_URL, FEATURE_TABLE)
        with gzip.open(FEATURE_TABLE, "rt") as fh:
            for row in csv.reader(fh, delimiter="\t"):
                if len(row) > 19 and row[0] == "gene":
                    rs, attrs = row[16], row[19]
                    m = re.search(r"old_locus_tag=([^;\s]+)", attrs)
                    if rs and m:
                        t = tags_in(m.group(1))
                        if len(t) == 1 and (gid := self.key.get(t.pop())):
                            self.rs[rs.upper()] = gid

    def load_bovis(self) -> None:
        """BCG and M. bovis locus tags -> Rv tags (bovis_map.py); built on first use."""
        if self.bovis is not None:
            return
        paths = ensure_records(BOVIS_CACHE, lambda url: http_get(url))
        ref = h37rv_evidence(H37RV_GENBANK, self.tag, self.names)
        self.bovis, rows = build_map(parse_loci(paths), self.tag, ref)
        with open(BOVIS_CACHE / "bovis_rv_map.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["tags", "rv", "evidence"])
            w.writerows([r["tags"], r["rv"], r["evidence"]] for r in rows)
        print(
            "BCG/M. bovis -> Rv map from "
            + ", ".join(a for a, _ in BOVIS_RECORDS)
            + ":\n"
            + coverage(rows, len(self.ids)),
            file=sys.stderr,
        )

    def tag(self, raw: str) -> str | None:
        t = tags_in(raw)
        if not t:
            t = {tag_key(d, s) for d, s in RVBD_RE.findall(raw)
                 if not (len(s) == 2 and s[1] not in "cC")}  # fmt: skip
        if len(t) != 1:
            return None
        k = t.pop()
        if k in self.key:
            return self.key[k]
        cands = self.by_number.get(k[2:6], [])
        return cands[0] if len(cands) == 1 else None

    def __call__(self, raw) -> str | None:
        if not isinstance(raw, str):
            raw = "" if raw is None or (isinstance(raw, float) and np.isnan(raw)) else str(raw)
        raw = raw.strip()
        if raw in self.cache:
            return self.cache[raw]
        out, kind = self.tag(raw), "Rv"
        if out is None and (m := RS_RE.search(raw)):
            self.load_rs()
            out, kind = self.rs.get(f"RVBD_RS{m.group(1)}"), "RS"
        if out is None and OPTS["strains"] == "extended+bcg" and (k := find_bovis_id(raw)):
            self.load_bovis()
            out, kind = self.bovis.get(k), "bovis"
        if out is None:
            bare = re.sub(r"^(gene|cds|rna|transcript)[-:]", "", raw, flags=re.I)
            out, kind = self.names.get(bare.lower()), "name"
        self.cache[raw] = out
        return out


# --------------------------------------------------------------------------- reading tables


def open_tables(path: Path) -> list[tuple[str, bytes]]:
    """(member name, bytes) of every tabular file in a download; archives read in memory."""
    low = path.name.lower()
    out: list[tuple[str, bytes]] = []

    def add(name: str, data: bytes) -> None:
        nlow = name.lower()
        if nlow.endswith(".gz"):
            try:
                with gzip.open(io.BytesIO(data)) as g:
                    data = g.read(MAX_MEMBER + 1)
            except OSError:
                return
            name, nlow = name[:-3], nlow[:-3]
        if nlow.endswith((".tar", ".tgz")) or nlow.endswith(".tar.gz"):
            for n, d in read_tar(io.BytesIO(data)):
                add(n, d)
        elif nlow.endswith(".zip"):
            for n, d in read_zip(io.BytesIO(data)):
                add(n, d)
        elif NOT_GENE_LEVEL.search(nlow) or "readme" in nlow:
            return
        elif len(data) <= MAX_MEMBER:
            out.append((name, data))

    if low.endswith(".tar") or low.endswith((".tar.gz", ".tgz")):
        with open(path, "rb") as fh:
            for n, d in read_tar(fh):
                add(n, d)
    elif low.endswith(".zip"):
        with open(path, "rb") as fh:
            for n, d in read_zip(fh):
                add(n, d)
    else:
        add(path.name, path.read_bytes())
    return out


def read_tar(fh) -> list[tuple[str, bytes]]:
    out = []
    try:
        with tarfile.open(fileobj=fh, mode="r:*") as tf:
            for m in tf:
                if m.isfile() and m.size <= MAX_MEMBER and not NOT_GENE_LEVEL.search(m.name):
                    f = tf.extractfile(m)  # file object in memory; nothing written to disk
                    if f is not None:
                        out.append((Path(m.name).name, f.read()))
    except (tarfile.TarError, OSError, EOFError):
        pass
    return out


def read_zip(fh) -> list[tuple[str, bytes]]:
    out = []
    try:
        with zipfile.ZipFile(fh) as zf:
            for info in zf.infolist():
                if (not info.is_dir() and info.file_size <= MAX_MEMBER
                        and not info.filename.startswith("__MACOSX")
                        and not NOT_GENE_LEVEL.search(info.filename)):  # fmt: skip
                    out.append((Path(info.filename).name, zf.read(info)))
    except (zipfile.BadZipFile, OSError, NotImplementedError):
        pass
    return out


def to_frames(name: str, data: bytes) -> list[tuple[str, pd.DataFrame]]:
    """Raw string cells (no header inference) of one table, or of each sheet."""
    if data[:4] == b"PK\x03\x04":  # by content, not name: some '.xls' files are plain text
        try:
            sheets = pd.read_excel(io.BytesIO(data), sheet_name=None, header=None, dtype=str,
                                   engine="openpyxl")  # fmt: skip
        except Exception:  # noqa: BLE001  malformed spreadsheet
            return []
        return [(f"{name}[{s}]", df) for s, df in sheets.items()]
    if data[:8] == b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1":
        try:
            sheets = pd.read_excel(io.BytesIO(data), sheet_name=None, header=None, dtype=str,
                                   engine="xlrd")  # fmt: skip
        except Exception:  # noqa: BLE001
            return []
        return [(f"{name}[{s}]", df) for s, df in sheets.items()]
    text = data.decode("utf-8", errors="replace").lstrip("﻿")
    lines = [ln for ln in text.splitlines()[:200] if ln.strip() and not ln.startswith("#")]
    if not lines:
        return []
    seps = {sep: sum(ln.count(sep) for ln in lines) for sep in ("\t", ",", ";")}
    sep = max(seps, key=seps.get)
    if seps[sep] == 0:
        sep = r"\s+"
    if sep == r"\s+":
        ncol = max(len(ln.split()) for ln in lines)
    else:
        ncol = max(len(next(csv.reader([ln], delimiter=sep))) for ln in lines)
    try:
        df = pd.read_csv(io.StringIO(text), sep=sep, header=None, dtype=str, comment=None,
                         names=list(range(ncol)),
                         engine="python" if sep == r"\s+" else "c", on_bad_lines="skip",
                         quotechar='"', skip_blank_lines=True)  # fmt: skip
    except Exception:  # noqa: BLE001
        return []
    return [(name, df)]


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
    r"count|reads|numreads|raw|htseq|featurecount|\bnum\b|expected_count|"
    r"\bmapped\b|tally",
    re.I,
)
NORM_WORD = re.compile(
    r"tpm|fpkm|rpkm|cpm|rpm|\brpk\b|normali[sz]ed|norm\b|abundance|"
    r"\bfpk|nrpkm|vst|rlog",
    re.I,
)
LOG_WORD = re.compile(r"\blog|log2|log10|vst|rlog|voom", re.I)


def to_float(series: pd.Series) -> pd.Series:
    s = series.astype(str).str.strip().str.replace(",", ".", regex=False)
    s = s.where(~s.str.fullmatch(r"(?i)na|nan|null|none|-|#n/a|inf|-inf|"), None)
    return pd.to_numeric(s, errors="coerce")


def interpret(df: pd.DataFrame, mapper: GeneMapper) -> dict | None:
    """Like interpret_once, trying the transposed table (samples as rows) as well."""
    info = interpret_once(df, mapper)
    if info is None and df.shape[1] >= MIN_GENES and df.shape[0] < MIN_GENES:
        t = df.T.reset_index(drop=True)
        t.columns = range(t.shape[1])
        info = interpret_once(t, mapper)
        if info:
            info["transposed"] = True
    return info


def interpret_once(df: pd.DataFrame, mapper: GeneMapper) -> dict | None:
    """Locate the gene id column, header row and numeric value columns of a raw table."""
    if df.shape[0] < MIN_GENES or df.shape[1] < 2 or df.shape[0] > 100_000:
        return None  # too few rows for a gene table, or per-base coverage
    best = None
    for c in df.columns[:6]:
        mapped = df[c].map(mapper)
        n = int(mapped.notna().sum())
        if best is None or n > best[1]:
            best = (c, n, mapped)
    if best is None or best[1] < MIN_GENES:
        return None
    idc, n_mapped, mapped = best
    rows = mapped.notna().to_numpy()
    first = int(np.argmax(rows))
    header = [""] * df.shape[1]
    # header row: the last row above the first gene row with a non-numeric cell
    for r in range(first):  # topmost qualifying row (multi-row headers: the first one)
        vals = ["" if pd.isna(v) else str(v).strip() for v in df.iloc[r]]
        others = [v for j, v in enumerate(vals) if df.columns[j] != idc and v]
        if others and sum(to_float(pd.Series(others)).isna()) >= max(1, len(others) // 2):
            header = vals
            break
    # R write.table style: header has one cell fewer than the data rows
    if header and header[-1] == "" and header[0] != "" and idc == 0:
        nonempty = [h for h in header if h]
        if len(nonempty) == df.shape[1] - 1:
            header = [""] + nonempty
    genes = mapped[rows]
    body = df[rows]
    # keep the gene-level rows only; htseq '__no_feature' etc. are dropped by mapping
    cols = []
    for j, c in enumerate(df.columns):
        if c == idc:
            continue
        v = to_float(body[c])
        if v.notna().mean() < 0.8:
            continue
        name = header[j] if j < len(header) else ""
        cols.append(
            {"col": c, "name": name, "values": pd.Series(v.to_numpy(), index=genes.to_numpy())}
        )
    if not cols:
        return None
    return {"id_col": idc, "n_rows": int(rows.sum()), "header": header, "cols": cols,
            "id_example": str(df[idc][rows].iloc[0])}  # fmt: skip


REF_POS: pd.Series | None = None
REF_LEN: pd.Series | None = None


def looks_like_annotation(v: pd.Series) -> bool:
    """Gene start/end coordinates or gene lengths, recognized by agreeing with the reference."""
    global REF_POS, REF_LEN
    if REF_POS is None:
        ref = pd.read_csv(GENES, sep="\t", dtype={"id": str})
        ref = ref.drop_duplicates("id").set_index("id")
        REF_POS = ref["start"].astype(float)
        REF_LEN = (ref["end"] - ref["start"]).abs().astype(float) + 1
    w = v.groupby(level=0).first()
    for ref in (REF_POS, REF_LEN):
        a, b = w.align(ref, join="inner")
        ok = a.notna() & b.notna()
        if ok.sum() > 100 and a[ok].rank().corr(b[ok].rank()) > 0.9:
            return True
    return False


def column_type(name: str, v: pd.Series, context: str) -> tuple[str, str]:
    """('counts'|'linear'|'log'|'reject', detail) for one numeric column.

    name is the column header; context is the file name plus the series' data
    processing text, used only when the header and the numbers do not settle it.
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
    if looks_like_annotation(v):
        return "reject", "coordinate or gene-length column"
    neg = (x < 0).mean()
    integer = np.all(np.abs(x - np.round(x)) < 1e-9)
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
            return "log", "log values (header/protocol says log)"
    if mx <= 22 and med < 16:
        if NORM_WORD.search(name) and not LOG_WORD.search(hint) and mx > 15:
            return "linear", "normalized (small range)"
        return "log", f"values <= {mx:.3g}: read as log scale"
    if COUNT_WORD.search(name) and not NORM_WORD.search(name):
        return "counts", "estimated (non-integer) counts"
    return "linear", "normalized linear values (TPM/FPKM/RPKM/CPM or normalized counts)"


# --------------------------------------------------------------------------- matching columns to GSMs

GSM_RE = re.compile(r"GSM\d{5,8}")
AFFIX = re.compile(
    r"(_|\b)(raw|counts?|reads|read_?counts?|numreads|expected_?count|tpm|fpkm|rpkm|cpm|rpm|"
    r"norm(alized)?|bam|sorted|sam|htseq|featurecounts|mapped|unique|uniq|trimmed|fastq|fq|"
    r"txt|tsv|csv|gz|out|tab|aligned|sortedbycoord|dedup|filtered|bowtie2?|bwa|star|"
    r"r1|r2|sequence|rnaseq|rna_seq|library)(_|\b)",
    re.I,
)


def norm(s: str) -> str:
    return re.sub(r"[^a-z0-9]", "", s.lower())


def strip_affixes(s: str) -> str:
    s = Path(s).name if "/" in s else s
    s = re.sub(r"\.(bam|sam|txt|tsv|csv|gz|out|counts?|tab)$", "", s, flags=re.I)
    prev = None
    while prev != s:
        prev, s = s, AFFIX.sub("_", s).strip("_. -")
    return norm(s)


def tokens(s: str) -> list[str]:
    """Lower-case letter runs and integer-valued digit runs ('CONT01' -> cont, 1)."""
    s = re.sub(r"\.(fastq|fq|bam|sam)(\.gz)?$", "", s, flags=re.I)
    s = re.sub(r"_S\d+(_L\d{3})?(_R[12])?(_\d{3})?$|_L\d{3}(_R[12])?(_\d{3})?$", "", s)
    out = []
    for t in re.findall(r"[A-Za-z]+|\d+", s):
        out.append(str(int(t)) if t.isdigit() else t.lower())
    return [t for t in out if t not in {"rep", "sample", "replicate", "rna", "seq", "mtb",
                                        "fastq", "gz", "bam", "l", "s", "r"}]  # fmt: skip


def sample_labels(s: dict) -> set[str]:
    labels = {s["title"], s["source"]}
    for field in ("description", "characteristics"):
        for part in re.split(r"\s*\|\s*|;\s*", s[field]):
            labels.add(part)
            if ":" in part:
                labels.add(part.split(":", 1)[1])
    for f in s["suppl"].split(" | "):
        if f and f != "NONE":
            base = Path(f).name
            labels.add(re.sub(r"^GSM\d+_", "", base))
    return {lab.strip() for lab in labels if lab and len(norm(lab)) >= 2}


class Matcher:
    def __init__(self, samples: list[dict], gse: str = "") -> None:
        self.gse = gse
        self.ok = {s["gsm"]: bool(s.get("strain_ok")) for s in samples}
        self.gsms = {s["gsm"] for s in samples}
        self.exact: dict[str, set[str]] = {}
        self.loose: dict[str, set[str]] = {}
        self.titles = {s["gsm"]: s["title"] for s in samples}
        self.raw_labels = {s["gsm"]: sample_labels(s) for s in samples}
        self.by_gsm = {s["gsm"]: {strip_affixes(lab) for lab in sample_labels(s)} - {""}
                       for s in samples}  # fmt: skip
        for s in samples:
            for lab in sample_labels(s):
                self.exact.setdefault(norm(lab), set()).add(s["gsm"])
                if k := strip_affixes(lab):
                    self.loose.setdefault(k, set()).add(s["gsm"])

    def __call__(self, name: str, file_gsm: str | None) -> tuple[str | None, str]:
        m = GSM_RE.findall(name)
        if len(set(m)) == 1 and m[0] in self.gsms:
            return m[0], "gsm id in header"
        if (g := self.exact.get(norm(name))) and len(g) == 1:
            return next(iter(g)), "label"
        k = strip_affixes(name)
        if k and (g := self.loose.get(k)) and len(g) == 1:
            return next(iter(g)), "label (affixes stripped)"
        if file_gsm in self.gsms:
            return file_gsm, "per-sample file"
        return None, "no unique sample label"

    def fuzzy(self, name: str, gsms: list[str]) -> list[float]:
        """Similarity of a header to each candidate sample's best label."""
        h = strip_affixes(name)
        hd = re.findall(r"\d+", h)
        out = []
        for g in gsms:
            best = 0.0
            for lab in self.by_gsm[g]:
                if re.findall(r"\d+", lab) != hd:
                    continue  # replicate and time numbers must agree exactly
                best = max(best, difflib.SequenceMatcher(None, h, lab).ratio())
            out.append(best)
        return out

    def token_score(self, name: str, gsms: list[str]) -> list[float]:
        """Fraction of a sample label's tokens found in the header (best label)."""
        h = Counter(tokens(name))
        out = []
        for g in gsms:
            best = 0.0
            for lab in self.raw_labels[g]:
                t = Counter(tokens(lab))
                n = sum(t.values())
                if n >= 2:
                    best = max(best, sum((t & h).values()) / n)
            out.append(best)
        return out

    def match_table(self, names: list[str], file_gsm: str | None, taken: set[str],
                    loose: bool = True):  # fmt: skip
        """GSM (or None) and method for each column of one table and value type."""
        res = [self(n or "", file_gsm if len(names) == 1 else None) for n in names]
        res = [(g, how) if g and g not in taken else (None, how) for g, how in res]
        assigned = {g for g, _ in res if g}
        if len(assigned) < sum(1 for g, _ in res if g):  # two columns claim one sample
            dup = Counter(g for g, _ in res if g)
            res = [(g, h) if g and dup[g] == 1 else (None, "label shared by columns")
                   for g, h in res]  # fmt: skip
            assigned = {g for g, _ in res if g}
        free = [g for g in sorted(self.gsms) if g not in assigned and g not in taken]
        todo = [i for i, (g, _) in enumerate(res) if g is None]
        if todo and free and loose:  # not in DE tables: their value columns are group means
            scores = np.array([self.fuzzy(names[i] or "", free) for i in todo])
            for a, i in enumerate(todo):
                b = int(np.argmax(scores[a]))
                sc = scores[a, b]
                second = np.partition(scores[a], -2)[-2] if len(free) > 1 else 0
                if sc >= 0.6 and sc - second >= 0.1 and int(np.argmax(scores[:, b])) == a:
                    res[i] = (free[b], "label (fuzzy)")
            assigned = {g for g, _ in res if g}
            free = [g for g in free if g not in assigned]
            todo = [i for i, (g, _) in enumerate(res) if g is None]
            if todo and free:
                scores = np.array([self.token_score(names[i] or "", free) for i in todo])
                for a, i in enumerate(todo):
                    b = int(np.argmax(scores[a]))
                    sc = scores[a, b]
                    second = np.partition(scores[a], -2)[-2] if len(free) > 1 else 0
                    if (
                        sc >= 0.75
                        and sc - second >= 0.2
                        and int(np.argmax(scores[:, b])) == a
                        and (scores[:, b] >= sc - 0.0).sum() == 1
                    ):
                        res[i] = (free[b], "label tokens")
                assigned = {g for g, _ in res if g}
                free = [g for g in free if g not in assigned]
                todo = [i for i, (g, _) in enumerate(res) if g is None]
            mixed = any(not self.ok.get(g, False) for g in free) and self.gse not in ORDER_VERIFIED
            if todo and len(todo) == len(free) and len(free) >= 2 and not mixed:
                for i, g in zip(todo, free, strict=True):
                    res[i] = (g, "column order (unverified)")
        return res


TYPE_ORDER = {"counts": 0, "linear": 1, "log": 2}


def series_candidates(gse: str, samples: list[dict], mapper: GeneMapper, notes: list[str]):
    """{type: {gsm: (values, detail, file)}} over all supplementary tables of one series."""
    matcher = Matcher(samples, gse)
    context = " ".join({s["data_processing"] for s in samples})[:5000]
    out: dict[str, dict[str, tuple]] = {}
    files = sorted((RAW / gse / "suppl").glob("*")) if (RAW / gse / "suppl").exists() else []
    seen_tables = 0
    for path in files:
        if path.name.endswith(".part"):
            continue
        for member, data in open_tables(path):
            fm = GSM_RE.match(member)
            file_gsm = fm.group(0) if fm else None
            for tname, df in to_frames(member, data):
                info = interpret(df, mapper)
                if info is None:
                    continue
                seen_tables += 1
                types = Counter()
                unmatched = 0
                value_cols = []
                has_de = False
                for c in info["cols"]:
                    t, detail = column_type(c["name"], c["values"], tname + " " + context)
                    types[t] += 1
                    has_de |= detail in (
                        "DE statistic column",
                        "centered log ratios or fold changes",
                    )
                    if t != "reject":
                        value_cols.append((c, t, detail))
                for t in {t for _, t, _ in value_cols}:
                    group = [(c, d) for c, tt, d in value_cols if tt == t]
                    slot = out.setdefault(t, {})
                    if file_gsm and len(group) > 1:
                        group = group[:1]  # per-sample file: first column of each type
                    hits = matcher.match_table([c["name"] for c, _ in group], file_gsm,
                                               set(slot), loose=not has_de)  # fmt: skip
                    for (c, detail), (gsm, how) in zip(group, hits, strict=True):
                        if gsm is None:
                            unmatched += 1
                        else:
                            slot[gsm] = (c["values"], detail, tname, how, c["name"])
                if not file_gsm or len(notes) < 40:
                    notes.append(
                        f"{tname}: {info['n_rows']} genes, cols "
                        + ",".join(f"{k}={v}" for k, v in types.items())
                        + (f", {unmatched} unmatched" if unmatched else "")
                    )
    return {t: v for t, v in out.items() if v}, seen_tables


def normalize(t: str, v: pd.Series) -> tuple[pd.Series | None, str]:
    if t == "counts":
        v = v.groupby(level=0).sum(min_count=1)
        lib = float(v.sum())
        if lib < MIN_READS:
            return None, f"only {lib:.0f} assigned reads"
        return np.log2(v / lib * 1e6 + 1), ""
    v = v.groupby(level=0).mean()
    if t == "linear":
        return np.log2(v.clip(lower=0) + 1), ""
    return v, ""


# --------------------------------------------------------------------------- build


def clean(s: str) -> str:
    return re.sub(r"[\t\r\n]+", " ", s or "").strip()


def categorize(s: dict, gse: str, series: dict) -> tuple[str, str, str]:
    if gse in SERIES_OVERRIDES:
        return SERIES_OVERRIDES[gse], "", "override"
    text = " | ".join([s["title"], s["source"], s["characteristics"], s["treatment"],
                       s["description"]])  # fmt: skip
    if hit := classify(text):
        cat, kw = hit
        if gse in SERIES_DEFAULT and cat in GENERIC:
            return SERIES_DEFAULT[gse], kw, "series default"
        return cat, kw, "sample"
    st = series.get("Series_title", "") + " " + series.get("Series_summary", "")
    if hit := classify(st):
        return hit[0], hit[1], "series"
    if gse in SERIES_DEFAULT:
        return SERIES_DEFAULT[gse], "", "series default"
    return OTHER, "", "none"


def build() -> None:
    mapper = GeneMapper()
    recs = sorted(search_series().values(),
                  key=lambda r: (int(r.get("n_samples") or 0), int(r["accession"][3:])))  # fmt: skip
    series_rows, sample_rows, cat_rows = [], [], []
    columns: dict[str, pd.Series] = {}
    owner: dict[str, str] = dict(OPTS["exclude_used"])
    if OPTS["series"] is not None:
        recs = [r for r in recs if r["accession"] in OPTS["series"]]
    for rec in recs:
        gse = rec["accession"]
        row = {"gse": gse, "status": "rejected", "n_samples": rec.get("n_samples", ""),
               "n_h37rv": 0, "n_used": 0, "value_type": "", "detail": "", "tables": 0,
               "taxon": rec.get("taxon", ""), "suppfile": rec.get("suppfile", ""),
               "series_title": clean(rec.get("title", ""))[:200],
               "pubmed": ",".join(map(str, rec.get("pubmedids", []))), "reason": "",
               "notes": ""}  # fmt: skip
        series_rows.append(row)
        if not (RAW / gse / ".meta").exists():
            row["reason"] = "metadata not downloaded"
            continue
        ok, why, samples, series = is_eligible_series(gse, rec)
        row["n_h37rv"] = sum(bool(s.get("strain_ok")) for s in samples)
        if not ok:
            row["reason"] = why
            continue
        if not rec.get("suppfile"):
            row["reason"] = "no supplementary files"
            continue
        notes: list[str] = []
        cands, ntab = series_candidates(gse, samples, mapper, notes)
        row["tables"] = ntab
        row["notes"] = clean(" ; ".join(notes))[:1500]
        base = {s["gsm"]: s for s in samples}
        if not cands:
            row["reason"] = ("no gene-level table with Rv identifiers" if ntab == 0 else
                             "tables hold no per-sample expression columns (DE results, "
                             "ratios or unmatched columns)")  # fmt: skip
            for s in samples:
                sample_rows.append(sample_row(s, gse, "", 0, "no", ARRAY_SAMPLE
                                              if s["strain_call"] == ARRAY_SAMPLE
                                              else row["reason"]))  # fmt: skip
            continue
        # one value type per series, so that z-scoring never mixes scales
        vt = max(cands, key=lambda t: (sum(base[g].get("strain_ok", False) for g in cands[t]),
                                       -TYPE_ORDER[t]))  # fmt: skip
        chosen = cands[vt]
        row["value_type"] = vt
        row["detail"] = Counter(c[1] for c in chosen.values()).most_common(1)[0][0]
        used = 0
        for s in samples:
            gsm = s["gsm"]
            if s["strain_call"] == ARRAY_SAMPLE:
                sample_rows.append(sample_row(s, gse, "", 0, "no", ARRAY_SAMPLE))
                continue
            if not s["strain_ok"]:
                sample_rows.append(sample_row(s, gse, "", 0, "no", f"strain: {s['strain_call']}"))
                continue
            if gsm not in chosen:
                other = [t for t in cands if gsm in cands[t]]
                reason = (f"only {other[0]} values; series uses {vt}" if other
                          else "no matching table column")  # fmt: skip
                sample_rows.append(sample_row(s, gse, "", 0, "no", reason))
                continue
            values = chosen[gsm][0]
            if not s["strain_ok"]:
                sample_rows.append(sample_row(s, gse, vt, 0, "no", f"strain: {s['strain_call']}"))
                continue
            if gsm in owner:
                sample_rows.append(sample_row(s, gse, vt, 0, "no", f"already used in {owner[gsm]}"))
                continue
            v, problem = normalize(vt, values)
            n = 0 if v is None else int(v.notna().sum())
            if problem or n < MIN_GENES:
                sample_rows.append(sample_row(s, gse, vt, n, "no", problem or
                                              f"only {n} genes with values"))  # fmt: skip
                continue
            columns[gsm] = v
            owner[gsm] = gse
            used += 1
            hit = chosen[gsm]
            title = s["title"]
            if hit[3].startswith("column order"):
                # GSM set is right but the pairing is not verified: describe the column by
                # its deposited header, and categorize it from that header and the series
                s = dict(
                    s,
                    title=f"{hit[4]} [column order; GSM pairing unverified]",
                    source="",
                    characteristics="",
                    treatment="",
                    description=hit[4],
                )
                title = s["title"]
            sample_rows.append(sample_row(s, gse, vt, n, "yes", "", hit))
            cat, kw, level = categorize(s, gse, series)
            cat_rows.append([gsm, gse, cat, kw, level, clean(title)[:120],
                             clean(series.get("Series_title", ""))[:150]])  # fmt: skip
        row["n_used"] = used
        if used:
            row["status"] = "used"
        else:
            row["reason"] = majority_reason([r["reason"] for r in sample_rows if r["gse"] == gse],
                                            "no RNA-seq samples")  # fmt: skip
    write_outputs(columns, mapper, series_rows, sample_rows, cat_rows)


def sample_row(s: dict, gse: str, vt: str, n: int, used: str, reason: str,
               hit: tuple | None = None) -> dict:  # fmt: skip
    row = {"gsm": s["gsm"], "gse": gse, "gpl": s["gpl"], "value_type": vt, "n_genes": n,
           "strain_call": s.get("strain_call", ""), "title": clean(s["title"])[:150],
           "used": used, "reason": reason,
           "column": clean(hit[4])[:80] if hit else "", "match": hit[3] if hit else "",
           "file": hit[2] if hit else ""}  # fmt: skip
    if OPTS["sample_details"]:
        for k in ("source", "characteristics", "description", "growth", "treatment"):
            row[k] = clean(s.get(k, ""))[:1000]
    return row


def write_outputs(columns, mapper, series_rows, sample_rows, cat_rows) -> None:
    mat = pd.DataFrame(columns)
    order = {g: i for i, g in enumerate(mapper.ids)}
    mat = mat.loc[sorted(mat.index, key=order.get)]
    mat.index.name = "gene"
    mat = mat.dropna(how="all")
    with io.TextIOWrapper(gzip.GzipFile(OUT_MATRIX, "wb", compresslevel=6, mtime=0)) as fh:
        mat.to_csv(fh, sep="\t", float_format="%.4g", na_rep="")
    pd.DataFrame(sample_rows).to_csv(OUT_SAMPLES, sep="\t", index=False)
    pd.DataFrame(series_rows).to_csv(OUT_SERIES, sep="\t", index=False)
    with open(OUT_CATS, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "gse", "category", "keyword", "level", "title", "series_title"])
        w.writerows(cat_rows)
    used = [r for r in series_rows if r["status"] == "used"]
    print(
        f"series used: {len(used)} of {len(series_rows)}; samples: {mat.shape[1]}; "
        f"genes: {mat.shape[0]}",
        file=sys.stderr,
    )
    print(
        Counter(r["reason"] for r in series_rows if r["status"] != "used").most_common(),
        file=sys.stderr,
    )


# --------------------------------------------------------------------------- combined


def build_combined() -> None:
    """Microarray and RNA-seq matrices side by side, with concatenated sample tables.

    Each GEO series is z-scored separately by the correlation stage, so the two
    platforms never share a normalization group. A series id present on both platforms
    (none at the time of writing) would be split by suffixing '-rnaseq' to its RNA-seq
    samples' gse.
    """
    arr = pd.read_csv(DATA / "expression_microarray.tsv.gz", sep="\t", index_col=0)
    rna = pd.read_csv(OUT_MATRIX, sep="\t", index_col=0)
    a_s = pd.read_csv(DATA / "expression_microarray_samples.tsv", sep="\t", dtype=str)
    r_s = pd.read_csv(OUT_SAMPLES, sep="\t", dtype=str)
    a_s, r_s = a_s[a_s["used"] == "yes"].copy(), r_s[r_s["used"] == "yes"].copy()
    shared = set(a_s["gse"]) & set(r_s["gse"])
    r_s.loc[r_s["gse"].isin(shared), "gse"] += "-rnaseq"
    dup = set(arr.columns) & set(rna.columns)
    if dup:
        raise SystemExit(f"GSMs on both platforms: {sorted(dup)[:5]}")
    a_s.insert(3, "platform", "microarray")
    r_s.insert(3, "platform", "rnaseq")
    mat = pd.concat([arr, rna], axis=1)
    mat.index.name = "gene"
    with io.TextIOWrapper(gzip.GzipFile(DATA / "expression_combined.tsv.gz", "wb",
                                        compresslevel=6, mtime=0)) as fh:  # fmt: skip
        mat.to_csv(fh, sep="\t", float_format="%.4g", na_rep="")
    pd.concat([a_s, r_s], ignore_index=True).to_csv(
        DATA / "expression_combined_samples.tsv", sep="\t", index=False)  # fmt: skip
    a_c = pd.read_csv(DATA / "expression_microarray_categories.tsv", sep="\t", dtype=str)
    if "title" not in a_c.columns:  # older categorize_samples.py output
        a_c.insert(5, "title", a_c["sample"].map(a_s.set_index("gsm")["title"]).fillna(""))
    r_c = pd.read_csv(OUT_CATS, sep="\t", dtype=str)
    r_c["gse"] = r_c["sample"].map(r_s.set_index("gsm")["gse"]).fillna(r_c["gse"])
    a_c["platform"], r_c["platform"] = "microarray", "rnaseq"
    cols = ["sample", "gse", "category", "keyword", "level", "title", "series_title", "platform"]
    pd.concat([a_c[cols], r_c[cols]], ignore_index=True).to_csv(
        DATA / "expression_combined_categories.tsv", sep="\t", index=False)  # fmt: skip
    print(
        f"combined: {mat.shape[0]} genes x {mat.shape[1]} samples "
        f"({arr.shape[1]} microarray + {rna.shape[1]} RNA-seq)",
        file=sys.stderr,
    )


def fetch(limit: int | None) -> None:
    summaries = sorted(search_series().values(), key=lambda r: r["accession"])
    if OPTS["series"] is not None:
        summaries = [r for r in summaries if r["accession"] in OPTS["series"]]
    if limit:
        summaries = summaries[:limit]
    for i, rec in enumerate(summaries):
        gse = rec["accession"]
        try:
            fetch_meta(gse)
            ok, why, _, _ = is_eligible_series(gse, rec)
            if ok and rec.get("suppfile"):
                if not (RAW / gse / ".done").exists():
                    print(f"[{i + 1}/{len(summaries)}] {gse} supplementary", flush=True)
                fetch_suppl(gse)
        except Exception as e:  # noqa: BLE001  keep going; a rerun resumes
            print(f"  {gse}: fetch failed: {e}", file=sys.stderr)


# --------------------------------------------------------------------------- main


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fetch-only", action="store_true")
    ap.add_argument("--build-only", action="store_true")
    ap.add_argument("--limit", type=int, help="only the first N series (testing)")
    ap.add_argument(
        "--strains",
        choices=STRAIN_MODES,
        default="h37rv",
        help="h37rv (default): H37Rv and derived strains only; extended: also "
        "CDC1551, Erdman and H37Ra; extended+bcg: also M. bovis BCG and M. bovis "
        "(BCG and Mb locus tags mapped to Rv tags, see bovis_map.py)",
    )
    ap.add_argument(
        "--series", default="", help="only these series: 'GSE1,GSE2' or '@file' with one per line"
    )
    ap.add_argument("--out-dir", type=Path, default=None, help="output directory (default ./data)")
    ap.add_argument(
        "--exclude-used",
        action="append",
        default=[],
        metavar="SAMPLES_TSV",
        help="treat GSMs used in this samples table as already taken (repeatable)",
    )
    ap.add_argument(
        "--sample-details",
        action="store_true",
        help="add source, characteristics, description and protocol columns",
    )
    args = ap.parse_args()
    OPTS["strains"] = args.strains
    OPTS["series"] = series_list(args.series) if args.series else None
    if OPTS["series"] is not None:
        missing_series(OPTS["series"], [r["accession"] for r in search_series().values()],
                       "RNA-seq")  # fmt: skip
    OPTS["exclude_used"] = used_samples(args.exclude_used)
    OPTS["sample_details"] = args.sample_details
    if args.out_dir is not None:
        global OUT_MATRIX, OUT_SAMPLES, OUT_SERIES, OUT_CATS
        args.out_dir.mkdir(parents=True, exist_ok=True)
        OUT_MATRIX = args.out_dir / OUT_MATRIX.name
        OUT_SAMPLES = args.out_dir / OUT_SAMPLES.name
        OUT_SERIES = args.out_dir / OUT_SERIES.name
        OUT_CATS = args.out_dir / OUT_CATS.name
    if not args.build_only:
        fetch(args.limit)
    if not args.fetch_only:
        build()
        if args.out_dir is None and OPTS["series"] is None:
            build_combined()


if __name__ == "__main__":
    main()
