"""Download published M. tuberculosis H37Rv transcript start / 3' end maps and convert them to site tracks.

Usage:  python -I fetch_sites.py [--refresh]

Raw downloads go to ./data/sites/raw/<key>/ (git-ignored); each file's URL, access date,
SHA256 and licence are recorded in ./data/sites/raw/PROVENANCE.tsv. Each converted set is
written to ./data/sites/<key>.tsv with the site-file columns

    replicon  position  strand  type  class  condition  score

(replicon NC_000962.3, 1-based position, type ``start`` or ``end``, class as the source
gives it). Counts per set go to ./data/sites/SUMMARY.tsv.

Coordinates: NC_000962.2 and NC_000962.3 have the same length and differ only by 33
substitutions (no indels; checked on every run against ./data/NC_000962.3.gbk.gz), so sets on
either version keep their positions. Ju et al. 2024 used the Broad assembly NC_018143.2
(177 nt longer); their positions are lifted to NC_000962.3 by exact flanking-sequence match
(class Liftover), and the few that cannot be placed are dropped and counted in SUMMARY.tsv.

As a sanity check, OPERON_OVERLAP.tsv gives the fraction of each set's sites that the viewer
would call internal or expected relative to each operon set in ./data/operons/, next to the
same fractions for uniformly random positions (the null).

Sets converted (checked 2026-11-28):
  cortes2013   Cortes et al. 2013 Cell Rep 5:1121, doi:10.1016/j.celrep.2013.10.031, PMID 24268774,
               PMC3898074 (CC BY). dRNA-seq (TEX) TSS map, H37Rv exponential growth (Table S1)
               and nutrient starvation (Table S6); classes primary / internal / antisense.
  shell2015    Shell et al. 2015 PLoS Genet 11:e1005641, doi:10.1371/journal.pgen.1005641,
               PMID 26536359, PMC4633059 (CC BY). TSSs in H37Rv from 5' triphosphate-enriched
               RNA-seq, exponential phase (S3 Table); classes leadered / leaderless, plus
               "intragenic" when the TSS lies inside a same-strand gene.
  ju2024       Ju et al. 2024 Nature 627:424, doi:10.1038/s41586-024-07105-9, PMID 38418874,
               PMC10937400 (CC BY). SEnd-seq (simultaneous 5' and 3' end sequencing), H37Rv
               exponential phase; Supplementary Table 1 (TSS: gene / leaderless / internal /
               antisense) and 2 (121 high-confidence TTS; score = termination efficiency, %).
  dhalluin2023 D'Halluin et al. 2023 iScience 26:106465, doi:10.1016/j.isci.2023.106465,
               PMID 37096044, PMC10122055 (CC BY; supplement from Elsevier, not in the PMC OA
               bucket). Term-seq of H37Rv in exponential phase, 2,567 TTS (Table S3) classed
               final / internal / antisense / orphan, tagged conditional (5' leader, Table S5)
               and Rho-dependent (high confidence, from a Rho depletion time course, Table S4).
  botella2017  Botella et al. 2017 Nat Commun 8:14731, doi:10.1038/ncomms14731, PMID 28348398,
               PMC5379054 (CC BY). Rho depletion RNA-seq; Rho-independent termination regions
               (Supplementary Data 4: 191 RIT positions), drawn as 3' ends.

Downloaded files are only parsed, never executed. Run with ``python -I``.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import sys
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "sites"
RAW = OUT / "raw"
PROVENANCE = RAW / "PROVENANCE.tsv"
REF_GBK = HERE / "data" / "NC_000962.3.gbk.gz"
REPLICON = "NC_000962.3"
UA = "Mozilla/5.0 (compatible; ocb-fetch/1.0)"

PMC_S3 = "https://pmc-oa-opendata.s3.amazonaws.com"
ELS_ISCI = "https://ars.els-cdn.com/content/image/1-s2.0-S2589004223005424-{}"
EFETCH_FASTA = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id={}&rettype=fasta&retmode=text&tool=ocb"
)


def pmc(pmcid: str, name: str) -> str:
    return f"{PMC_S3}/{pmcid}.1/{name}"


# key -> list of (local file name, URL, licence, note)
DOWNLOADS = {
    "cortes2013": [
        ("PMC3898074.1.json", pmc("PMC3898074", "PMC3898074.1.json"), "CC BY", "PMC OA metadata"),
        (
            "mmc2.xlsx",
            pmc("PMC3898074", "mmc2.xlsx"),
            "CC BY",
            "Table S1: RNA-seq and TSSs, exponential",
        ),
        (
            "mmc6.xlsx",
            pmc("PMC3898074", "mmc6.xlsx"),
            "CC BY",
            "Table S6: RNA-seq and TSSs, starvation",
        ),
    ],
    "shell2015": [
        ("PMC4633059.1.json", pmc("PMC4633059", "PMC4633059.1.json"), "CC BY", "PMC OA metadata"),
        (
            "pgen.1005641.s010.xlsx",
            pmc("PMC4633059", "pgen.1005641.s010.xlsx"),
            "CC BY",
            "S3 Table: TSSs in M. tuberculosis",
        ),
    ],
    "ju2024": [
        (
            "PMC10937400.1.json",
            pmc("PMC10937400", "PMC10937400.1.json"),
            "CC BY",
            "PMC OA metadata",
        ),
        (
            "41586_2024_7105_MOESM4_ESM.xlsx",
            pmc("PMC10937400", "41586_2024_7105_MOESM4_ESM.xlsx"),
            "CC BY",
            "Suppl. Table 1: TSSs (Mtb, Msm) by SEnd-seq",
        ),
        (
            "41586_2024_7105_MOESM5_ESM.xlsx",
            pmc("PMC10937400", "41586_2024_7105_MOESM5_ESM.xlsx"),
            "CC BY",
            "Suppl. Table 2: TTSs (Mtb, Msm) by SEnd-seq",
        ),
        (
            "41586_2024_7105_MOESM7_ESM.xlsx",
            pmc("PMC10937400", "41586_2024_7105_MOESM7_ESM.xlsx"),
            "CC BY",
            "Suppl. Table 4: transcription units",
        ),
    ],
    "dhalluin2023": [
        *[
            (
                f"mmc{i}.xlsx",
                ELS_ISCI.format(f"mmc{i}.xlsx"),
                "CC BY",
                f"supplementary table mmc{i}",
            )
            for i in range(2, 9)
        ],
    ],
    "genomes": [
        (
            "NC_000962.2.fasta",
            EFETCH_FASTA.format("NC_000962.2"),
            "public domain (NCBI)",
            "H37Rv RefSeq version 2, for the coordinate version check",
        ),
        (
            "NC_018143.2.fasta",
            EFETCH_FASTA.format("NC_018143.2"),
            "public domain (NCBI)",
            "H37Rv Broad resequencing (RVBD tags), coordinates of Ju et al. 2024",
        ),
    ],
    "botella2017": [
        ("PMC5379054.1.json", pmc("PMC5379054", "PMC5379054.1.json"), "CC BY", "PMC OA metadata"),
        (
            "ncomms14731-s3.xlsx",
            pmc("PMC5379054", "ncomms14731-s3.xlsx"),
            "CC BY",
            "Suppl. Data 2: Rho-dependent RSR coordinates",
        ),
        (
            "ncomms14731-s5.xlsx",
            pmc("PMC5379054", "ncomms14731-s5.xlsx"),
            "CC BY",
            "Suppl. Data 4: Rho-independent termination regions",
        ),
    ],
}


# ----------------------------------------------------------------------------- downloads
def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_provenance() -> dict[tuple[str, str], dict]:
    if not PROVENANCE.exists():
        return {}
    with open(PROVENANCE, newline="") as fh:
        return {(r["key"], Path(r["file"]).name): r for r in csv.DictReader(fh, delimiter="\t")}


def write_provenance(rows: dict[tuple[str, str], dict]) -> None:
    cols = ["key", "file", "url", "accessed", "sha256", "bytes", "licence", "note"]
    with open(PROVENANCE, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for k in sorted(rows):
            w.writerow({c: rows[k].get(c, "") for c in cols})


def download(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=300) as resp:
        return resp.read()


def fetch_all(refresh: bool) -> None:
    prov = read_provenance()
    for key, files in DOWNLOADS.items():
        d = RAW / key
        d.mkdir(parents=True, exist_ok=True)
        for name, url, licence, note in files:
            dest = d / name
            if refresh or not dest.exists():
                data = download(url)
                if data[:15].lower().startswith(
                    (b"<!doctype html", b"<html", b"<?xml")
                ) and name.endswith(".xlsx"):
                    raise RuntimeError(f"{url}: got a web page instead of the data file")
                dest.write_bytes(data)
                accessed = dt.date.today().isoformat()
            else:
                accessed = prov.get((key, name), {}).get("accessed") or dt.date.today().isoformat()
            digest = sha256(dest)
            old = prov.get((key, name))
            if old and old.get("sha256") and old["sha256"] != digest:
                print(
                    f"  NOTE {key}/{name}: checksum changed since {old['accessed']}",
                    file=sys.stderr,
                )
            prov[(key, name)] = {"key": key, "file": f"{key}/{name}", "url": url, "accessed": accessed,
                                 "sha256": digest, "bytes": dest.stat().st_size, "licence": licence,
                                 "note": note}  # fmt: skip
    write_provenance(prov)


# ----------------------------------------------------------------------------- genomes
def read_fasta(path: Path) -> str:
    with open(path) as fh:
        return "".join(line.strip() for line in fh if not line.startswith(">")).upper()


def read_genbank_seq(path: Path) -> str:
    out, on = [], False
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("ORIGIN"):
                on = True
            elif line.startswith("//"):
                on = False
            elif on:
                out.append("".join(line.split()[1:]))
    return "".join(out).upper()


def compare_versions(ref: str) -> str:
    v2 = read_fasta(RAW / "genomes" / "NC_000962.2.fasta")
    if len(v2) != len(ref):
        raise RuntimeError("NC_000962.2 and .3 differ in length: positions would need a liftover")
    diffs = sum(a != b for a, b in zip(v2, ref))
    return f"NC_000962.2 vs .3: same length ({len(ref)} nt), {diffs} substitutions, no indels"


class Liftover:
    """Map 1-based positions from a closely related assembly onto the reference.

    Each position is located by finding its flanking sequence (40 nt each side, then the left
    or right flank alone) in the reference near the expected place. Positions whose flanks are
    not found exactly once are dropped and counted."""

    def __init__(self, src: str, ref: str, flank: int = 40, window: int = 5000):
        self.src, self.ref, self.k, self.w = src, ref, flank, window
        self.dropped = 0
        self.shift = 0  # running offset, the assemblies differ by small indels

    def _find(self, sub: str, guess: int) -> int | None:
        lo, hi = max(0, guess - self.w), min(len(self.ref), guess + self.w + len(sub))
        i = self.ref.find(sub, lo, hi)
        if i < 0 or self.ref.find(sub, i + 1, hi) >= 0:
            return None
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


# ----------------------------------------------------------------------------- converters
COLS = ["replicon", "position", "strand", "type", "class", "condition", "score"]


def read_xlsx(path: Path, sheet, header=None) -> pd.DataFrame:
    return pd.read_excel(path, sheet_name=sheet, header=header)


def pairs_after_header(df: pd.DataFrame, header_row: int, name: str = "Genome position"):
    """Yield (row index, position, score) for every 'Genome position' column of a wide sheet."""
    hdr = [str(x).strip() for x in df.iloc[header_row]]
    cols = [i for i, h in enumerate(hdr) if h == name]
    for i in cols:
        for r in range(header_row + 1, len(df)):
            v = df.iat[r, i]
            if pd.notna(v) and str(v).strip() not in ("", "-"):
                try:
                    pos = int(float(v))
                except ValueError:
                    continue
                sc = df.iat[r, i + 1] if i + 1 < df.shape[1] else None
                yield r, pos, sc


def find_header(df: pd.DataFrame, first: str) -> int:
    for r in range(min(20, len(df))):
        if str(df.iat[r, 0]).strip() == first:
            return r
    raise RuntimeError(f"header row starting with {first!r} not found")


def cortes() -> pd.DataFrame:
    d = RAW / "cortes2013"
    sets = [("mmc2.xlsx", ("1C", "1D", "1E", "1F"), "exponential"),
            ("mmc6.xlsx", ("6B", "6C", "6D", "6E"), "starvation")]  # fmt: skip
    rows = []
    for name, (prim, anti, intern, alls), cond in sets:
        f = d / name
        flip = {"+": "-", "-": "+"}
        cls: dict[tuple[int, str], set] = {}
        score: dict[tuple[int, str], float] = {}

        def add(pos, strand, c, sc):
            cls.setdefault((pos, strand), set()).add(c)
            if pd.notna(sc):
                try:
                    score[(pos, strand)] = max(float(sc), score.get((pos, strand), float("-inf")))
                except ValueError:
                    pass

        x = read_xlsx(f, prim)
        h = find_header(x, "RvNumber")
        hdr = [str(v).strip() for v in x.iloc[h]]
        gpos = [i for i, v in enumerate(hdr) if v == "Genome position"]
        for r in range(h + 1, len(x)):
            st = str(x.iat[r, 2]).strip()
            for j, i in enumerate(gpos):
                v = x.iat[r, i]
                if pd.notna(v):
                    add(int(v), st, "primary" if j == 0 else "alternative", x.iat[r, i + 1])
        for sheet, label, first, opp in (
            (anti, "antisense", "RvNumber", True),
            (intern, "internal", "Gene", False),
        ):
            x = read_xlsx(f, sheet)
            h = find_header(x, first)
            for r, pos, sc in pairs_after_header(x, h):
                st = str(x.iat[r, 2]).strip()
                add(pos, flip[st] if opp else st, label, sc)
        x = read_xlsx(f, alls)
        h = find_header(x, "Genome position")
        for r in range(h + 1, len(x)):
            v = x.iat[r, 0]
            if pd.isna(v):
                continue
            pos, st = int(v), {"F": "+", "R": "-"}[str(x.iat[r, 1]).strip()]
            c = cls.get((pos, st))
            order = ["primary", "alternative", "internal", "antisense"]
            label = ";".join(o for o in order if c and o in c) or "unclassified"
            rows.append((REPLICON, pos, st, "start", label, cond, score.get((pos, st))))
    return pd.DataFrame(rows, columns=COLS)


def shell() -> pd.DataFrame:
    f = RAW / "shell2015" / "pgen.1005641.s010.xlsx"
    a = read_xlsx(f, "All TSSs", header=0)
    lless = set(read_xlsx(f, "Leaderless", header=0)["TSS unique identifier"])
    rows = []
    for r in a.itertuples(index=False):
        rid = r[0]
        if pd.isna(rid):
            continue
        over = str(r[6]).strip()
        label = "leaderless" if rid in lless else "leadered"
        if over not in ("none", "nan", ""):
            label += ";intragenic"
        # columns: id, strand, coordinate, mean coverage, downstream gene, distance, overlapping gene
        rows.append((REPLICON, int(r[2]), str(r[1]).strip(), "start", label, "exponential", r[3]))
    return pd.DataFrame(rows, columns=COLS)


def ju(lift: Liftover) -> pd.DataFrame:
    d = RAW / "ju2024"
    t = read_xlsx(d / "41586_2024_7105_MOESM4_ESM.xlsx", "Mtb_TSS", header=0)
    e = read_xlsx(d / "41586_2024_7105_MOESM5_ESM.xlsx", "Mtb_TTS_information", header=0)
    names = {"antisense_TSS": "antisense", "Intragenic_sense_TSS(iTSS)": "internal",
             "Gene_TSS(gTSS)": "gene", "gTSS(Leaderless_TSS)": "gene;leaderless"}  # fmt: skip
    rows = []
    for r in t.itertuples(index=False):
        p = lift(int(r[0]))
        if p is not None:
            rows.append(
                (
                    REPLICON,
                    p,
                    str(r[1]).strip(),
                    "start",
                    names.get(r[3], r[3]),
                    "exponential",
                    r[2],
                )
            )
    for r in e.itertuples(index=False):
        p = lift(int(r[0]))
        if p is not None:
            # score: termination efficiency (% of reads ending here); read count is r[2]
            rows.append((REPLICON, p, str(r[1]).strip(), "end", "terminator", "exponential", r[3]))
    return pd.DataFrame(rows, columns=COLS)


def dhalluin() -> pd.DataFrame:
    d = RAW / "dhalluin2023"
    c = read_xlsx(d / "mmc4.xlsx", "Classification of TTS", header=0)
    s = read_xlsx(d / "mmc5.xlsx", "TTS scores", header=0)
    rd = set(read_xlsx(d / "mmc5.xlsx", "High confidence RD TTS", header=0)["ID"])
    kind = dict(zip(s["ID"], s["TTS type"]))
    words = {"I": "internal", "A": "antisense", "P": "final", "O": "orphan"}
    tt = {"True_TTS": "", "Cond_TTS": ";conditional", "SecCond_TTS": ";secondary conditional"}
    rows = []
    for r in c.itertuples(index=False):
        label = (
            words[r[4]]
            + tt.get(kind.get(r[0], "True_TTS"), "")
            + (";Rho-dependent" if r[0] in rd else "")
        )
        rows.append((REPLICON, int(r[1]), str(r[3]).strip(), "end", label, "exponential", r[2]))
    return pd.DataFrame(rows, columns=COLS)


def botella() -> pd.DataFrame:
    x = read_xlsx(RAW / "botella2017" / "ncomms14731-s5.xlsx", 0)
    h = next(r for r in range(10) if str(x.iat[r, 1]).strip() == "RIT")
    rows = []
    for r in range(h + 1, len(x)):
        if pd.isna(x.iat[r, 2]):
            continue
        rows.append((REPLICON, int(x.iat[r, 2]), str(x.iat[r, 3]).strip(), "end",
                     "Rho-independent", "Rho depletion", None))  # fmt: skip
    return pd.DataFrame(rows, columns=COLS)


def write_set(key: str, df: pd.DataFrame, ref_len: int) -> dict:
    df = df[(df["position"] >= 1) & (df["position"] <= ref_len) & df["strand"].isin(["+", "-"])]
    df = df.sort_values(["position", "strand", "type", "condition"], kind="stable")
    df["score"] = df["score"].map(lambda v: "" if v is None or pd.isna(v) else f"{float(v):g}")
    df.to_csv(OUT / f"{key}.tsv", sep="\t", index=False)
    s = {"key": key, "sites": len(df)}
    for t in ("start", "end"):
        s[t] = int((df["type"] == t).sum())
    s["classes"] = "; ".join(f"{k}={v}" for k, v in df["class"].value_counts().items())
    return s


def load_units(path: Path, genes: pd.DataFrame) -> list[tuple[str, int, int, int]]:
    """Operon units as (strand, lo, hi, n genes), using the strand shared by the first gene."""
    g = genes.set_index("id")
    ops = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    out = []
    for _, sub in ops.groupby("operon", sort=False):
        ids = [i for i in sub["gene"] if i in g.index]
        if not ids:
            continue
        gs = g.loc[ids]
        gs = gs[gs["strand"] == gs["strand"].iloc[0]]
        out.append((gs["strand"].iloc[0], int(gs["start"].min()), int(gs["end"].max()), len(gs)))
    return out


def classify(pos: int, strand: str, typ: str, units, window=(500, 300)) -> str:
    """Same rule as the viewer (classifySite in src/ocb/viewer/viewer.js), over all units."""
    verdict = "outside"
    for st, lo, hi, n in units:
        if st != strand:
            continue
        plus, multi, v = strand == "+", n >= 2, None
        if typ == "start":
            first = lo if plus else hi
            if multi and (first < pos <= hi if plus else lo <= pos < first):
                v = "internal"
            elif (
                (first - window[0] <= pos <= first) if plus else (first <= pos <= first + window[0])
            ):
                v = "expected"
        else:
            last = hi if plus else lo
            if multi and (lo <= pos < last if plus else last < pos <= hi):
                v = "internal"
            elif (last <= pos <= last + window[1]) if plus else (last - window[1] <= pos <= last):
                v = "expected"
        if v == "internal":
            return v
        if v == "expected":
            verdict = v
    return verdict


def operon_overlap(keys: list[str], ref_len: int, n_null: int = 20000) -> pd.DataFrame:
    """Fraction of sites the viewer would call internal / expected per operon set, next to the
    fraction for uniformly random positions on a random strand (the null)."""
    import bisect
    import random

    genes = pd.read_csv(HERE / "work" / "mtb.genes.tsv", sep="\t", dtype={"start": int, "end": int})
    rng = random.Random(1)
    null_pts = [(rng.randint(1, ref_len), rng.choice("+-")) for _ in range(n_null)]
    rows = []
    for okey in ("roback2007", "uplekar2013", "remap2016"):
        f = HERE / "data" / "operons" / f"{okey}.tsv"
        if not f.exists():
            continue
        units = sorted(load_units(f, genes), key=lambda u: u[1])
        los = [u[1] for u in units]

        def near(pos, units=units, los=los):  # units whose span (+ windows) can contain pos
            i = bisect.bisect_right(los, pos + 600)
            return [u for u in units[max(0, i - 60) : i] if u[1] - 600 <= pos <= u[2] + 600]

        for key in keys:
            d = pd.read_csv(OUT / f"{key}.tsv", sep="\t")
            for typ in ("start", "end"):
                sub = d[d["type"] == typ]
                if sub.empty:
                    continue
                v = pd.Series(
                    [classify(p, s, typ, near(p)) for p, s in zip(sub["position"], sub["strand"])]
                )
                nv = pd.Series([classify(p, s, typ, near(p)) for p, s in null_pts])
                rows.append({"sites": key, "type": typ, "operons": okey, "n": len(sub),
                             "internal": round((v == "internal").mean(), 3),
                             "null_internal": round((nv == "internal").mean(), 3),
                             "expected": round((v == "expected").mean(), 3),
                             "null_expected": round((nv == "expected").mean(), 3)})  # fmt: skip
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--refresh", action="store_true", help="download again even if files exist")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    fetch_all(args.refresh)
    ref = read_genbank_seq(REF_GBK)
    print(compare_versions(ref))
    lift = Liftover(read_fasta(RAW / "genomes" / "NC_018143.2.fasta"), ref)
    summary = []
    for key, fn, note in (
        ("cortes2013", cortes, "AL123456 (NC_000962.2/.3 coordinates, identical)"),
        ("shell2015", shell, "NC_000962 (version not stated; .2 and .3 coordinates identical)"),
        ("ju2024", lambda: ju(lift), "NC_018143.2, lifted to NC_000962.3"),
        ("dhalluin2023", dhalluin, "AL123456.3 = NC_000962.3"),
        ("botella2017", botella, "AL123456.3 = NC_000962.3"),
    ):
        s = write_set(key, fn(), len(ref))
        s["coordinates"] = note
        if key == "ju2024":
            s["coordinates"] += f" ({lift.dropped} positions not lifted)"
        summary.append(s)
        print("  ".join(f"{k}={v}" for k, v in s.items()))
    pd.DataFrame(summary).to_csv(OUT / "SUMMARY.tsv", sep="\t", index=False)
    ov = operon_overlap([s["key"] for s in summary], len(ref))
    ov.to_csv(OUT / "OPERON_OVERLAP.tsv", sep="\t", index=False)
    print(ov.to_string(index=False))


if __name__ == "__main__":
    main()
