"""Download published M. tuberculosis operon / transcription-unit maps and convert them to tracks.

Usage:  python fetch_operons.py [--refresh] [--diamond PATH]

Raw downloads go to ./data/operons/raw/<key>/ (git-ignored) and each file's URL, access
date and SHA256 are recorded in ./data/operons/PROVENANCE.tsv. Each converted set is written
to ./data/operons/<key>.tsv with header ``gene  operon  condition``: one
row per gene per unit, genes as H37Rv locus tags from ./work/mtb.genes.tsv (NC_000962.3,
CDS only). Identifiers that cannot be mapped are listed in ./data/operons/<key>.unmapped.tsv
and counted in ./data/operons/SUMMARY.tsv.

Sets converted (checked 2026-11-28):
  roback2007   Roback et al. 2007 NAR, doi:10.1093/nar/gkm518, PMC1976454 (CC BY-NC).
               Logistic regression on intergenic distance + microarray co-expression;
               Supplementary data 1 lists predicted operons as first-last locus ranges,
               supplementary data 2 the ordered adjacent gene pairs used to expand them.
  uplekar2013  Uplekar et al. 2013 NAR, doi:10.1093/nar/gks1260, PMC3553938 (CC BY-NC).
               606 transcription units from strand-specific RNA-seq + RNAP/NusA ChIP-seq,
               H37Rv, exponential and stationary phase (Table S7, expanded via Table S5).
  remap2016    Pelly et al. 2016 Tuberculosis (Edinb), doi:10.1016/j.tube.2016.04.010,
               PMC4967370 (Elsevier copyright, author manuscript). REMap operons from
               RNA-seq of strain CDC1551 (AE000516.2, MT locus tags), Tables S3/S4.
               MT tags are mapped to H37Rv by DIAMOND protein similarity (see map_mt_to_rv).

Not obtainable (see the report): BioCyc MtbRvCyc (paid subscription for data files and web
services; the site also serves a browser proof-of-work check to scripts), MycoperonDB (site
offline, never offered a bulk download).

Downloaded files are only parsed, never executed. Run with ``python -I``.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "operons"
RAW = OUT / "raw"
GENES = HERE / "work" / "mtb.genes.tsv"
PROTEINS = HERE / "work" / "mtb.proteins.faa"
PROVENANCE = OUT / "PROVENANCE.tsv"
UA = "Mozilla/5.0 (compatible; ocb-fetch/1.0)"

PMC_S3 = "https://pmc-oa-opendata.s3.amazonaws.com"
ELS = "https://ars.els-cdn.com/content/image/1-s2.0-S1472979216300683-{}"
EFETCH = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id={}&rettype=gbwithparts&retmode=text&tool=ocb"
)

ROBACK_OPERONS = "nar_gkm518_nar-02412-s-2006-File007.txt"
ROBACK_PAIRS = "nar_gkm518_nar-02412-s-2006-File009.txt"
UPLEKAR_FEATURES = "supp_gks1260_nar-02686-v-2012-File005.xls"
UPLEKAR_TUS = "supp_gks1260_nar-02686-v-2012-File007.xls"

# key -> list of (local file name, URL, note)
DOWNLOADS = {
    "roback2007": [
        (
            "PMC1976454.1.json",
            f"{PMC_S3}/PMC1976454.1/PMC1976454.1.json",
            "PMC OA metadata (licence)",
        ),
        ("PMC1976454.1.xml", f"{PMC_S3}/PMC1976454.1/PMC1976454.1.xml", "article full text"),
        (
            ROBACK_OPERONS,
            f"{PMC_S3}/PMC1976454.1/{ROBACK_OPERONS}",
            "Suppl. data 1: predicted operons",
        ),
        (
            ROBACK_PAIRS,
            f"{PMC_S3}/PMC1976454.1/{ROBACK_PAIRS}",
            "Suppl. data 2: gene pairs + model data",
        ),
    ],
    "uplekar2013": [
        (
            "PMC3553938.1.json",
            f"{PMC_S3}/PMC3553938.1/PMC3553938.1.json",
            "PMC OA metadata (licence)",
        ),
        (UPLEKAR_FEATURES, f"{PMC_S3}/PMC3553938.1/{UPLEKAR_FEATURES}", "Table S5: all features"),
        (UPLEKAR_TUS, f"{PMC_S3}/PMC3553938.1/{UPLEKAR_TUS}", "Table S7: transcription units"),
    ],
    "remap2016": [
        (
            "PMC4967370.1.json",
            f"{PMC_S3}/PMC4967370.1/PMC4967370.1.json",
            "PMC metadata (author manuscript)",
        ),
        ("mmc3.xlsx", ELS.format("mmc3.xlsx"), "Table S3: operons, exponential phase"),
        ("mmc4.xlsx", ELS.format("mmc4.xlsx"), "Table S4: operons, stationary phase"),
        ("AE000516.gbk", EFETCH.format("AE000516.2"), "CDC1551 genome used by REMap (MT tags)"),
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
        return {(r["key"], r["file"]): r for r in csv.DictReader(fh, delimiter="\t")}


def write_provenance(rows: dict[tuple[str, str], dict]) -> None:
    cols = ["key", "file", "url", "accessed", "sha256", "bytes", "note"]
    with open(PROVENANCE, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for k in sorted(rows):
            w.writerow({c: rows[k].get(c, "") for c in cols})


def fetch_all(refresh: bool) -> None:
    prov = read_provenance()
    for key, files in DOWNLOADS.items():
        d = RAW / key
        d.mkdir(parents=True, exist_ok=True)
        for name, url, note in files:
            dest = d / name
            if refresh or not dest.exists():
                req = urllib.request.Request(url, headers={"User-Agent": UA})
                with urllib.request.urlopen(req, timeout=300) as resp:
                    data = resp.read()
                if data[:15].lower().startswith(
                    (b"<!doctype html", b"<html")
                ) and not name.endswith(".html"):
                    raise RuntimeError(f"{url}: got an HTML page instead of the data file")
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
            prov[(key, name)] = {"key": key, "file": f"raw/{key}/{name}", "url": url, "accessed": accessed,
                                 "sha256": digest, "bytes": dest.stat().st_size, "note": note}  # fmt: skip
    # keep the key column stable: rows are keyed by (key, bare file name)
    write_provenance({(r["key"], Path(r["file"]).name): r for r in prov.values()})


# ----------------------------------------------------------------------------- id mapping
class GeneMap:
    """Map source identifiers to H37Rv locus tags in mtb.genes.tsv."""

    def __init__(self, path: Path):
        g = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        self.ids = set(g["id"])
        self.order = {i: n for n, i in enumerate(g["id"])}
        self.lower = {i.lower(): i for i in self.ids}
        self.alias: dict[str, str] = {}
        for i, a in zip(g["id"], g["aliases"]):
            for x in filter(None, a.split(";")):
                self.alias.setdefault(x.strip().lower(), i)
        self.how = Counter()

    def __call__(self, raw: str) -> str | None:
        s = str(raw).strip()
        if s in self.ids:
            self.how["exact"] += 1
            return s
        lo = s.lower()
        if lo in self.lower:
            self.how["case"] += 1
            return self.lower[lo]
        # TubercuList wrote minus-strand inserted genes as e.g. Rv0078Ac, RefSeq NC_000962.3 as
        # Rv0078A; a few genes changed strand (Rv0061 -> Rv0061c). An Rv number names one gene,
        # so toggling the trailing c cannot hit a different gene.
        m = re.fullmatch(r"(rv\d{4}[a-z]?)(c?)", lo)
        if m:
            alt = m.group(1) if m.group(2) else m.group(1) + "c"
            if alt in self.lower:
                self.how["renamed (trailing c added/dropped)"] += 1
                return self.lower[alt]
        if lo in self.alias:
            self.how["alias"] += 1
            return self.alias[lo]
        return None


# ----------------------------------------------------------------------------- converters
def roback(gm: GeneMap):
    d = RAW / "roback2007"
    pairs = pd.read_csv(d / ROBACK_PAIRS, sep="\t", dtype=str, lineterminator="\r")
    nxt = dict(zip(pairs["gene1"], pairs["gene2"]))
    prv = dict(zip(pairs["gene2"], pairs["gene1"]))
    text = (d / ROBACK_OPERONS).read_bytes().decode().replace("\r", "\n")
    units, bad = [], []
    for line in filter(None, (x.strip() for x in text.split("\n"))):
        a, _, b = line.partition("-")
        b = b or a
        genes = None
        for step in (nxt, prv):  # walk the source's own gene order in either direction
            path, cur = [a], a
            while cur != b and cur in step and len(path) < 100:
                cur = step[cur]
                path.append(cur)
            if cur == b:
                genes = path
                break
        if genes is None:
            bad.append((line, "range could not be expanded"))
            continue
        units.append((line, genes, ""))
    return units, bad, "TubercuList (Camus et al. 2002 re-annotation) locus tags"


def uplekar(gm: GeneMap):
    d = RAW / "uplekar2013"
    f = pd.read_excel(d / UPLEKAR_FEATURES, sheet_name="RNA-seq results")
    f = f.sort_values(["Start", "End"], kind="stable").reset_index(drop=True)
    idx = {a: i for i, a in enumerate(f["Accession Number"])}
    t = pd.read_excel(d / UPLEKAR_TUS, sheet_name="TU Quantification")
    cond = {"Exponential only": "exponential", "Stationary only": "stationary",
            "Exponential and Stationary Phase": "exponential+stationary",
            "Low average RPM": "low expression"}  # fmt: skip
    units, bad, mixed = [], [], 0
    for r in t.itertuples(index=False):
        num, strand, acc = r[0], r[1], r[4]
        a, b = acc.split("_to_")
        if a in idx and b in idx:
            i, j = sorted((idx[a], idx[b]))
            sub = f.iloc[i : j + 1]
        else:  # fall back to the TU's coordinates
            sub = f[(f["Start"] <= r[7]) & (f["End"] >= r[6])]
        g = sub[sub["Category"] != "Intergenic"]
        # Each TU is one transcript, so keep genes of one strand. The Strand column of
        # Table S7 disagrees with its own member genes for many TUs, so use the strand
        # carried by most member genes and fall back to the column on a tie.
        c = Counter(g["Strand"])
        if len(c) > 1:
            mixed += 1
            col = "+" if strand == "Forward" else "-"
            top = sorted(c.items(), key=lambda kv: (-kv[1], kv[0] != col))[0][0]
            g = g[g["Strand"] == top]
        if g.empty:
            bad.append((acc, "TU contains no gene feature"))
            continue
        label = cond.get(r[-1], str(r[-1]))
        units.append((f"TU{num}", list(g["Accession Number"]), label))
    note = f"H37Rv NC_000962.2-era TubercuList tags; {mixed} TUs spanned genes on both strands"
    return units, bad, note


def read_genbank_cds(path: Path) -> dict[str, str]:
    """locus_tag -> translation for CDS features of a GenBank flat file (parsed, not executed)."""
    out, feat, cur, key = {}, None, None, None
    in_feat = False
    for line in open(path):
        if line.startswith("FEATURES"):
            in_feat = True
            continue
        if line.startswith("ORIGIN"):
            break
        if not in_feat:
            continue
        if line[5:6] != " ":
            if feat == "CDS" and cur.get("locus_tag") and cur.get("translation"):
                out[cur["locus_tag"]] = cur["translation"]
            feat, cur, key = line[5:21].strip(), {}, None
            continue
        s = line[21:].rstrip("\n")
        if s.startswith("/"):
            k, _, v = s[1:].partition("=")
            key = k
            cur[k] = v.strip('"')
        elif key == "translation":
            cur[key] += s.strip().strip('"')
    if feat == "CDS" and cur.get("locus_tag") and cur.get("translation"):
        out[cur["locus_tag"]] = cur["translation"]
    return out


def map_mt_to_rv(diamond: str, min_ident: float = 95.0) -> tuple[dict[str, list[str]], dict]:
    """Map CDC1551 MT tags to H37Rv Rv tags by protein similarity.

    Hits need identity >= min_ident and an alignment covering >= 50% of either protein (so
    fragments of a gene split by a frameshift map to the whole gene). An MT protein maps to
    its best hit, ties between near-equal paralogs broken by synteny, plus to any H37Rv
    protein within two genes of it that it covers over >= 80% of that protein's length (so an
    MT gene fused relative to H37Rv maps to both parts).
    """
    prot = read_genbank_cds(RAW / "remap2016" / "AE000516.gbk")
    with tempfile.TemporaryDirectory() as tmp:
        q = Path(tmp) / "mt.faa"
        q.write_text("".join(f">{k}\n{v}\n" for k, v in prot.items()))
        db, hits = Path(tmp) / "rv.dmnd", Path(tmp) / "hits.tsv"
        subprocess.run(
            [diamond, "makedb", "--in", str(PROTEINS), "-d", str(db), "--quiet"], check=True
        )
        subprocess.run([diamond, "blastp", "-q", str(q), "-d", str(db), "-o", str(hits), "--quiet",
                        "--max-target-seqs", "10", "--evalue", "1e-10", "--threads", str(os.cpu_count() or 1),
                        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "bitscore"],
                       check=True)  # fmt: skip
        h = pd.read_csv(hits, sep="\t", header=None,
                        names=["q", "s", "pid", "len", "qlen", "slen", "bits"])  # fmt: skip
    h = h[h.pid >= min_ident].sort_values(["q", "bits"], ascending=[True, False])
    h["cov"] = [max(a / b, a / c) for a, b, c in zip(h["len"], h["qlen"], h["slen"])]
    h = h[(h["cov"] >= 0.5)]
    rv_pos = {i: n for n, i in enumerate(pd.read_csv(GENES, sep="\t", usecols=["id"])["id"])}
    mt_order = list(prot)  # GenBank feature order = genome order
    mt_pos = {m: n for n, m in enumerate(mt_order)}
    cands = {q: grp for q, grp in h.groupby("q", sort=False)}
    # Paralogs (IS6110, PE/PPE, duplicated hypotheticals) can match several Rv genes equally
    # well. Resolve such ties by synteny: CDC1551 and H37Rv are colinear, so pick the
    # candidate nearest to where the uniquely mapped neighbours of the MT gene landed.
    near_best = {q: g[g.bits >= 0.95 * g.bits.iloc[0]] for q, g in cands.items()}
    unique = {q: rv_pos[g.s.iloc[0]] for q, g in near_best.items() if len(g) == 1}
    out: dict[str, list[str]] = {}
    ties = off = 0
    for q, grp in cands.items():
        nb = near_best[q]
        i = mt_pos[q]
        flank = [unique[m] for m in mt_order[max(0, i - 10) : i + 11] if m in unique and m != q]
        exp = sorted(flank)[len(flank) // 2] if flank else None
        if len(nb) == 1:
            primary = nb.s.iloc[0]
        else:
            ties += 1
            if exp is None:
                continue  # ambiguous paralog with no anchor: leave unmapped
            primary = min(nb.s, key=lambda s: abs(rv_pos[s] - exp))
        # a small extra ORF or fragment whose best hit is a distant paralog: take the nearest
        # acceptable hit instead, or leave it unmapped if every hit is off the syntenic block
        if exp is not None and abs(rv_pos[primary] - exp) > 30:
            near = min(grp.s, key=lambda s: abs(rv_pos[s] - exp))
            if abs(rv_pos[near] - exp) > 30:
                off += 1
                continue
            primary = near
        rv = [primary]
        # an MT gene fused relative to H37Rv also covers the neighbouring Rv gene(s)
        for r in grp.itertuples():
            if r.s not in rv and r.len / r.slen >= 0.8 and abs(rv_pos[r.s] - rv_pos[primary]) <= 2:
                rv.append(r.s)
        out[q] = rv
    stats = {"cdc1551_proteins": len(prot), "mapped": len(out), "paralog_ties": ties, "off_synteny": off,
             "to_several_rv": sum(len(v) > 1 for v in out.values())}  # fmt: skip
    return out, stats


def remap(gm: GeneMap, diamond: str):
    d = RAW / "remap2016"
    mt2rv, stats = map_mt_to_rv(diamond)
    units, bad = [], []
    for fname, label, prefix in (
        ("mmc3.xlsx", "exponential", "exp"),
        ("mmc4.xlsx", "stationary", "stat"),
    ):
        t = pd.read_excel(d / fname)
        for r in t.itertuples(index=False):
            name, members = str(r[0]), r[7]
            if "not expressed" in name or not isinstance(members, str):
                continue
            mts = [m.strip() for m in members.split(",") if m.strip()]
            rv, miss = [], []
            for m in mts:
                if m in mt2rv:
                    rv.extend(x for x in mt2rv[m] if x not in rv)
                else:
                    miss.append(m)
            for m in miss:
                bad.append((m, f"{prefix}:{name}: no H37Rv protein match"))
            if rv:
                units.append((f"{prefix}:{name}", rv, label))
            else:
                bad.append((f"{prefix}:{name}", "whole unit unmapped"))
    note = (
        f"CDC1551 AE000516.2 MT tags mapped by DIAMOND ({stats['mapped']}/{stats['cdc1551_proteins']}"
        f" CDC1551 proteins mapped, {stats['to_several_rv']} to >1 Rv gene,"
        f" {stats['paralog_ties']} paralog ties resolved by synteny, {stats['off_synteny']} off-synteny hits dropped)"
    )
    return units, bad, note, True  # True: members are already Rv ids


# ----------------------------------------------------------------------------- writing
def write_set(key: str, units, bad, gm: GeneMap, premapped: bool = False) -> dict:
    gm.how.clear()
    rows, unmapped, seen_units = [], list(bad), 0
    multi, genes = 0, set()
    for uid, members, cond in units:
        ids = []
        for m in members:
            g = m if premapped and m in gm.ids else gm(m)
            if g is None:
                unmapped.append((m, f"{uid}: not in mtb.genes.tsv"))
            elif g not in ids:
                ids.append(g)
        if not ids:
            continue
        seen_units += 1
        multi += len(ids) >= 2
        genes.update(ids)
        ids.sort(key=gm.order.get)
        rows += [(g, uid, cond) for g in ids]
    pd.DataFrame(rows, columns=["gene", "operon", "condition"]).to_csv(
        OUT / f"{key}.tsv", sep="\t", index=False
    )
    pd.DataFrame(unmapped, columns=["source_id", "reason"]).to_csv(
        OUT / f"{key}.unmapped.tsv", sep="\t", index=False
    )
    ids_unmapped = sorted(
        {u for u, why in unmapped if "whole unit" not in why and "range" not in why}
    )
    return {"key": key, "units": seen_units, "units_2plus": multi, "genes_covered": len(genes),
            "rows": len(rows), "unmapped_ids": len(ids_unmapped),
            "unmapped_examples": ",".join(ids_unmapped[:8]),
            "rename_or_alias": ";".join(f"{k}={v}" for k, v in gm.how.items() if k != "exact")}  # fmt: skip


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--refresh", action="store_true", help="download again even if files exist")
    ap.add_argument(
        "--diamond", default=None, help="DIAMOND executable (for the REMap MT-to-Rv mapping)"
    )
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    fetch_all(args.refresh)
    gm = GeneMap(GENES)
    diamond = (
        args.diamond
        or shutil.which("diamond")
        or str(Path.home() / "miniconda3/envs/ocb-tools/bin/diamond")
    )
    summary = []
    for key, fn in (("roback2007", roback), ("uplekar2013", uplekar), ("remap2016", remap)):
        res = fn(gm, diamond) if key == "remap2016" else fn(gm)
        units, bad, note = res[:3]
        s = write_set(key, units, bad, gm, premapped=len(res) > 3)
        s["source_ids"] = note
        summary.append(s)
        print("  ".join(f"{k}={v}" for k, v in s.items()))
    pd.DataFrame(summary).to_csv(OUT / "SUMMARY.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
