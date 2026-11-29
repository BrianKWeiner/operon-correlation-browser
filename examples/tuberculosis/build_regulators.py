"""Build the regulator tables of the TB example from the Minch et al. 2015 supplement.

Usage:  python -I build_regulators.py [--si DIR] [--pwm-dir DIR]

Writes, from Supplementary Tables 3 and 4 of Minch KJ et al., "The DNA-binding network of
Mycobacterium tuberculosis", Nat Commun 2015;6:5829 (CC BY 4.0):

  data/regulators/targets.tsv
      One row per regulator-target pair bound in the -150/+70 promoter window (Table 3):
      distance of the peak from the target's start, and what happened to that gene when the
      regulator was overexpressed (effect IND / REP / no / NA, with its log2 fold change and
      p-value). These are the TFOE measurements reported in that table, not an inference.

  data/regulators/motifs.tsv
      One row per regulator with a consensus motif (Table 4, the unforced search on all peaks).
      With --pwm-dir, position weight matrices rebuilt from the peak sequences are merged in
      (see /data/github/tb_tf_structure); a consensus string is used where no matrix exists.

The supplement is downloaded if absent. Inputs are read as data only.
"""

from __future__ import annotations

import argparse
import urllib.request
from pathlib import Path

import openpyxl
import pandas as pd

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "regulators"
BASE = ("https://static-content.springer.com/esm/art%3A10.1038%2Fncomms6829/MediaObjects/"
        "41467_2015_BFncomms6829_MOESM{n}_ESM.xlsx")  # fmt: skip
FILES = {"peaks": 46, "targets": 48, "motifs": 49}  # MOESM numbers of Suppl. Tables 1, 3, 4
SEQCOL = "DNAseq (+/- 50nts from peak center)"
MIN_PEAKS = 20  # fewest peaks a regulator needs before a matrix is derived
MEME_PEAKS = 120  # strongest peaks used per regulator (MEME time grows with the input)


def fetch(si: Path, which: str) -> Path:
    si.mkdir(parents=True, exist_ok=True)
    p = si / f"si_{FILES[which]}.xlsx"
    if not p.exists():
        url = BASE.format(n=FILES[which])
        print(f"downloading {url}")
        req = urllib.request.Request(url, headers={"User-Agent": "ocb-build-regulators"})
        with urllib.request.urlopen(req, timeout=120) as r, open(p, "wb") as fh:  # noqa: S310
            fh.write(r.read())
    return p


def sheet(path: Path) -> pd.DataFrame:
    ws = openpyxl.load_workbook(path, read_only=True)["Sheet1"]
    rows = list(ws.iter_rows(min_row=3, values_only=True))
    hdr = [h for h in rows[0] if h]
    return pd.DataFrame([r[: len(hdr)] for r in rows[1:] if r[0]], columns=hdr)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--si", type=Path, default=HERE / "data" / "minch2015",
                    help="where the supplementary workbooks are kept")  # fmt: skip
    ap.add_argument("--pwm-dir", type=Path, help="directory of rebuilt PWMs")
    ap.add_argument("--meme", type=Path, metavar="BIN",
                    help="derive matrices from the peaks with MEME in this bin dir")  # fmt: skip
    ap.add_argument("--work", type=Path, default=HERE / "work" / "motifs",
                    help="scratch directory for the MEME runs")  # fmt: skip
    ap.add_argument("--scan", type=Path, metavar="BIN",
                    help="scan promoters with FIMO from this bin dir")  # fmt: skip
    ap.add_argument("--genome", type=Path, help="reference GenBank (.gbk.gz) for --scan")
    ap.add_argument("--genes", type=Path, default=HERE / "work" / "mtb.genes.tsv",
                    help="gene table for --scan")  # fmt: skip
    ap.add_argument("--scan-p", type=float, default=1e-5,
                    help="FIMO p-value threshold for a reported site (default 1e-5)")  # fmt: skip
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    t = sheet(fetch(args.si, "targets"))
    cols = {c.lower(): c for c in t.columns}
    tgt = pd.DataFrame({
        "regulator": t[cols["regulator"]].astype(str).str.strip(),
        "target": t[cols["gene"]].astype(str).str.strip(),
        "distance": pd.to_numeric(t[cols["distance of peak from target"]], errors="coerce"),
        "effect": t[cols["differential expression in tfoe"]].astype(str).str.strip(),
        "effect_size": pd.to_numeric(t[cols["expression in tfoe"]], errors="coerce"),
        "effect_p": pd.to_numeric(t[cols["p.value of expression change"]], errors="coerce"),
    })  # fmt: skip
    tgt = tgt[tgt.regulator.str.match(r"^Rv")]
    tgt.loc[~tgt.effect.isin(["IND", "REP", "no"]), "effect"] = "NA"
    header = [
        "Regulator-target binding in the -150/+70 promoter window, with the effect of",
        "overexpressing the regulator. From Supplementary Table 3 of Minch et al. 2015,",
        "Nat Commun 6:5829, doi:10.1038/ncomms6829 (CC BY 4.0). Built by build_regulators.py.",
    ]
    write(tgt, OUT / "targets.tsv", header)

    m = sheet(fetch(args.si, "motifs"))
    m = m[(m["subset"] == "all") & (m["palindrome forced in search"] == "no")]
    mot = pd.DataFrame({
        "regulator": m["tf"].astype(str).str.strip(),
        "consensus": m["mot1_consensus"].astype(str).str.strip(),
        "e_value": pd.to_numeric(m["mot1_E-value"], errors="coerce"),
        "n_sites": pd.to_numeric(m["mot1_Nsites"], errors="coerce"),
        "pwm": "",
    })  # fmt: skip
    mot = mot[mot.regulator.str.match(r"^Rv") & (mot.consensus != "")]
    n_pwm = 0
    pwms: dict[str, str] = {}
    if args.pwm_dir:
        pwms.update(read_pwms(args.pwm_dir))
    if args.meme:
        pwms.update(meme_pwms(fetch(args.si, "peaks"), args.meme, args.work, pwms))
    if pwms:
        mot["pwm"] = mot.regulator.map(pwms).fillna("")
        n_pwm = int((mot.pwm != "").sum())
    mhdr = [
        "Binding motifs. consensus: Supplementary Table 4 of Minch et al. 2015 (CC BY 4.0),",
        "first motif of the unforced search over all peaks; capitals mark better-conserved",
        "positions. pwm: position weight matrix (A,C,G,T per position, positions separated by",
        "';') rebuilt from the same study's peak sequences with STREME, where available.",
    ]
    write(mot, OUT / "motifs.tsv", mhdr)
    print(f"{tgt.regulator.nunique()} regulators, {len(tgt)} target rows; "
          f"{len(mot)} motifs ({n_pwm} with a matrix)")  # fmt: skip
    if args.scan:
        scan_promoters(mot, tgt, args)


def meme_pwms(peaks_xlsx: Path, meme_bin: Path, work: Path, have: dict[str, str]) -> dict[str, str]:
    """Derive one matrix per regulator by running MEME on its own strongest peak sequences.

    MEME is the tool the source study used, and it is less conservative than STREME, so it
    yields a matrix for regulators whose motif STREME rejects (DosR among them).
    """
    import os
    from concurrent.futures import ProcessPoolExecutor

    p = sheet(peaks_xlsx)
    p["Score"] = pd.to_numeric(p["Score"], errors="coerce")
    p[SEQCOL] = p[SEQCOL].astype(str).str.upper()
    p = p[p[SEQCOL].str.fullmatch("[ACGT]+")]
    work.mkdir(parents=True, exist_ok=True)
    out: dict[str, str] = {}
    counts = p.groupby("Regulator").size()
    tfs = [t for t in sorted(counts[counts >= MIN_PEAKS].index) if str(t).startswith("Rv")]
    jobs = []
    for tf in tfs:
        d = work / str(tf)
        d.mkdir(exist_ok=True)
        if not (d / "meme.txt").exists():
            sub = p[p.Regulator == tf].sort_values("Score", ascending=False).head(MEME_PEAKS)
            (d / "peaks.fa").write_text(
                "".join(f">{tf}_{i}\n{s}\n" for i, s in enumerate(sub[SEQCOL]))
            )
            jobs.append((str(meme_bin), str(d)))
    if jobs:
        # One MEME run per regulator, spread over the cores: they are independent.
        workers = max(1, min(len(jobs), (os.cpu_count() or 4) - 2))
        print(f"running MEME on {len(jobs)} regulators across {workers} cores", flush=True)
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for n, _ in enumerate(ex.map(_run_meme, jobs), 1):
                if n % 10 == 0:
                    print(f"  MEME {n}/{len(jobs)}", flush=True)
    for tf in tfs:
        m = parse_meme(work / str(tf) / "meme.txt")
        if m:
            out[str(tf)] = m
    print(f"MEME matrices: {len(out)} of {len(tfs)} regulators with >= {MIN_PEAKS} peaks")
    return out


PROMOTER_UP = 300  # bp upstream, or to the previous gene, whichever reaches further
PROMOTER_IN = 50  # bp into the gene past its start


def promoters(genome: Path, genes: Path) -> list[tuple[str, str]]:
    """(gene id, promoter sequence) for every gene, read 5' to 3' on the gene's own strand."""
    import gzip
    import re

    g = pd.read_csv(genes, sep="\t").sort_values("start").reset_index(drop=True)
    chunks, inseq = [], False
    with gzip.open(genome, "rt") as fh:
        for line in fh:
            if line.startswith("ORIGIN"):
                inseq = True
                continue
            if inseq:
                if line.startswith("//"):
                    break
                chunks.append(re.sub(r"[^acgtACGTnN]", "", line))
    seq = "".join(chunks).upper()
    n = len(seq)
    comp = str.maketrans("ACGTN", "TGCAN")
    out = []
    for i, r in g.iterrows():
        if r.strand == "+":
            prev = int(g.end.iloc[i - 1]) if i > 0 else 0
            lo = max(int(r.start) - PROMOTER_UP - 1, min(prev, int(r.start) - 1))
            s = seq[max(0, lo) : min(n, int(r.start) + PROMOTER_IN)]
        else:
            nxt = int(g.start.iloc[i + 1]) if i + 1 < len(g) else n
            hi = min(int(r.end) + PROMOTER_UP + 1, max(nxt, int(r.end) + 1))
            s = seq[max(0, int(r.end) - PROMOTER_IN) : min(n, hi)].translate(comp)[::-1]
        if len(s) >= 20 and set(s) <= set("ACGT"):
            out.append((str(r.id), s))
    return out


def scan_promoters(mot: pd.DataFrame, tgt: pd.DataFrame, args) -> None:
    """Predicted binding sites in promoters, each carrying how often that regulator's
    predictions were confirmed by the ChIP experiment (its precision at this threshold).

    A predicted site the ChIP did not see is not necessarily wrong: the same sequence is bound
    in one part of the genome and not another, so the label is 'confirmed' or 'not seen'.
    """
    import subprocess

    if not args.genome:
        raise SystemExit("--scan needs --genome (the reference .gbk.gz)")
    work = args.work.parent
    work.mkdir(parents=True, exist_ok=True)
    prom = promoters(args.genome, args.genes)
    fa = work / "promoters.fa"
    fa.write_text("".join(f">{i}\n{s}\n" for i, s in prom))
    have = mot[mot.pwm.astype(str) != ""]
    mf = work / "tf_motifs.meme"
    lines = ["MEME version 4", "", "ALPHABET= ACGT", "", "strands: + -", "",
             "Background letter frequencies", "A 0.17 C 0.33 G 0.33 T 0.17", ""]  # fmt: skip
    for _, r in have.iterrows():
        cols = [c for c in str(r.pwm).split(";") if c]
        nsites = int(r.n_sites) if pd.notna(r.n_sites) else 20
        hdr_line = f"letter-probability matrix: alength= 4 w= {len(cols)} nsites= {nsites} E= 0"
        lines += [f"MOTIF {r.regulator}", hdr_line]
        lines += [" " + " ".join(f"{float(v):.6f}" for v in c.split(",")) for c in cols]
        lines.append("")
    mf.write_text("\n".join(lines))
    oc = work / "fimo_promoters"
    subprocess.run([str(args.scan / "fimo"), "--oc", str(oc), "--verbosity", "1",
                    "--thresh", str(args.scan_p), str(mf), str(fa)],
                   check=False, capture_output=True)  # fmt: skip
    f = pd.read_csv(oc / "fimo.tsv", sep="\t", comment="#").dropna(subset=["sequence_name"])
    f = f.rename(columns={"motif_id": "regulator", "sequence_name": "target"})
    f = f[f["p-value"] <= args.scan_p]
    f = f.sort_values("p-value").groupby(["regulator", "target"], as_index=False).first()
    chip = {tf: set(d.target) for tf, d in tgt.groupby("regulator")}
    f["chip"] = [t in chip.get(r, ()) for r, t in zip(f.regulator, f.target, strict=True)]
    prec = f.groupby("regulator").chip.mean().round(3)
    f["precision"] = f.regulator.map(prec)
    # Position is reported relative to the gene's start codon (negative = upstream).
    length = {i: len(s) for i, s in prom}
    f["offset"] = [int(st) - (length[t] - PROMOTER_IN) - 1
                   for st, t in zip(f.start, f.target, strict=True)]  # fmt: skip
    out = f[["regulator", "target", "offset", "strand", "score", "p-value", "matched_sequence",
             "chip", "precision"]].rename(columns={"p-value": "p"})  # fmt: skip
    out = out.sort_values(["regulator", "p"])
    hdr = [
        f"Predicted regulator binding sites in promoters ({PROMOTER_UP} bp upstream or to the",
        f"previous gene, whichever reaches further, plus {PROMOTER_IN} bp into the gene), found",
        f"with FIMO at p <= {args.scan_p:g} using the matrices in motifs.tsv. Built by",
        "build_regulators.py. offset: position of the site relative to the start codon",
        "(negative = upstream). chip: the ChIP experiment saw this regulator at this promoter.",
        "precision: the share of that regulator's predicted sites that ChIP confirmed, which is",
        "how much a prediction from that regulator is worth. A site ChIP did not see is not",
        "necessarily wrong; occupancy depends on more than sequence.",
    ]
    write(out, OUT / "predicted_sites.tsv", hdr)
    print(f"predicted sites: {len(out)} over {out.regulator.nunique()} regulators; "
          f"median precision {prec.median():.2f}, best {prec.max():.2f}")  # fmt: skip


def _run_meme(job: tuple[str, str]) -> None:
    """One MEME run, in its own process (module level so it can be pickled)."""
    import subprocess

    meme_bin, d = job
    subprocess.run(
        [str(Path(meme_bin) / "meme"), str(Path(d) / "peaks.fa"), "-dna", "-oc", d,
         "-mod", "zoops", "-nmotifs", "1", "-minw", "8", "-maxw", "20", "-revcomp",
         "-markov_order", "2"],
        check=False, capture_output=True,
    )  # fmt: skip


def parse_meme(txt: Path) -> str | None:
    """First motif of a MEME text output as 'a,c,g,t;...'."""
    if not txt.exists():
        return None
    lines = txt.read_text().splitlines()
    for i, line in enumerate(lines):
        if "letter-probability matrix" in line:
            rows = []
            for ln in lines[i + 1 :]:
                parts = ln.split()
                if len(parts) != 4:
                    break
                try:
                    rows.append(",".join(f"{float(x):.4f}" for x in parts))
                except ValueError:
                    break
            return ";".join(rows) if rows else None
    return None


def read_pwms(d: Path) -> dict[str, str]:
    """Rebuilt matrices: {regulator: 'a,c,g,t;a,c,g,t;...'}."""
    out = {}
    sites = d / "results" / "p2_sites.tsv"
    if not sites.exists():
        return out
    for tf in pd.read_csv(sites, sep="\t").tf:
        f = d / "results" / "p2_motifs" / str(tf) / "streme.txt"
        if not f.exists():
            continue
        rows, started = [], False
        for line in f.read_text().splitlines():
            if line.startswith("letter-probability"):
                started = True
                continue
            if started:
                parts = line.split()
                if len(parts) != 4:
                    break
                try:
                    rows.append(",".join(f"{float(x):.4f}" for x in parts))
                except ValueError:
                    break
        if rows:
            out[str(tf)] = ";".join(rows)
    return out


def write(df: pd.DataFrame, path: Path, header: list[str]) -> None:
    with open(path, "w") as fh:
        for line in header:
            fh.write(f"# {line}\n")
        df.to_csv(fh, sep="\t", index=False)
    print(f"wrote {path.relative_to(HERE)} ({len(df)} rows)")


if __name__ == "__main__":
    main()
