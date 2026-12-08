"""Download proChIPdb ChIP-exo binding and convert it to a regulator track.

Usage:  python -I fetch_regulators.py [--refresh]

Raw downloads go to ./data/regulators/raw/ (git-ignored), with URLs, access dates and
SHA256 in ./data/regulators/PROVENANCE.tsv. Writes ./data/regulators/targets.tsv with
``regulator  target  distance  effect  effect_size  effect_p``: one row per
regulator-gene pair, both as b-numbers.

Source: proChIPdb, Decker KT, Gao Y, Rychel K, et al. Nucleic Acids Res. 2022;50:D1077,
doi:10.1093/nar/gkab1043, from the github.com/SBRG/ChIPdb repository, MIT licensed
(Zenodo mirror 10.5281/zenodo.5545676 is CC BY 4.0). Pinned to a commit, because the
repository is a live GitHub Pages deployment and ``main`` moves.

Why this one, having read the alternatives:

  The direct analogue of the Minch 2015 compendium that the tuberculosis example uses is
  Lally et al. 2025, Nat Commun 16:4255, from the same senior author: 139 transcription
  factors and 7,791 binding regions. It cannot be used here. It is CC BY-NC-**ND**, and
  reformatting its table into browser tracks is precisely the "adapted material" the ND
  clause forbids. Cite and link it; do not bundle it.

  proChIPdb is MIT, its peaks are already on NC_000913.3 so nothing is lifted, and its
  binding tables already name the bound genes as b-numbers, so no promoter-window
  assignment has to be invented here.

Two traps, both real:
  * The URL printed in the paper, prochipdb.org, no longer resolves; the live site is
    prochipdb.com. Neither is used here: the data comes from the git repository.
  * data/e_coli/NC_000913.3/annotation/tfbs.gff looks tempting, with 201 transcription
    factor labels, but it states no provenance, is probably RegulonDB-derived, and its
    strand and score columns are empty. It is deliberately not read.

What is missing compared with the tuberculosis track, and should not be glossed over:
proChIPdb is binding only. Minch et al. paired every ChIP-seq experiment with matched
overexpression, which is what lets that browser say what happened to a bound gene when
its regulator was induced. There is no such companion here, so the effect columns are
empty and the correlation computed at build time carries the weight on its own.

Downloaded files are only parsed, never executed. Run with ``python -I``.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from ocb.sources import GeneMap, Provenance, write_summary  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "regulators"
RAW = OUT / "raw"
GENES = HERE / "work" / "eco.genes.tsv"

SHA = "cd0946db96ce7debe57e81cf529a8ca5df62de29"  # SBRG/ChIPdb, pinned 2026-12-08
TREE = f"https://api.github.com/repos/SBRG/ChIPdb/git/trees/{SHA}?recursive=1"
RAWBASE = f"https://raw.githubusercontent.com/SBRG/ChIPdb/{SHA}/"
TABLE_DIR = "data/e_coli/NC_000913.3/table/"


def tf_name(filename: str) -> str:
    """``arca-1_M9+ace_binding_table.json`` -> ``arca``.

    The suffix after the TF is a replicate number and then the growth condition; both are
    recorded per row, so the regulator itself is just the leading token.
    """
    stem = filename.split("_")[0]
    return stem.rsplit("-", 1)[0] if stem.rsplit("-", 1)[-1].isdigit() else stem


def parse_meme(text: str) -> list[dict]:
    """Every letter-probability matrix in a MEME file, best (lowest E) first."""
    out = []
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if not line.startswith("letter-probability matrix"):
            continue
        w = re.search(r"w=\s*(\d+)", line)
        n = re.search(r"nsites=\s*(\d+)", line)
        e = re.search(r"E=\s*(\S+)", line)
        if not w:
            continue
        rows = []
        for ln in lines[i + 1 : i + 1 + int(w.group(1))]:
            vals = [float(v) for v in ln.split()]
            if len(vals) == 4:
                rows.append(vals)
        if len(rows) == int(w.group(1)):
            out.append({"pwm": rows, "n_sites": int(n.group(1)) if n else "",
                        "e_value": e.group(1) if e else ""})  # fmt: skip
    def key(m):
        try:
            return float(m["e_value"])
        except (TypeError, ValueError):
            return float("inf")
    return sorted(out, key=key)


def consensus_of(pwm: list[list[float]]) -> str:
    """IUPAC-ish consensus: capital where one base dominates, lower where it merely leads,
    n where no base does. The same convention the tuberculosis motifs use, so the two
    organisms' logos read alike."""
    letters = "ACGT"
    out = []
    for col in pwm:
        top = max(range(4), key=lambda k: col[k])
        p = col[top]
        out.append("n" if p < 0.4 else letters[top] if p >= 0.6 else letters[top].lower())
    return "".join(out)


def gene_spans(path: Path) -> dict[str, tuple[int, int, str]]:
    out = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["id"]] = (int(r["start"]), int(r["end"]), r["strand"])
    return out


def distance_to_start(peak_mid: float, span: tuple[int, int, str]) -> int:
    """Signed distance from a peak centre to the gene's start codon; negative = upstream."""
    start, end, strand = span
    return int(round(peak_mid - start)) if strand == "+" else int(round(end - peak_mid))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--refresh", action="store_true")
    args = ap.parse_args()
    if not GENES.exists():
        raise SystemExit(f"{GENES} not found: run `ocb build --stage ingest config.yaml` first")
    gm = GeneMap(GENES)
    spans = gene_spans(GENES)
    prov = Provenance(OUT / "PROVENANCE.tsv")

    tree = json.loads(
        prov.fetch("prochipdb", "tree.json", TREE, RAW, note=f"SBRG/ChIPdb tree at {SHA[:12]}",
                   refresh=args.refresh).read_text()  # fmt: skip
    )
    tables = sorted(
        x["path"] for x in tree.get("tree", [])
        if x["type"] == "blob" and x["path"].startswith(TABLE_DIR)
        and x["path"].endswith("_binding_table.json")
    )  # fmt: skip
    print(f"{len(tables)} binding tables in the pinned commit")

    rows: list[tuple] = []
    sites: list[tuple] = []
    seen: set[tuple[str, str]] = set()
    unmapped_tf: set[str] = set()
    tfs: set[str] = set()
    for path in tables:
        name = path.rsplit("/", 1)[-1]
        raw = prov.fetch("prochipdb", name, RAWBASE + urllib.parse.quote(path), RAW / "tables",
                         note="proChIPdb binding table", refresh=args.refresh)  # fmt: skip
        stem = tf_name(name)
        # "h-ns" is the gene hns; proChIPdb hyphenates a few names the annotation does not.
        tf_gene = gm(stem) or gm(stem.replace("-", ""))
        if tf_gene is None:
            unmapped_tf.add(stem)
            continue
        tfs.add(tf_gene)
        try:
            recs = json.loads(raw.read_text())
        except json.JSONDecodeError:
            continue
        for rec in recs:
            mid = rec.get("binding_peak_center")
            if mid is None:
                a, b = rec.get("binding_peak_start"), rec.get("binding_peak_end")
                mid = (a + b) / 2 if a is not None and b is not None else None
            for locus in str(rec.get("target_locus") or "").split(","):
                target = gm(locus.strip())
                if target is None or (tf_gene, target) in seen:
                    continue
                seen.add((tf_gene, target))
                d = distance_to_start(mid, spans[target]) if mid is not None else ""
                rows.append((tf_gene, target, d, "", "", ""))
                # The same peaks, in the site-track format, so they can be drawn along the
                # figure. chip=True and precision=1 because these are measured occupancy,
                # not motif matches: the columns exist to say how often a *prediction* was
                # confirmed, and a measurement is confirmed by construction.
                sites.append((tf_gene, target, d, rec.get("strand") or "+",
                              rec.get("binding_peak_strength", ""), "", "", "True", "1.0"))
    OUT.mkdir(parents=True, exist_ok=True)
    header = (
        "# Transcription-factor binding from ChIP-exo and ChIP-seq, proChIPdb\n"
        "# (Decker et al. 2022, NAR 50:D1077), github.com/SBRG/ChIPdb at "
        f"{SHA[:12]}, MIT licence.\n"
        "# Peaks are already on NC_000913.3; target_locus is taken as published, so the\n"
        "# promoter-window assignment is proChIPdb's, not ours. distance is the signed\n"
        "# offset from the peak centre to the target's start codon, negative upstream.\n"
        "# The effect columns are empty: unlike Minch 2015 for M. tuberculosis, there is\n"
        "# no matched overexpression experiment, so binding here says a regulator binds a\n"
        "# promoter, not that it changes that gene's transcription.\n"
    )
    with open(OUT / "targets.tsv", "w", newline="") as fh:
        fh.write(header)
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["regulator", "target", "distance", "effect", "effect_size", "effect_p"])
        w.writerows(sorted(rows))
    # Motifs. proChIPdb ships the MEME-ChIP output it derived from its own peaks, so the
    # logos come from the same experiments as the sites and nothing has to be re-derived
    # here. Note the difference from the tuberculosis track, which re-ran MEME over the
    # strongest peaks per regulator: the peak weighting behind these matrices is
    # proChIPdb's, taken as published rather than chosen by us.
    motif_rows: list[tuple] = []
    best: dict[str, tuple] = {}
    memes = sorted(
        x["path"] for x in tree.get("tree", [])
        if x["type"] == "blob" and "NC_000913.3/meme-chip/" in x["path"]
        and x["path"].endswith("/combined.meme")
    )  # fmt: skip
    print(f"{len(memes)} MEME motif files")
    for path in memes:
        d = path.split("/meme-chip/")[1].split("/")[0]
        stem = tf_name(d + "_x")
        tf_gene = gm(stem) or gm(stem.replace("-", ""))
        if tf_gene is None:
            continue
        name = f"{d.replace('/', '_')}.combined.meme"
        raw = prov.fetch("prochipdb", name, RAWBASE + urllib.parse.quote(path), RAW / "meme",
                         note="proChIPdb MEME-ChIP motif", refresh=args.refresh)  # fmt: skip
        found = parse_meme(raw.read_text(errors="replace"))
        if not found:
            continue
        m = found[0]
        try:
            ev = float(m["e_value"])
        except (TypeError, ValueError):
            ev = float("inf")
        if tf_gene not in best or ev < best[tf_gene][0]:
            best[tf_gene] = (ev, m)
    for tf_gene, (_, m) in sorted(best.items()):
        pwm = ";".join(",".join(f"{v:.4f}" for v in col) for col in m["pwm"])
        motif_rows.append((tf_gene, consensus_of(m["pwm"]), m["e_value"], m["n_sites"], pwm))
    with open(OUT / "motifs.tsv", "w", newline="") as fh:
        fh.write("# Binding motifs from proChIPdb's MEME-ChIP output (SBRG/ChIPdb at "
                 f"{SHA[:12]}, MIT).\n"
                 "# One matrix per regulator: the lowest-E motif across that regulator's\n"
                 "# experiments. The peak set and weighting behind each matrix are\n"
                 "# proChIPdb's own, taken as published; unlike the tuberculosis track these\n"
                 "# were not re-derived here from the strongest peaks.\n"
                 "# consensus: capital where one base holds >= 60% of the column, lower where\n"
                 "# it merely leads, n where none reaches 40%.\n")
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["regulator", "consensus", "e_value", "n_sites", "pwm"])
        w.writerows(motif_rows)

    with open(OUT / "sites.tsv", "w", newline="") as fh:
        fh.write("# The same proChIPdb peaks as targets.tsv, as a drawable site track.\n"
                 "# These are measured ChIP-exo occupancy, not motif predictions, so chip is\n"
                 "# always True and precision always 1: those columns exist to record how often\n"
                 "# a predicted site was confirmed, which does not apply to a measurement.\n"
                 "# offset is the signed distance from the peak centre to the target's start.\n")
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["regulator", "target", "offset", "strand", "score", "p",
                    "matched_sequence", "chip", "precision"])
        w.writerows(sorted(sites))
    prov.write()
    stats = [{"key": "prochipdb", "tables": len(tables), "regulators": len(tfs),
              "pairs": len(rows), "sites": len(sites),
              "motifs": len(motif_rows), "unmapped_tf_names": len(unmapped_tf),
              "unmapped_examples": ",".join(sorted(unmapped_tf)[:8])}]  # fmt: skip
    write_summary(OUT / "SUMMARY.tsv", stats)
    s = stats[0]
    print(f"{s['regulators']} regulators, {s['pairs']} regulator-target pairs")
    if unmapped_tf:
        print(f"  {s['unmapped_tf_names']} file prefixes were not gene names: "
              f"{s['unmapped_examples']}")  # fmt: skip


if __name__ == "__main__":
    main()
