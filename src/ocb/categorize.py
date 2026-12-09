"""Assign each sample a broad condition class, so the scatter plot can be read by group.

Usage:  python -m ocb.categorize CONFIG [dataset ...]

A scatter of 2,500 points with one colour tells you the correlation and nothing else. The
same points split by condition show *where* a correlation comes from: two genes can track
each other across every condition, or only under one stress, and those mean different
things about whether they share a transcript.

Reads the sample table the harvest wrote (sample, gse, title, source, characteristics) and
writes ``expression_<dataset>_categories.tsv`` alongside it, one row per sample with the
class, the keyword that decided it, and whether that keyword came from the sample's own
text or from the series title. Nothing is downloaded: the harvest already kept the text.

The rules below are ordered and the first match wins, so put the specific before the
general. They are written for bacteria in general rather than any one organism: a
per-example script can pass ``extra`` to prepend its own. The ordering matters more than it
looks. "Mutant vs wild type" sits late because a deletion strain is usually grown under
some other condition that is the more interesting label, and "Growth phase" sits last
because almost every sample mentions a time or an OD somewhere.
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

OTHER = "Other / reference"

# (class, regex). Order is priority.
DEFAULT_RULES: list[tuple[str, str]] = [
    (
        "Infection / host",
        r"macrophage|in vivo|mouse|mice|murine|host|infect|epitheli|"
        r"caco-?2|thp-?1|dendritic|patient|urine|gut|colonisation|colonization",
    ),
    (
        "Drugs / antibiotics",
        r"antibiotic|\bdrug|inhibitor|ampicillin|kanamycin|chloramphenicol|tetracycline|"
        r"rifampic|rifampin|ciprofloxacin|norfloxacin|novobiocin|nalidixic|erythromycin|"
        r"gentamicin|streptomycin|spectinomycin|trimethoprim|vancomycin|polymyxin|colistin|"
        r"bacitracin|nisin|daptomycin|linezolid|azithromycin|mitomycin|\bmic\b|bicyclomycin",
    ),
    (
        "Anaerobic / oxygen / respiration",
        r"anaerob|aerob|hypox|oxygen|microaerob|nitrate respiration|fumarate respiration|"
        r"nitric oxide|\bno donor|electron acceptor|respiratory chain",
    ),
    (
        "Metals / iron",
        r"\biron\b|\bfe\b|ferric|ferrous|zinc|copper|\bmetal|siderophore|enterobactin|"
        r"manganese|nickel|cobalt|cadmium|magnesium limitation|\bfur\b",
    ),
    (
        "Stress: acid / oxidative / envelope / heat",
        r"acid shock|acid stress|low ph|\bph ?\d|oxidative|hydrogen peroxide|h2o2|peroxide|"
        r"paraquat|diamide|heat shock|cold shock|heat stress|thermal|\bsds\b|detergent|"
        r"osmotic|\bnacl\b|salt stress|sorbitol|envelope stress|cell wall stress|uv\b|"
        r"radiation|ethanol|solvent|\bstress\b",
    ),
    (
        "Carbon source / nutrient shift",
        r"carbon source|glucose|glycerol|acetate|succinate|lactose|arabinose|xylose|"
        r"maltose|galactose|fructose|sorbitol|pyruvate|fatty acid|minimal medium|"
        r"\bm9\b|\blb\b|rich medium|diauxic|nitrogen source|amino acid",
    ),
    (
        "Starvation / stationary phase",
        r"starv|nutrient limitation|limitation|depriv|stationary|\bpbs\b|"
        r"carbon limitation|phosphate limitation|nitrogen limitation",
    ),
    (
        # Named for the behaviour, not for one organism's version of it: the same rule
        # catches sporulation and competence in B. subtilis and biofilm, swarming and
        # quorum sensing in P. aeruginosa, which does not sporulate at all.
        "Development: biofilm, motility, sporulation",
        r"sporulat|spore|germinat|competen|biofilm|pellicle|swarm|motilit|flagell|"
        r"chemotaxis|quorum|aggregat",
    ),
    (
        "Induction / overexpression",
        r"overexpress|over-express|induc(e|tion|ible)|\biptg\b|arabinose induction|"
        r"anhydrotetracycline|\batc\b|plasmid|reporter|synthetic circuit|promoter library",
    ),
    (
        "Mutant vs wild type",
        r"mutant|knock.?out|knock.?down|deletion|\bdelta|δ|\bko\b|disrupt|::|transposon|"
        r"complement|crispri|\bwild.?type\b|\bwt\b",
    ),
    (
        # Explicit growth-phase language only. A bare duration is deliberately not here:
        # "0 hour" alone matched 922 samples of the inducer study GSE206047 and buried
        # them under Growth phase, when the series title says plainly what was done to
        # them. A timestamp says when a sample was taken, not what the experiment varied,
        # so samples carrying only a time now fall through to the series text.
        "Growth phase / time course",
        r"growth phase|log phase|logarithmic|exponential|mid-?log|stationary phase|"
        r"time.?course|growth curve|\bod ?600|\bod ?= ?\d|diauxie",
    ),
]

FIELDS = ["sample", "gse", "category", "keyword", "level", "title", "series_title"]


def compile_rules(extra: list[tuple[str, str]] | None = None):
    return [(c, re.compile(p, re.I)) for c, p in (list(extra or []) + DEFAULT_RULES)]


def classify(own: str, series: str, rules) -> tuple[str, str, str]:
    """(class, the keyword that matched, whether it came from the sample or the series).

    The sample's own text is tried first and completely, before falling back to the series
    title. A series called "response to acid stress" would otherwise label its untreated
    controls as acid stress too, which is exactly backwards for a control.
    """
    for text, level in ((own, "sample"), (series, "series")):
        if not text:
            continue
        for name, pat in rules:
            m = pat.search(text)
            if m:
                return name, m.group(0).strip(), level
    return OTHER, "", ""


def categorize(samples: Path, out: Path, extra=None, series: Path | None = None) -> dict:
    """``series`` is the harvest's series table; its titles are joined on gse when the
    sample table has no series_title of its own. Without them the series-level fallback
    silently never fires, and everything a sample's own text does not describe lands in
    "Other" instead of the class its experiment actually belongs to."""
    rules = compile_rules(extra)
    titles: dict[str, str] = {}
    if series and series.exists():
        with open(series, newline="") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r.get("title"):
                    titles[r.get("series") or r.get("gse", "")] = r["title"]
    counts: dict[str, int] = {}
    rows = []
    with open(samples, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            own = " ; ".join(str(r.get(k) or "") for k in ("title", "source", "characteristics"))
            series = str(r.get("series_title") or titles.get(r.get("gse", ""), ""))
            cat, kw, level = classify(own, series, rules)
            counts[cat] = counts.get(cat, 0) + 1
            rows.append({"sample": r.get("sample") or r.get("gsm"), "gse": r.get("gse", ""),
                         "category": cat, "keyword": kw, "level": level,
                         "title": r.get("title", ""), "series_title": series})  # fmt: skip
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, FIELDS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return counts


def main() -> int:
    from ocb.config import load_config

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("config")
    ap.add_argument("datasets", nargs="*")
    args = ap.parse_args()
    cfg = load_config(args.config)
    data = cfg.path.parent / "data"
    keys = args.datasets or [d["key"] for d in (cfg.raw.get("expression") or [])]
    for key in keys:
        src = data / f"expression_{key}_samples.tsv"
        if not src.exists():
            print(f"{src}: not found, skipped")
            continue
        counts = categorize(src, data / f"expression_{key}_categories.tsv",
                            series=data / f"expression_{key}_series.tsv")  # fmt: skip
        total = sum(counts.values())
        print(f"{key}: {total} samples")
        for c, n in sorted(counts.items(), key=lambda kv: -kv[1]):
            print(f"  {n:>5}  {n / total:4.0%}  {c}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
