"""Assign each GEO microarray sample to a broad condition category.

Usage:  python -I categorize_samples.py

Reads the series matrix headers downloaded by build_expression.py (data/geo/series/)
and the samples table, and writes data/expression_microarray_categories.tsv with one
row per sample: sample, gse, category, the keyword that decided it, and whether it
came from the sample's own text or (failing that) the series description.

Rules are ordered keyword patterns; the first category whose pattern matches wins.
Sample-level text (title, source, characteristics, treatment) is tried before the
series title and summary. SERIES_OVERRIDES fixes series whose text misleads the
keywords; each was checked by reading the GEO series description.
"""

from __future__ import annotations

import csv
import gzip
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

# (category, regex). Order is priority: the first match wins.
RULES = [
    (
        "Infection / host",
        r"macrophage|in vivo|mouse|mice|murine|lung|sputum|granuloma|"
        r"host|infect|thp-?1|dendritic|guinea pig|rabbit|human cell|patient",
    ),
    (
        "Drugs / antibiotics",
        r"isoniazid|\binh\b|rifamp|\brif\b|ethambutol|streptomycin|"
        r"antibiotic|drug|bedaquiline|tmc207|pa-?824|pretomanid|moxifloxacin|ofloxacin|"
        r"thioridazine|compound|inhibitor|triclosan|ethionamide|cerulenin|vancomycin|"
        r"\bmic\b|linezolid|clofazimine|kanamycin|amikacin|capreomycin|pyrazinamide|"
        r"chlorpromazine|thiolactomycin|meropenem|clavulan",
    ),
    (
        "Hypoxia / NO / CO",
        r"hypox|anaerob|oxygen|wayne|\bnrp|nitric oxide|\bno donor|"
        r"\bdeta\b|deta/no|carbon monoxide|\bco\b exposure|dormancy|enduring|reaeration|"
        r"re-aeration|dosr|devr",
    ),
    (
        "TF induction / overexpression",
        r"overexpress|over-express|induction|induced|"
        r"\btfoe|transcription factor|tetracycline|anhydrotetracycline|\batc\b|"
        r"conditional",
    ),
    (
        "Mutant vs wild type",
        r"mutant|knock.?out|deletion|delta|δ|\bko\b|disrupt|"
        r"::|transposon|complement",
    ),
    (
        "Metals / iron",
        r"iron|\bfe\b|zinc|copper|metal|siderophore|mycobactin|"
        r"manganese|nickel|cadmium|cobalt",
    ),
    (
        "Stress: acid / oxidative / cell envelope",
        r"acid|\bph\b|low ph|oxidative|"
        r"hydrogen peroxide|h2o2|peroxide|diamide|heat|cold|\bsds\b|detergent|stress|"
        r"cell wall|envelope|osmotic|nacl|redox|nitrosative|nitrite|starch|uv|radiation",
    ),
    (
        "Carbon source / lipids",
        r"cholesterol|fatty acid|palmit|oleate|oleic|lipid|"
        r"glycerol|dextrose|glucose|acetate|propionate|butyrate|carbon source|"
        r"tween|triacylglycerol|odd.chain|valerate|lactate|pyruvate",
    ),
    (
        "Starvation / nutrient limitation",
        r"starv|nutrient|\bpbs\b|stationary|"
        r"phosphate limitation|nitrogen limitation|limitation|depriv",
    ),
    (
        "Growth phase / time course",
        r"growth phase|log phase|logarithmic|exponential|"
        r"mid-log|time course|time-course|growth curve|\bod\b|day \d|\d+ ?h(ours?)?\b",
    ),
    (
        "Biofilm / pellicle / other growth",
        r"biofilm|pellicle|aggregat|surface|"
        r"standing|roller|chemostat|continuous culture|slow growth",
    ),
]
COMPILED = [(c, re.compile(p, re.I)) for c, p in RULES]
OTHER = "Other / reference"

# Series whose keywords mislead; checked against the GEO series description.
DRUG, STRESS, MUT, TF = (
    "Drugs / antibiotics", "Stress: acid / oxidative / cell envelope",
    "Mutant vs wild type", "TF induction / overexpression",
)  # fmt: skip
STARV, OTHER_GROWTH = "Starvation / nutrient limitation", "Biofilm / pellicle / other growth"
SERIES_OVERRIDES: dict[str, str] = {
    "GSE13998": TF,  # RelE-family toxin overexpression, not a drug
    "GSE15976": STRESS,  # sigB response to SDS and diamide
    "GSE17835": STARV,  # nutrient starvation, M. tuberculosis vs M. bovis
    "GSE3201": OTHER,  # natural variation among isolates; reference-type comparison
    "GSE3999": OTHER_GROWTH,  # cord formation
    "GSE42293": STRESS,
    "GSE101048": STRESS,
    "GSE60376": STRESS,  # vitamin C (redox)
    "GSE68350": STRESS,
    "GSE77848": STRESS,
    "GSE75847": STRESS,  # DTT, reductive stress
    "GSE114045": STRESS,
    "GSE73877": STRESS,  # cumene hydroperoxide
    "GSE61579": STRESS,  # pH 4.5
    "GSE365": STRESS,  # DNA damage: UV, H2O2, mitomycin
    "GSE16618": DRUG,
    "GSE40917": DRUG,
    "GSE99098": DRUG,
    "GSE17424": DRUG,  # compounds
    "GSE46212": DRUG,  # compound screening
    "GSE42151": DRUG,  # TCA1 is a small molecule
    "GSE37840": MUT,  # whiB4 mutant
    "GSE8830": MUT,  # CRP-family regulator mutant
    "GSE72328": MUT,
    "GSE72329": MUT,
    "GSE78894": MUT,  # ATc-controlled TrxB2 depletion
    "GSE47834": MUT,  # ESX-3 conditional depletion
    "GSE64133": OTHER,
    "GSE64134": OTHER,  # Cas9 induced vs uninduced (tool control)
    "GSE19838": TF,  # constitutive DosR expression
    "GSE119105": STARV,
    "GSE67843": STARV,
    "GSE98821": STARV,  # amino acid starvation
    "GSE67445": STARV,  # arginine conditions
    "GSE57263": "Metals / iron",  # magnesium limitation
    "GSE37392": OTHER_GROWTH,  # pellicle
    "GSE72745": OTHER_GROWTH,  # growth without detergent
}
# Series where only generic matches (time points, strain notation) should fall back to
# the series' main theme; specific matches (hypoxia, stress, carbon...) are kept.
SERIES_DEFAULT: dict[str, str] = {
    "GSE1642": DRUG,  # Boshoff et al. 2004: responses to inhibitors of metabolism
}
GENERIC = {"Growth phase / time course", "Mutant vs wild type", TF, "Other / reference"}

SAMPLE_KEYS = ("!Sample_title", "!Sample_source_name_ch1", "!Sample_characteristics_ch1",
               "!Sample_treatment_protocol_ch1", "!Sample_description")  # fmt: skip
SERIES_KEYS = ("!Series_title", "!Series_summary")


def parse_header(path: Path) -> tuple[dict[str, str], dict[str, dict[str, str]]]:
    """Series text and per-sample text from a series matrix header."""
    series: dict[str, list[str]] = {}
    rows: dict[str, list[list[str]]] = {}
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            key = parts[0]
            if key in SERIES_KEYS:
                series.setdefault(key, []).append(" ".join(parts[1:]))
            elif key in SAMPLE_KEYS or key == "!Sample_geo_accession":
                rows.setdefault(key, []).append(parts[1:])
    gsms = rows.get("!Sample_geo_accession", [[]])[0]
    samples = {}
    for i, gsm in enumerate(gsms):
        bits = [r[i] for k in SAMPLE_KEYS for r in rows.get(k, []) if i < len(r)]
        samples[gsm] = " | ".join(bits)
    titles = {g: rows["!Sample_title"][0][i] for i, g in enumerate(gsms) if "!Sample_title" in rows}
    return {k: " ".join(v) for k, v in series.items()}, samples, titles


def classify(text: str) -> tuple[str, str] | None:
    for category, rx in COMPILED:
        m = rx.search(text)
        if m:
            return category, m.group(0)
    return None


def main() -> int:
    samples = {}
    with open(DATA / "expression_microarray_samples.tsv") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            samples[r["gsm"]] = r["gse"]
    texts, series_text, titles = {}, {}, {}
    for path in sorted((DATA / "geo" / "series").glob("*_series_matrix*.txt.gz")):
        st, smp, ttl = parse_header(path)
        for g, t in ttl.items():
            titles.setdefault(g, t)
        gse = path.name.split("_")[0].split("-")[0]
        series_text[gse] = st
        for gsm, t in smp.items():
            texts.setdefault(gsm, t)
    out = DATA / "expression_microarray_categories.tsv"
    counts: dict[str, int] = {}
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["sample", "gse", "category", "keyword", "level", "title", "series_title"])
        for gsm, gse in samples.items():
            st = series_text.get(gse, {})
            title = st.get("!Series_title", "")
            if gse in SERIES_OVERRIDES:
                cat, kw, level = SERIES_OVERRIDES[gse], "", "override"
            elif hit := classify(texts.get(gsm, "")):
                (cat, kw), level = hit, "sample"
                if gse in SERIES_DEFAULT and cat in GENERIC:
                    cat, level = SERIES_DEFAULT[gse], "series default"
            elif hit := classify(title + " " + st.get("!Series_summary", "")):
                (cat, kw), level = hit, "series"
            elif gse in SERIES_DEFAULT:
                cat, kw, level = SERIES_DEFAULT[gse], "", "series default"
            else:
                cat, kw, level = OTHER, "", "none"
            counts[cat] = counts.get(cat, 0) + 1
            w.writerow([gsm, gse, cat, kw, level, titles.get(gsm, "")[:120], title[:150]])
    for cat, n in sorted(counts.items(), key=lambda t: -t[1]):
        print(f"{n:5d}  {cat}")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
