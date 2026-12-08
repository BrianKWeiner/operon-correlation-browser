"""Synthetic dataset for developing and testing the viewer.

Everything here is invented. It plants features the viewer must handle:

- high-correlation blocks over true operons, including one block that covers
  only part of a predicted operon (a condition-specific sub-operon);
- RNA genes and pseudogenes with no expression data ("no data" cells);
- comparison genomes with deletions, insertions, an inversion, block shuffles,
  a linear replicon, and a long stretch with no orthologs (missing anchors);
- four operon prediction sets that partly disagree, one with overlapping units;
- transcription start sites and 3' ends, some planted inside operons, some
  antisense, with two conditions.

Run ``python -m ocb.synthetic OUTDIR`` to write a browsable site.
"""

from __future__ import annotations

import datetime as _dt
import sys
from pathlib import Path

import numpy as np

from ocb import __version__
from ocb.bundle import write_site
from ocb.correlation import pearson_band

GENES_IN_VIEW = 15
MAX_GENES_IN_VIEW = 31
N_REF = 200
N_SAMPLES = 60


def _gene(gid, name, product, start, end, strand, gtype="CDS", pseudo=False):
    return {
        "id": gid,
        "name": name,
        "product": product,
        "start": int(start),
        "end": int(end),
        "strand": strand,
        "type": gtype,
        "pseudo": pseudo,
    }


# Products for the genes that get a name. Real annotation works this way round: a gene
# with a name has been characterised and carries a described product, while an unnamed
# one stays "hypothetical protein". The viewer's search hint looks for such a gene.
NAMED_PRODUCTS = [
    "ATP synthase subunit beta",
    "DNA gyrase subunit A",
    "chaperone protein",
    "glutamine synthetase",
    "ribosomal protein S12",
    "succinate dehydrogenase flavoprotein",
    "acyl carrier protein",
]


def _make_reference(rng):
    """Lay out true operons (runs of same-strand genes) along a circular replicon."""
    genes, operons = [], []
    pos = 1
    idx = 0
    while idx < N_REF:
        size = int(rng.choice([1, 1, 2, 3, 4, 5, 6], p=[0.2, 0.1, 0.2, 0.2, 0.15, 0.1, 0.05]))
        size = min(size, N_REF - idx)
        strand = "+" if rng.random() < 0.5 else "-"
        members = []
        for m in range(size):
            length = int(rng.integers(300, 2000))
            start, end = pos, pos + length - 1
            gid = f"SYN{idx + 1:04d}" + ("c" if strand == "-" else "")
            name = f"syn{chr(65 + idx % 26)}{idx // 26}" if rng.random() < 0.4 else ""
            product = (
                NAMED_PRODUCTS[idx % len(NAMED_PRODUCTS)]
                if name
                else f"hypothetical protein {idx + 1}"
            )
            genes.append(_gene(gid, name, product, start, end, strand))
            members.append(idx)
            idx += 1
            gap = int(rng.integers(-20, 40)) if m < size - 1 else int(rng.integers(60, 400))
            pos = end + 1 + gap
        operons.append(members)
    # A few non-coding genes and pseudogenes (no expression, no ortholog).
    for i in rng.choice(N_REF, 8, replace=False):
        g = genes[i]
        if i % 2:
            g["type"], g["product"] = "tRNA", f"tRNA-{'ACDEFGHIK'[i % 9]}"
        else:
            g["pseudo"], g["product"] = True, "pseudogene"
    return genes, operons, pos + 200


def _make_expression(rng, genes, operons):
    """Operon members share a latent profile; one operon splits by condition."""
    expr = rng.normal(0, 1, (len(genes), N_SAMPLES))
    split_operon = max(operons, key=len)
    for members in operons:
        if len(members) < 2:
            continue
        shared = rng.normal(0, 1, N_SAMPLES)
        for i in members:
            expr[i] = 0.9 * shared + 0.35 * rng.normal(0, 1, N_SAMPLES)
        if members is split_operon:
            # Last two genes read through only in the second half of samples.
            half = N_SAMPLES // 2
            for i in members[-2:]:
                expr[i, :half] = rng.normal(0, 1, half)
    # A weaker cross-operon block, like the "second warm block" in the original.
    for i in range(40, 52):
        expr[i] = 0.6 * expr[i] + 0.5 * expr[45]
    for i, g in enumerate(genes):
        if g["type"] != "CDS" or g["pseudo"]:
            expr[i] = np.nan
    expr[rng.random(expr.shape) < 0.03] = np.nan  # scattered missing values
    expr[7] = 1.5  # zero-variance gene -> no data
    return expr


def _make_comparison(rng, key, prefix, ref_genes, plan, topology="circular"):
    """Derive a comparison genome from the reference by planted operations.

    ``plan`` keys: delete (fraction), insert (fraction), inversions (list of
    (start, end) ref index ranges), shuffle (number of block swaps), gap
    (ref index range with no orthologs).
    """
    order = [("orth", i) for i in range(len(ref_genes))]
    lo, hi = plan.get("gap", (0, 0))
    order = [o for o in order if not (lo <= o[1] < hi)]
    order = [o for o in order if rng.random() > plan["delete"]]
    for a, b in plan.get("inversions", []):
        ia = next(k for k, o in enumerate(order) if o[1] >= a)
        ib = next(k for k, o in enumerate(order) if o[1] >= b)
        order[ia:ib] = [("orth_flip", o[1]) for o in reversed(order[ia:ib])]
    for _ in range(plan.get("shuffle", 0)):
        n = len(order)
        a, b = sorted(rng.choice(n - 12, 2, replace=False))
        if b - a > 6:
            order[a : a + 6], order[b : b + 6] = order[b : b + 6], order[a : a + 6]
    out = []
    for o in order:
        out.append(o)
        if rng.random() < plan["insert"]:
            out.append(("novel", None))
    if lo < hi:  # novel genes fill the no-ortholog stretch
        k = next(k for k, o in enumerate(out) if o[1] is not None and o[1] >= hi)
        out[k:k] = [("novel", None)] * (hi - lo)

    genes, orth = [], {}
    pos = 1
    for n, (kind, ref_i) in enumerate(out):
        length = int(rng.integers(300, 2000))
        if kind == "novel":
            strand, ref = ("+" if rng.random() < 0.5 else "-"), None
        else:
            ref = ref_genes[ref_i]
            strand = ref["strand"]
            if kind == "orth_flip":
                strand = "-" if strand == "+" else "+"
        gid = f"{prefix}_{n + 1:04d}"
        product = ref["product"] if ref else "hypothetical protein"
        genes.append(_gene(gid, "", product, pos, pos + length - 1, strand))
        pos += length + int(rng.integers(10, 300))
        if ref and ref["type"] == "CDS" and not ref["pseudo"]:
            orth[ref["id"]] = gid
    replicon = {"id": f"{prefix}_CHR", "name": "chromosome", "topology": topology, "genes": genes}
    return replicon, orth


def _operon_sets(rng, genes, operons):
    ids = [g["id"] for g in genes]

    def units(groups, condition=None):
        return [
            {"id": f"op{n + 1}", "genes": [ids[i] for i in grp], "condition": condition}
            for n, grp in enumerate(groups)
            if len(grp) >= 1
        ]

    truth = [m for m in operons]
    # Set B: merges some adjacent same-strand operons (distance-like over-calling).
    merged, k = [], 0
    while k < len(truth):
        cur = list(truth[k])
        while (
            k + 1 < len(truth)
            and rng.random() < 0.3
            and genes[truth[k + 1][0]]["strand"] == genes[cur[0]]["strand"]
        ):
            k += 1
            cur += truth[k]
        merged.append(cur)
        k += 1
    # Set C: condition-specific map with overlapping units (full and sub-unit).
    cond_units = []
    for m in truth:
        if len(m) >= 4:
            cond_units.append((m, "exponential"))
            cond_units.append((m[:-1] if rng.random() < 0.5 else m[1:], "stationary"))
        elif len(m) >= 2:
            cond_units.append((m, "exponential"))
    # Set D: splits long operons at a random internal gene.
    split = []
    for m in truth:
        if len(m) >= 3 and rng.random() < 0.6:
            c = int(rng.integers(1, len(m)))
            split += [m[:c], m[c:]]
        else:
            split.append(m)

    set_c = [
        {"id": f"tu{n + 1}", "genes": [ids[i] for i in grp], "condition": cond}
        for n, (grp, cond) in enumerate(cond_units)
    ]
    return [
        {"key": "model", "name": "Model", "kind": "supplied", "source": "Synthetic: true operons",
         "units": units(truth)},
        {"key": "dist", "name": "Distance", "kind": "supplied",
         "source": "Synthetic: over-merged calls", "units": units(merged)},
        {"key": "rnaseq", "name": "RNA-seq TUs", "kind": "supplied",
         "source": "Synthetic: condition-specific overlapping units", "units": set_c},
        {"key": "split", "name": "Split", "kind": "supplied",
         "source": "Synthetic: under-merged calls", "units": units(split)},
    ]  # fmt: skip


def _sites(rng, genes, operons, replicon_id):
    starts, ends = [], []

    def site(pos, strand, typ, cls, cond, score):
        return {
            "replicon": replicon_id,
            "position": int(pos),
            "strand": strand,
            "type": typ,
            "class": cls,
            "condition": cond,
            "score": int(score),
        }

    for m in operons:
        first, last = genes[m[0]], genes[m[-1]]
        plus = first["strand"] == "+"
        cond = "exponential" if rng.random() < 0.6 else "starvation"
        if rng.random() < 0.85:
            lead = 0 if rng.random() < 0.25 else int(rng.integers(10, 250))
            p = first["start"] - lead if plus else first["end"] + lead
            starts.append(site(p, first["strand"], "start", "primary", cond, rng.integers(20, 500)))
        if len(m) >= 3 and rng.random() < 0.6:  # internal promoter before an internal gene
            g = genes[m[int(rng.integers(1, len(m)))]]
            p = (
                g["start"] - int(rng.integers(5, 80))
                if plus
                else g["end"] + int(rng.integers(5, 80))
            )
            starts.append(
                site(p, g["strand"], "start", "internal", "starvation", rng.integers(10, 200))
            )
        if rng.random() < 0.7:
            p = (
                last["end"] + int(rng.integers(5, 120))
                if plus
                else last["start"] - int(rng.integers(5, 120))
            )
            ends.append(site(p, last["strand"], "end", "", cond, rng.integers(10, 300)))
        if len(m) >= 2 and rng.random() < 0.4:  # 3' end inside the operon (premature)
            g = genes[m[int(rng.integers(0, len(m) - 1))]]
            p = int(rng.integers(g["start"], g["end"]))
            ends.append(site(p, g["strand"], "end", "", "exponential", rng.integers(5, 100)))
    for i in rng.choice(len(genes), 15, replace=False):  # antisense starts
        g = genes[i]
        p = int(rng.integers(g["start"], g["end"]))
        other = "-" if g["strand"] == "+" else "+"
        starts.append(site(p, other, "start", "antisense", "exponential", rng.integers(5, 60)))
    # A cluster of nearby starts, to exercise collapsing marks.
    g = genes[100]
    for d in (30, 34, 38):
        p = g["start"] - d if g["strand"] == "+" else g["end"] + d
        starts.append(site(p, g["strand"], "start", "primary", "exponential", 50))
    return starts, ends  # fmt: skip


def make_synthetic(seed: int = 7) -> dict:
    """Return a complete bundle dict built from synthetic data."""
    rng = np.random.default_rng(seed)
    ref_genes, operons, length = _make_reference(rng)
    ref_rep = {"id": "SYN_REF", "name": "chromosome", "topology": "circular", "genes": ref_genes}
    expr = _make_expression(rng, ref_genes, operons)
    band = pearson_band(expr, k=MAX_GENES_IN_VIEW - 1, circular=True)
    # Second dataset: only the first half of samples, where the longest operon's
    # last two genes are not co-transcribed (a condition-specific sub-operon).
    band_half = pearson_band(expr[:, : N_SAMPLES // 2], k=MAX_GENES_IN_VIEW - 1, circular=True)

    plans = [
        ("close", "Synthetica proxima", "PRX", {"delete": 0.05, "insert": 0.03}, "circular"),
        ("mid", "Synthetica media", "MED",
         {"delete": 0.15, "insert": 0.08, "inversions": [(60, 75)], "shuffle": 2}, "circular"),
        ("far", "Synthetica remota", "REM",
         {"delete": 0.35, "insert": 0.2, "inversions": [(20, 30), (140, 160)], "shuffle": 6,
          "gap": (110, 135)}, "linear"),
    ]  # fmt: skip
    comparisons, orthologs = [], {}
    for key, name, prefix, plan, topo in plans:
        rep, orth = _make_comparison(rng, key, prefix, ref_genes, plan, topo)
        comparisons.append({"key": key, "display_name": name, "replicons": [rep]})
        orthologs[key] = orth

    starts, ends = _sites(rng, ref_genes, operons, "SYN_REF")
    summary = [
        f"Operon Correlation Browser {__version__}: synthetic test build",
        f"Reference: Synthetica exemplaris, {len(ref_genes)} genes",
        *(
            f"{c['display_name']}: {len(c['replicons'][0]['genes'])} genes, "
            f"{len(orthologs[c['key']])} orthologs of reference genes"
            for c in comparisons
        ),
        f"Expression: {N_SAMPLES} synthetic samples",
        "Operon sets: 4 synthetic",
        f"Transcript sites: {len(starts)} starts, {len(ends)} 3' ends",
    ]
    return {
        "schema": 1,
        "meta": {
            "title": "Operon Correlation Browser",
            "tool_version": __version__,
            "built": _dt.date.today().isoformat(),
            "genes_in_view": GENES_IN_VIEW,
            "max_genes_in_view": MAX_GENES_IN_VIEW,
            "color_min": -0.6,
            "color_max": 1.0,
            "auto_flip": True,
            "summary": summary,
            "inputs": [f"(synthetic data generated by ocb.synthetic, seed {seed})"],
            "citations": ["Synthetic data; no citation."],
        },
        "reference": {
            "key": "ref",
            "display_name": "Synthetica exemplaris",
            "genome_version": "SYN_REF.1",
            "replicons": [ref_rep],
        },
        "comparisons": comparisons,
        "orthologs": orthologs,
        "correlations": {
            "default": "synthetic",
            "datasets": [
                {
                    "key": "synthetic",
                    "name": "Synthetic expression",
                    "source": f"{N_SAMPLES} simulated samples",
                    "k": MAX_GENES_IN_VIEW - 1,
                    "bands": {"SYN_REF": band},
                    "samples": N_SAMPLES,
                },
                {
                    "key": "condition_a",
                    "name": "Condition A only",
                    "source": f"first {N_SAMPLES // 2} simulated samples",
                    "k": MAX_GENES_IN_VIEW - 1,
                    "bands": {"SYN_REF": band_half},
                    "samples": N_SAMPLES // 2,
                },
            ],
        },
        "operon_sets": _operon_sets(rng, ref_genes, operons),
        "annotation": _annotation(rng, ref_genes, comparisons, orthologs),
        "similar_pairs": _similar_pairs(ref_genes),
        "junctions": _junctions(rng, ref_genes),
        "gene_tables": _gene_tables(ref_genes),
        "regulators": _regulators(rng, ref_genes),
        "gene_classes": _gene_classes_map(ref_genes),
        "site_sets": [
            {
                "key": "tss",
                "name": "Start sites",
                "source": "Synthetic TSS map",
                "genome_version": "SYN_REF.1",
                "sites": starts,
            },
            {
                "key": "ends",
                "name": "3' ends",
                "source": "Synthetic Term-seq-like map",
                "genome_version": "SYN_REF.1",
                "sites": ends,
            },
        ],  # fmt: skip
    }


def _similar_pairs(ref_genes):
    """One planted pair of near-copies: genes 67 and 70 (SYN0068 and SYN0071)."""
    return [[0, 67, 70, 0.62]] if len(ref_genes) > 70 else []


def _junctions(rng, ref_genes):
    """Random features at every same-strand junction (the strip is drawn only where present)."""
    rows = {}
    for a, b in zip(ref_genes, ref_genes[1:], strict=False):
        if a["strand"] != b["strand"]:
            continue
        up, down = (a, b) if a["strand"] == "+" else (b, a)
        rec = {}
        u = rng.random()
        if u < 0.3:
            rec["s"] = "leaderless" if u < 0.1 else "leadered"
        if rng.random() < 0.2:
            rec["a"] = 1
        if rng.random() < 0.3:
            rec["t"] = "canonical"
            rec["tm"] = round(float(-10 - 10 * rng.random()), 1)
        rec["rt"] = round(float(rng.random()), 3)
        rec["rn"] = int(rng.integers(5, 400))
        rows[up["id"] + "|" + down["id"]] = rec
    return {
        "name": "Junction features",
        "source": "Synthetic",
        "features": ["start", "antisense", "terminator", "readthrough"],
        "sources": {
            "start": "synthetic",
            "antisense": "synthetic",
            "terminator": "synthetic",
            "readthrough": "synthetic",
        },
        "readthrough_min_n": 20,
        "rows": rows,
    }


def _gene_tables(ref_genes):
    rows = {
        g["id"]: ["non-essential" if i % 3 else "essential", f"{-i / 50:.2f}"]
        for i, g in enumerate(ref_genes)
    }
    rows["SYN0068"] = ["non-essential", "-4.00", "Possible polar effect: synthetic note"]
    return [
        {
            "key": "ess",
            "name": "Essentiality",
            "source": "Synthetic calls",
            "url": None,
            "columns": ["TnSeq", "Vulnerability"],
            "rows": rows,
        }
    ]


def _gene_classes_map(ref_genes):
    """Two landmark clusters, so the genome dial has arcs to draw."""
    legend = [{"label": "Class one", "color": "#1f77b4"},
              {"label": "Class two", "color": "#ff7f0e"}]  # fmt: skip
    clusters = []
    for label, lo in ((legend[0]["label"], 5), (legend[1]["label"], 40)):
        block = ref_genes[lo : lo + 6]
        clusters.append({"rep": "SYN_REF", "label": label, "start": block[0]["start"],
                         "end": block[-1]["end"], "n": len(block),
                         "first": block[0]["id"], "last": block[-1]["id"]})  # fmt: skip
    return {"legend": legend, "min_run": 3, "clusters": clusters}


def _regulators(rng, ref_genes):
    """Two regulators: one with a position weight matrix, one with a consensus string only."""
    ids = [g["id"] for g in ref_genes]
    tf_pwm, tf_cons = ids[20], ids[60]
    pwm = []
    for base in "ACGTACGTAC":
        col = [0.05, 0.05, 0.05, 0.05]
        col["ACGT".index(base)] = 0.85
        pwm.append(col)
    tfs = {}
    for tf, motif in ((tf_pwm, {"consensus": "ACGTACGTAC", "pwm": pwm, "e_value": 1e-9,
                                "n_sites": 120}),
                      (tf_cons, {"consensus": "ttGACAnnTGTCaa"})):  # fmt: skip
        targets = []
        for k, g in enumerate(ids[:: max(1, len(ids) // 14)][:14]):
            effect = ("IND", "REP", "no")[k % 3]
            targets.append({
                "g": g,
                "d": -120 + 17 * k,
                "e": effect,
                "lfc": round((1.4 if effect == "IND" else -1.4 if effect == "REP" else 0.05)
                             + rng.uniform(-0.2, 0.2), 2),
                "p": round(10 ** -rng.uniform(1, 6), 6),
                "r": {"synthetic": round(rng.uniform(-0.9, 0.9), 3)} if g != tf else {},
            })  # fmt: skip
        tfs[tf] = {"motif": motif, "targets": targets}
    sites = []
    for k, g in enumerate(ids[10:28]):
        tf = tf_pwm if k % 2 == 0 else tf_cons
        sites.append({
            "tf": tf,
            "g": g,
            "o": -200 + 11 * k,
            "s": "+" if k % 3 else "-",
            "sc": round(8 + k / 3, 2),
            "p": 10 ** -(5 + k % 3),
            "seq": "ACGTACGTAC",
            "chip": k % 4 == 0,
            # tf_pwm is a well-calibrated regulator, tf_cons a poorly calibrated one
            "prec": 0.45 if tf == tf_pwm else 0.05,
            "r": {"synthetic": round(rng.uniform(-0.9, 0.9), 3)},
        })  # fmt: skip
    return {
        "sites": sites,
        "sites_note": "Synthetic predicted sites.",
        "name": "DNA binding (synthetic)",
        "source": "Synthetic binding map",
        "url": None,
        "effect_label": "when the regulator is overexpressed",
        "caveat": "Synthetic data: binding need not mean regulation.",
        "motif_note": "Synthetic matrix.",
        "enrichment_note": "Synthetic enrichment.",
        "datasets": ["synthetic"],
        "tfs": tfs,
    }


def _annotation(rng, ref_genes, comparisons, orthologs):
    """Fake Pfam domains and COGs: orthologs share their reference gene's architecture."""
    pfam = {f"PF{n:05d}": [f"Dom{n}", f"Synthetic domain {n}", None] for n in range(1, 41)}
    pfam["PF09999"] = ["DUF9999", "Domain of unknown function", None]
    cog = {
        f"COG{n:04d}": [f"Synthetic function {n}", "CEGIJKLMOPQRTS"[n % 14]] for n in range(1, 31)
    }
    cats = {c: f"Category {c}" for c in "CEGIJKLMOPQRST"}
    cats.update({"S": "Function unknown", "R": "General function prediction only"})
    genes = {"ref": {}}
    arch = {}
    for g in ref_genes:
        length = int(rng.integers(120, 700))
        doms, pos = [], int(rng.integers(5, 40))
        for _ in range(int(rng.integers(0, 3))):
            w = int(rng.integers(60, 160))
            if pos + w > length:
                break
            doms.append([f"PF{int(rng.integers(1, 41)):05d}", pos, pos + w])
            pos += w + int(rng.integers(5, 40))
        c = f"COG{int(rng.integers(1, 31)):04d}" if rng.random() < 0.75 else None
        arch[g["id"]] = (length, c, doms)
        genes["ref"][g["id"]] = [length, c, doms]
    for comp in comparisons:
        out = genes.setdefault(comp["key"], {})
        for ref_id, cid in orthologs.get(comp["key"], {}).items():
            length, c, doms = arch[ref_id]
            shift = int(rng.integers(-15, 25))
            out[cid] = [length + shift, c, [[a, max(1, s + shift), e + shift] for a, s, e in doms]]
    return {"pfam": pfam, "cog": cog, "cog_categories": cats, "genes": genes}


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    out = Path(argv[0] if argv else "site_synthetic")
    index = write_site(make_synthetic(), out)
    print(f"Wrote {index}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
