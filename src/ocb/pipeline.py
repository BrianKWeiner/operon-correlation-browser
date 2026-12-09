"""Run the build stages.

Each stage reads the previous stages' files from the work directory and writes
its own, so any stage can be re-run alone and its output inspected.
Stages not yet implemented are skipped with a note.
"""

from __future__ import annotations

import csv
import datetime as _dt
import gzip
import json
import shutil
from pathlib import Path

from ocb import __version__
from ocb.bundle import write_site
from ocb.config import Config, ConfigError
from ocb.ingest import Replicon, read_genome, read_tables, write_tables

STAGES = ("ingest", "orthology", "annotate", "correlate", "operons", "bundle")


def run(cfg: Config, stage: str | None = None, log=print, public: bool = False) -> Path | None:
    stages = [stage] if stage else list(STAGES)
    index = None
    for s in stages:
        if s == "ingest":
            stage_ingest(cfg, log)
        elif s == "orthology":
            stage_orthology(cfg, log)
        elif s == "annotate":
            stage_annotate(cfg, log)
        elif s == "correlate":
            stage_correlate(cfg, log)
        elif s == "operons":
            stage_operons(cfg, log)
        elif s == "bundle":
            index = stage_bundle(cfg, log, public=public)
        else:
            log(f"[{s}] not implemented yet; skipped")
    return index


def stage_ingest(cfg: Config, log=print) -> None:
    for genome in [cfg.reference, *cfg.comparisons]:
        reps, report = read_genome(genome)
        write_tables(reps, cfg.work_dir, genome.key)
        n = sum(len(r.genes) for r in reps)
        log(f"[ingest] {genome.name}: {n} genes on {len(reps)} replicon(s)")
        for line in report.lines():
            log(f"[ingest]   note: {line}")


def stage_orthology(cfg: Config, log=print) -> None:
    from ocb import orthology

    if not cfg.comparisons:
        log("[orthology] no comparison genomes; skipped")
        return
    opts = cfg.raw.get("orthology") or {}
    ref_ids = [g.id for r in read_tables(cfg.work_dir, cfg.reference.key) for g in r.genes]
    if opts.get("table"):
        path = (cfg.path.parent / opts["table"]).resolve()
        cmp_ids = {c.key: {g.id for r in read_tables(cfg.work_dir, c.key) for g in r.genes}
                   for c in cfg.comparisons}  # fmt: skip
        orth = orthology.read_table(path, set(ref_ids), cmp_ids, log)
        log(f"[orthology] loaded supplied table {path.name}")
    else:
        fields = orthology.Thresholds.__dataclass_fields__
        unknown = [k for k in opts if k not in fields and k not in ("table", "executable")]
        if unknown:
            raise ConfigError(f"{cfg.path}: orthology: unknown option(s) {unknown}")
        th = orthology.Thresholds(**{k: v for k, v in opts.items() if k in fields})
        exe = opts.get("executable")
        if exe:
            exe = str((cfg.path.parent / exe).resolve()) if "/" in exe else shutil.which(exe)
        ref_layout = orthology.Layout.from_replicons(read_tables(cfg.work_dir, cfg.reference.key))
        layouts = {
            c.key: orthology.Layout.from_replicons(read_tables(cfg.work_dir, c.key))
            for c in cfg.comparisons
        }
        try:
            orth, methods = orthology.compute(
                cfg.work_dir / f"{cfg.reference.key}.proteins.faa",
                [(c.key, cfg.work_dir / f"{c.key}.proteins.faa") for c in cfg.comparisons],
                cfg.work_dir, th, exe, log, ref_layout, layouts,
            )  # fmt: skip
        except orthology.OrthologyError as exc:
            raise ConfigError(str(exc)) from exc
        orthology.write_methods(cfg.work_dir / "ortholog_methods.tsv", methods, orth)
    orthology.write_table(cfg.work_dir / "orthologs.tsv", ref_ids, orth, cfg.reference.key)
    for c in cfg.comparisons:
        log(f"[orthology] {c.name}: {len(orth[c.key])} orthologs")


def expression_datasets(cfg: Config) -> list[dict]:
    raw = cfg.raw.get("expression") or []
    raw = [raw] if isinstance(raw, dict) else raw
    out = []
    for i, d in enumerate(raw):
        where = f"expression[{i}]"
        if not isinstance(d, dict) or not (d.get("matrix") or d.get("correlation")):
            raise ConfigError(f"{cfg.path}: {where}: needs 'matrix' or 'correlation'")
        for f in ("matrix", "correlation", "samples"):
            if d.get(f):
                p = (cfg.path.parent / d[f]).resolve()
                if not p.exists():
                    raise ConfigError(f"{cfg.path}: {where}.{f}: file not found: {d[f]}")
                d = {**d, f: p}
        key = str(d.get("key") or f"dataset{i + 1}")
        out.append({"key": key, "name": str(d.get("name") or key), **d})
    return out


def stage_correlate(cfg: Config, log=print) -> None:
    from ocb import correlation

    datasets = expression_datasets(cfg)
    if not datasets:
        log("[correlate] no expression input configured; skipped")
        return
    reps = read_tables(cfg.work_dir, cfg.reference.key)
    k = cfg.max_genes_in_view - 1
    aliases = {a: g.id for r in reps for g in r.genes for a in g.aliases}
    for d in datasets:
        bands, stats, values, value_genes, sample_ids = {}, {}, [], [], []
        for r in reps:
            ids = [g.id for g in r.genes]
            circular = r.topology == "circular"
            if d.get("correlation"):
                bands[r.id] = correlation.band_from_correlation(d["correlation"], ids, k, circular)
                continue
            try:
                mat, rep = correlation.load_expression(
                    d["matrix"], ids, aliases, d.get("samples"), d.get("center_by"), log,
                    scale=d.get("scale", "center"), min_group_size=int(d.get("min_group_size", 1)),
                )  # fmt: skip
            except ValueError as exc:
                raise ConfigError(f"{cfg.path}: expression {d['key']}: {exc}") from exc
            minimum = int(d.get("min_shared_samples", 10))
            bands[r.id] = correlation.pearson_band(mat, k, circular, minimum)
            values.append(mat.astype("float32"))
            value_genes += ids
            sample_ids = rep.pop("sample_ids")
            stats = rep
            unmatched = cfg.work_dir / f"{d['key']}.unmatched_ids.txt"
            unmatched.write_text("\n".join(rep["unmatched"]) + ("\n" if rep["unmatched"] else ""))
            frac = 1 - rep["rows_unmatched"] / max(1, rep["rows"])
            log(f"[correlate] {d['name']}: {rep['samples']} samples; "
                f"{rep['rows'] - rep['rows_unmatched']} of {rep['rows']} rows matched genes "
                f"({frac:.0%}); {rep['genes_with_data']} of {rep['genes_total']} genes on "
                f"{r.id} have data")  # fmt: skip
            if frac < 0.8:
                log(f"[correlate] warning: under 80% of rows matched; check identifiers "
                    f"(unmatched list in {unmatched.name})")  # fmt: skip
        stats.pop("unmatched", None)
        if values:  # normalized values per sample, for the viewer's scatter plots
            import numpy as np

            np.savez_compressed(
                cfg.work_dir / f"{d['key']}.values.npz",
                values=np.vstack(values), genes=np.array(value_genes),
                samples=np.array(sample_ids),
            )  # fmt: skip
        out = {"k": k, "bands": bands, "stats": stats}
        (cfg.work_dir / f"{d['key']}.band.json").write_text(json.dumps(out))


SCATTER_CHUNK = 100  # genes per on-demand file


def write_scatter_data(cfg: Config, d: dict, log=print) -> dict | None:
    """Per-sample values for the scatter plot, as small files loaded on demand.

    Values are quantized to int8 (scale chosen so the 99.9th percentile of |value|
    maps to 127; -128 means missing) and base64-encoded, one file per 100 genes,
    each a script calling window.OCB_EXPR_CHUNK so it also works from file://.
    """
    import base64

    import numpy as np

    path = cfg.work_dir / f"{d['key']}.values.npz"
    if not path.exists() or d.get("scatter") is False:
        return None
    z = np.load(path)
    vals, genes, samples = z["values"], [str(g) for g in z["genes"]], [str(s) for s in z["samples"]]
    finite = np.abs(vals[np.isfinite(vals)])
    clip = float(np.percentile(finite, 99.9)) if finite.size else 1.0
    scale = 127.0 / clip if clip > 0 else 1.0
    q = np.where(np.isfinite(vals), np.clip(np.round(vals * scale), -127, 127), -128).astype(
        np.int8
    )
    outdir = cfg.output / "expr" / d["key"]
    outdir.mkdir(parents=True, exist_ok=True)
    for f in outdir.glob("chunk_*.js"):
        f.unlink()
    for c in range(0, len(genes), SCATTER_CHUNK):
        b64 = base64.b64encode(q[c : c + SCATTER_CHUNK].tobytes()).decode()
        (outdir / f"chunk_{c // SCATTER_CHUNK:04d}.js").write_text(
            f'window.OCB_EXPR_CHUNK("{d["key"]}",{c // SCATTER_CHUNK},"{b64}");\n'
        )
    meta = {"ids": samples, "gse": [""] * len(samples), "title": [""] * len(samples),
            "category": [0] * len(samples), "categories": ["All samples"]}  # fmt: skip
    if d.get("categories"):
        import pandas as pd

        cpath = (cfg.path.parent / d["categories"]).resolve()
        ct = pd.read_csv(cpath, sep="\t", index_col=0, dtype=str).fillna("")
        ct = ct[~ct.index.duplicated(keep="first")].reindex(samples).fillna("")
        cats = sorted(c for c in ct["category"].unique() if c) if "category" in ct else []
        if cats:
            idx = {c: i for i, c in enumerate(cats)}
            meta["categories"] = cats + (["Uncategorized"] if (ct["category"] == "").any() else [])
            meta["category"] = [idx.get(c, len(cats)) for c in ct["category"]]
        for col in ("gse", "title"):
            if col in ct:
                meta[col] = list(ct[col])
        missing = int((ct.get("category", pd.Series([""])) == "").sum())
        if missing:
            log(f"[bundle] {d['key']}: {missing} samples have no category in {cpath.name}")
    (outdir / "samples.js").write_text(
        f'window.OCB_SAMPLES("{d["key"]}",{json.dumps(meta, separators=(",", ":"))});\n'
    )
    log(f"[bundle] {d['key']}: scatter data for {len(genes)} genes x {len(samples)} samples")
    return {"chunk": SCATTER_CHUNK, "scale": scale, "genes": genes, "n_samples": len(samples),
            "path": f"expr/{d['key']}"}  # fmt: skip


def _read_operons(cfg: Config, log=print, public: bool = False) -> list[dict]:
    path = cfg.work_dir / "operons.json"
    if not (cfg.raw.get("operon_sets") or []):
        return []
    if not path.exists():
        log("[bundle] warning: operon sets configured but not read; run the operons stage")
        return []
    sets = json.loads(path.read_text())
    if public:
        private = {
            str(s.get("key")) for s in cfg.raw["operon_sets"] if s.get("redistribute") is False
        }
        for key in sorted(private):
            log(f"[bundle] public build: leaving out operon set {key} (redistribute: false)")
        sets = [s for s in sets if s["key"] not in private]
    return sets


def _read_sites(cfg: Config, replicons: list[str], log=print, public: bool = False) -> list[dict]:
    """Transcript site sets: replicon, position, strand, type, and
    optional class, condition, score. Replicon accessions are matched with or without
    their version suffix."""
    import csv

    by_base = {r.split(".")[0]: r for r in replicons}
    out = []
    for i, s in enumerate(cfg.raw.get("site_sets") or []):
        key = str(s.get("key") or f"sites{i + 1}")
        if public and s.get("redistribute") is False:
            log(f"[bundle] public build: leaving out site set {key} (redistribute: false)")
            continue
        path = (cfg.path.parent / s["file"]).resolve()
        sites, skipped = [], 0
        with open(path, newline="") as fh:
            for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                rep = r.get("replicon", "")
                rep = rep if rep in replicons else by_base.get(rep.split(".")[0])
                if (
                    rep is None
                    or r.get("strand") not in ("+", "-")
                    or r.get("type") not in ("start", "end")
                ):
                    skipped += 1
                    continue
                site = {
                    "replicon": rep,
                    "position": int(r["position"]),
                    "strand": r["strand"],
                    "type": r["type"],
                }
                for f in ("class", "condition"):
                    if r.get(f):
                        site[f] = r[f]
                if r.get("score"):
                    try:
                        site["score"] = float(r["score"])
                    except ValueError:
                        site["score"] = r["score"]
                sites.append(site)
        n_start = sum(x["type"] == "start" for x in sites)
        note = f"; {skipped} rows skipped (unknown replicon, strand or type)" if skipped else ""
        log(f"[bundle] sites {key}: {n_start} starts, {len(sites) - n_start} 3' ends{note}")
        out.append({
            "key": key, "name": str(s.get("name", key)), "source": str(s.get("source", "")),
            "genome_version": str(s.get("genome_version", ", ".join(replicons))),
            "url": str(s["url"]) if s.get("url") else
                   (f"https://pubmed.ncbi.nlm.nih.gov/{s['pmid']}/" if s.get("pmid") else None),
            "sites": sites,
        })  # fmt: skip
    return out


def _similar_pairs(cfg: Config, ref: list[Replicon], log=print) -> list[list]:
    """Reference gene pairs near each other (within the widest view) that share long stretches
    of DNA sequence, so that their expression correlation is partly technical: microarray probes
    cross-hybridize and RNA-seq reads map to both copies.

    A pair qualifies when at least `similar_pairs.min_shared` (0.2) of the shorter gene's distinct
    25-mers (either strand) also occur in the other gene, not counting any stretch where the two
    genes physically overlap. Among H37Rv neighbors 2 to 30 genes apart, such pairs have median r
    0.45 (microarray) and 0.53 (RNA-seq) against 0.10 and 0.14 for all pairs.
    Returned as [replicon index, gene index a, gene index b, shared fraction], a before b in
    gene order (a pair across the origin of a circular replicon keeps its gene-order indices)."""
    from Bio import SeqIO

    opts = cfg.raw.get("similar_pairs")
    if opts is False or (isinstance(opts, dict) and opts.get("enabled") is False):
        return []
    opts = opts if isinstance(opts, dict) else {}
    k, cut = int(opts.get("kmer", 25)), float(opts.get("min_shared", 0.2))
    seqs = {}
    for path in cfg.reference.genbank:
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as fh:
            for rec in SeqIO.parse(fh, "genbank"):
                try:
                    seqs[rec.id] = str(rec.seq).upper()
                except Exception:  # noqa: BLE001  (records without sequence)
                    continue
    comp = str.maketrans("ACGT", "TGCA")

    def kmers(seq: str, lo: int, hi: int, skip: tuple[int, int] | None) -> set[str]:
        s = seq[lo - 1 : hi]
        rc = s.translate(comp)[::-1]
        out = set()
        for i in range(len(s) - k + 1):
            if skip and lo + i + k - 1 >= skip[0] and lo + i <= skip[1]:
                continue
            out.add(min(s[i : i + k], rc[len(s) - k - i : len(s) - i]))
        return out

    span = cfg.max_genes_in_view - 1
    out = []
    for r, rep in enumerate(ref):
        seq = seqs.get(rep.id)
        if not seq:
            continue
        genes, n = rep.genes, len(rep.genes)
        circular = rep.topology == "circular"
        plain = [kmers(seq, g.start, g.end, None) if g.end - g.start + 1 >= k and g.end <= len(seq)
                 else set() for g in genes]  # fmt: skip
        for a in range(n):
            if not plain[a]:
                continue
            for d in range(1, min(span, n - 1) + 1):
                b = a + d
                if b >= n:
                    if not circular:
                        break
                    b -= n
                if not plain[b] or not (plain[a] & plain[b]):
                    continue
                ga, gb = genes[a], genes[b]
                ov = (max(ga.start, gb.start), min(ga.end, gb.end))
                ka, kb = plain[a], plain[b]
                if ov[0] <= ov[1]:  # physically overlapping: leave out the shared stretch
                    ka = kmers(seq, ga.start, ga.end, ov)
                    kb = kmers(seq, gb.start, gb.end, ov)
                    if not ka or not kb:
                        continue
                frac = len(ka & kb) / min(len(ka), len(kb))
                if frac >= cut:
                    out.append([r, min(a, b), max(a, b), round(frac, 3)])
    if out:
        log(f"[bundle] {len(out)} gene pairs within {span} genes share long stretches of sequence")
    return out


def _read_flagged(cfg: Config, d: dict) -> list[dict]:
    """Series flagged for a technical problem: TSV with columns series and reason."""
    if not d.get("flagged_series"):
        return []
    path = (cfg.path.parent / d["flagged_series"]).resolve()
    if not path.exists():
        raise ConfigError(f"{cfg.path}: expression {d['key']}: flagged_series: file not found")
    with open(path, newline="") as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        return [
            {"series": r["series"], "reason": r.get("reason", "")} for r in rows if r.get("series")
        ]


JUNCTION_FEATURES = ("start", "antisense", "terminator", "readthrough")


def _read_junctions(
    cfg: Config, ref: list[Replicon], log=print, public: bool = False
) -> dict | None:
    """Per-junction features (TSV keyed by upstream and downstream gene).

    Columns, all optional apart from the two genes: start (none / leadered / leaderless),
    antisense (0/1), terminator (none / noncanonical / canonical) with terminator_mfe,
    readthrough (0-1) with readthrough_n (molecules counted)."""
    j = cfg.raw.get("junctions")
    if not j:
        return None
    if public and j.get("redistribute") is False:
        log("[bundle] public build: leaving out junction features (redistribute: false)")
        return None
    path = (cfg.path.parent / j["file"]).resolve()
    if not path.exists():
        raise ConfigError(f"{cfg.path}: junctions.file: file not found: {j['file']}")
    known = {g.id for r in ref for g in r.genes}
    rows, skipped, present = {}, 0, set()
    with open(path, newline="") as fh:
        for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
            up, down = r.get("upstream", ""), r.get("downstream", "")
            if up not in known or down not in known:
                skipped += 1
                continue
            rec = {}
            if r.get("start") in ("leadered", "leaderless"):
                rec["s"] = r["start"]
            if r.get("start") is not None:
                present.add("start")
            if r.get("antisense") is not None:
                present.add("antisense")
                if r["antisense"] in ("1", "true", "True"):
                    rec["a"] = 1
            if r.get("terminator") is not None:
                present.add("terminator")
                if r["terminator"] in ("canonical", "noncanonical"):
                    rec["t"] = r["terminator"]
                if r.get("terminator_mfe"):
                    rec["tm"] = round(float(r["terminator_mfe"]), 1)
            if r.get("readthrough") not in (None, ""):
                present.add("readthrough")
                rec["rt"] = round(float(r["readthrough"]), 3)
                if r.get("readthrough_n"):
                    rec["rn"] = int(float(r["readthrough_n"]))
            elif r.get("readthrough") is not None:
                present.add("readthrough")
            rows[up + "|" + down] = rec
    note = f" ({skipped} rows with unknown genes skipped)" if skipped else ""
    log(f"[bundle] junction features for {len(rows)} junctions{note}")
    sources = {}
    for f in JUNCTION_FEATURES:
        s = (j.get("sources") or {}).get(f)
        if s:
            sources[f] = str(s)
    return {"name": str(j.get("name", "Junction features")), "source": str(j.get("source", "")),
            "features": [f for f in JUNCTION_FEATURES if f in present], "sources": sources,
            "readthrough_min_n": int(j.get("readthrough_min_n", 20)), "rows": rows}  # fmt: skip


def _read_gene_tables(cfg: Config, ref: list[Replicon], log=print, public: bool = False) -> list:
    """Per-gene tables shown in the gene dialog: TSV keyed by `gene`, with the columns
    listed under `columns` (column name -> label). An optional `note` column holds free text."""
    known = {g.id for r in ref for g in r.genes}
    out = []
    for i, t in enumerate(cfg.raw.get("gene_tables") or []):
        key = str(t.get("key") or f"table{i + 1}")
        if public and t.get("redistribute") is False:
            log(f"[bundle] public build: leaving out gene table {key} (redistribute: false)")
            continue
        path = (cfg.path.parent / t["file"]).resolve()
        if not path.exists():
            raise ConfigError(f"{cfg.path}: gene_tables[{i}].file: file not found: {t['file']}")
        cols = t.get("columns") or {}
        cols = list(cols.items()) if isinstance(cols, dict) else [(c, c) for c in cols]
        rows = {}
        with open(path, newline="") as fh:
            for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                g = r.get("gene", "")
                if g not in known:
                    continue
                vals = [r.get(c, "") or "" for c, _ in cols]
                note = r.get("note", "") or ""
                if any(vals) or note:
                    rows[g] = vals + ([note] if note else [])
        log(f"[bundle] gene table {key}: {len(rows)} genes")
        out.append({"key": key, "name": str(t.get("name", key)), "source": str(t.get("source", "")),
                    "url": str(t["url"]) if t.get("url") else None,
                    "columns": [lab for _, lab in cols], "rows": rows})  # fmt: skip
    return out


def _read_annotation(cfg: Config, keys: list[str], log=print) -> dict | None:
    """Pfam domains and COGs per protein, from work/{key}.pfam.tsv and work/{key}.cog.tsv.

    Bundled as {pfam: {acc: [name, description, clan]}, cog: {id: [name, categories]},
    cog_categories: {letter: description}, genes: {genome: {gene: [length, cog, domains]}},
    alphafold: {genome: {gene: UniProt accession}}}, where domains are [acc, start, end]
    in protein coordinates and alphafold lists proteins with an AlphaFold DB prediction.
    """
    import csv

    pfam: dict[str, list] = {}
    cog: dict[str, list] = {}
    genes: dict[str, dict] = {}
    alphafold: dict[str, dict] = {}
    found = False
    for key in keys:
        out = genes.setdefault(key, {})
        a = cfg.work_dir / f"{key}.alphafold.tsv"
        if a.exists():
            found = True
            with open(a, newline="") as fh:
                alphafold[key] = {
                    r["gene"]: r["uniprot"] for r in csv.DictReader(fh, delimiter="\t")
                }
        p = cfg.work_dir / f"{key}.pfam.tsv"
        if p.exists():
            found = True
            with open(p, newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    rec = out.setdefault(r["gene"], [int(r["length"]), None, []])
                    rec[2].append([r["pfam_acc"], int(r["start"]), int(r["end"])])
                    pfam.setdefault(
                        r["pfam_acc"], [r["pfam_name"], r["description"], r.get("clan") or None]
                    )
        c = cfg.work_dir / f"{key}.cog.tsv"
        if c.exists():
            found = True
            with open(c, newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    rec = out.setdefault(r["gene"], [None, None, []])
                    rec[1] = r["cog"]
                    cog.setdefault(r["cog"], [r["cog_name"], r["categories"]])
    if not found:
        return None
    for recs in genes.values():
        for rec in recs.values():
            rec[2].sort(key=lambda d: d[1])
    cats = {}
    cpath = cfg.work_dir / "cog_categories.tsv"
    if cpath.exists():
        with open(cpath, newline="") as fh:
            cats = {r["letter"]: r["description"] for r in csv.DictReader(fh, delimiter="\t")}
    n = sum(len(v) for v in genes.values())
    n_af = sum(len(v) for v in alphafold.values())
    log(f"[bundle] annotation: {n} proteins, {len(pfam)} Pfam families, {len(cog)} COGs, "
        f"{n_af} AlphaFold links")  # fmt: skip
    return {"pfam": pfam, "cog": cog, "cog_categories": cats, "genes": genes,
            "alphafold": alphafold}  # fmt: skip


def _read_orthologs(cfg: Config) -> dict[str, dict[str, str]]:
    path = cfg.work_dir / "orthologs.tsv"
    out: dict[str, dict[str, str]] = {c.key: {} for c in cfg.comparisons}
    if not path.exists():
        return out
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ref_id = row[next(iter(row))]
            for c in cfg.comparisons:
                if row.get(c.key):
                    out[c.key][ref_id] = row[c.key]
    return out


def _replicon_dict(r: Replicon) -> dict:
    genes = []
    for g in r.genes:
        d = {"id": g.id, "name": g.name, "product": g.product, "start": g.start, "end": g.end,
             "strand": g.strand, "type": g.type, "pseudo": g.pseudo}  # fmt: skip
        if g.aliases:
            d["aliases"] = g.aliases
        genes.append(d)
    return {"id": r.id, "name": r.name, "topology": r.topology, "length": r.length, "genes": genes}


ANNOTATION_OPTIONS = {"pfam", "cog", "alphafold", "cpus", "data_dir", "cog_evalue", "rpsblast",
                      "force"}  # fmt: skip


def stage_annotate(cfg: Config, log=print) -> None:
    """Pfam domains and COG categories for every genome (optional; see ocb.domains).

    Runs only when the configuration has an ``annotation`` section, for example
    ``annotation: {pfam: true, cog: true}``. Outputs are reused while newer than the
    protein files, so rebuilding is cheap.
    """
    from . import domains

    opts = cfg.raw.get("annotation")
    if not opts:
        log("[annotate] no 'annotation' section in the configuration; skipped")
        return
    if opts is True:
        opts = {}
    unknown = set(opts) - ANNOTATION_OPTIONS
    if unknown:
        raise ConfigError(f"annotation: unknown option(s) {sorted(unknown)}")
    data_dir = opts.get("data_dir")
    try:
        domains.annotate(
            cfg,
            pfam=bool(opts.get("pfam", True)),
            cog=bool(opts.get("cog", True)),
            cpus=opts.get("cpus"),
            data_dir=(cfg.path.parent / data_dir).resolve() if data_dir else None,
            cog_evalue=float(opts.get("cog_evalue", domains.COG_EVALUE)),
            rpsblast=opts.get("rpsblast"),
            force=bool(opts.get("force", False)),
            log=log,
        )
    except domains.AnnotationError as exc:
        raise ConfigError(f"annotate: {exc}") from exc
    if opts.get("alphafold"):
        from . import alphafold

        alphafold.annotate(cfg, force=bool(opts.get("force", False)), log=log)


def stage_operons(cfg: Config, log=print) -> None:
    """Read each supplied operon prediction set into work/operons.json.

    Config entries: {key, name, file, source, condition (optional filter on the file's
    condition column)}. Gene identifiers are matched to reference ids or their aliases.
    """
    import csv

    sets = cfg.raw.get("operon_sets") or []
    ref = read_tables(cfg.work_dir, cfg.reference.key)
    lookup: dict[str, str] = {}
    for r in ref:
        for g in r.genes:
            lookup.setdefault(g.id.lower(), g.id)
            for a in [g.name, *getattr(g, "aliases", [])]:
                if a:
                    lookup.setdefault(str(a).lower(), g.id)
    out = []
    for i, s in enumerate(sets):
        key = str(s.get("key") or f"set{i + 1}")
        path = (cfg.path.parent / s["file"]).resolve()
        if not path.exists() and s.get("redistribute") is False:
            # Not in the published data bundle by design; fetched locally when wanted.
            log(f"[operons] {key}: {s['file']} not found; skipped (not redistributable)")
            continue
        want = s.get("condition")
        units: dict[str, dict] = {}
        missing: set[str] = set()
        with open(path, newline="") as fh:
            rows = csv.reader((line for line in fh if not line.startswith("#")), delimiter="\t")
            header = next(rows)
            has_header = header[0].strip().lower() in ("gene", "gene_id", "locus_tag", "id")
            if not has_header:
                rows = [header, *rows]
            for row in rows:
                if len(row) < 2 or not row[0].strip():
                    continue
                cond = row[2].strip() if len(row) > 2 and row[2].strip() else None
                if want and cond != want:
                    continue
                gid = lookup.get(row[0].strip().lower())
                if gid is None:
                    missing.add(row[0].strip())
                    continue
                u = units.setdefault(
                    row[1].strip(), {"id": row[1].strip(), "genes": [], "condition": cond}
                )
                if gid not in u["genes"]:
                    u["genes"].append(gid)
        multi = sum(len(u["genes"]) >= 2 for u in units.values())
        log(
            f"[operons] {key}: {len(units)} units ({multi} with 2+ genes); "
            f"{len(missing)} identifiers not in the reference"
        )
        out.append({
            "key": key, "name": str(s.get("name", key)), "kind": "supplied",
            "source": str(s.get("source", "")),
            "letter": str(s.get("letter", "")), "color": str(s.get("color", "")),
            "units": list(units.values()),
            "url": str(s["url"]) if s.get("url") else
                   (f"https://pubmed.ncbi.nlm.nih.gov/{s['pmid']}/" if s.get("pmid") else None),
        })  # fmt: skip
    (cfg.work_dir / "operons.json").write_text(json.dumps(out))


EFFECT_ORDER = {"IND": 0, "REP": 1, "no": 2, "NA": 3}


def _read_regulators(
    cfg: Config, ref: list[Replicon], datasets: list[dict], log=print, public: bool = False
) -> dict | None:
    """Transcription-factor binding: which genes each regulator binds, what happened to those
    genes when the regulator was perturbed, and the correlation of each regulator with each of
    its targets across every expression data set.

    Correlations are computed here, for these pairs only: the band stored for the triangle holds
    just nearby pairs, and a regulator's targets are scattered over the genome.
    """
    import csv

    r = cfg.raw.get("regulators")
    if not r:
        return None
    if public and r.get("redistribute") is False:
        log("[bundle] public build: leaving out regulators (redistribute: false)")
        return None
    base = cfg.path.parent
    path = base / str(r["file"])
    if not path.exists():
        raise ConfigError(f"{cfg.path}: regulators.file not found: {path}")
    ids = {g.id for rep in ref for g in rep.genes}
    tfs: dict[str, dict] = {}
    skipped = 0
    with open(path, newline="") as fh:
        for row in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
            tf, target = (row.get("regulator") or "").strip(), (row.get("target") or "").strip()
            if tf not in ids or target not in ids:
                skipped += 1
                continue
            rec = tfs.setdefault(tf, {"targets": []})
            rec["targets"].append({
                "g": target,
                "d": _as_int(row.get("distance")),
                "e": (row.get("effect") or "").strip() or "NA",
                "lfc": _as_float(row.get("effect_size")),
                "p": _as_float(row.get("effect_p")),
            })  # fmt: skip

    out_label = (r.get("sites_label") or "").strip()
    motifs = r.get("motifs")
    if motifs:
        mpath = base / str(motifs)
        if not mpath.exists():
            raise ConfigError(f"{cfg.path}: regulators.motifs not found: {mpath}")
        with open(mpath, newline="") as fh:
            for row in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                tf = (row.get("regulator") or "").strip()
                if tf not in ids:
                    continue
                pwm = []
                for col in str(row.get("pwm") or "").split(";"):
                    vals = [v for v in col.split(",") if v != ""]
                    if len(vals) == 4:
                        pwm.append([round(float(v), 4) for v in vals])
                m = {"consensus": (row.get("consensus") or "").strip()}
                if pwm:
                    m["pwm"] = pwm
                for k, conv in (("e_value", _as_float), ("n_sites", _as_int)):
                    v = conv(row.get(k))
                    if v is not None:
                        m[k] = v
                tfs.setdefault(tf, {"targets": []})["motif"] = m

    # Predicted sites: a motif match in a promoter, with how often that regulator's
    # predictions were confirmed by the binding experiment.
    pred = r.get("predicted_sites")
    sites: list[dict] = []
    if pred:
        ppath = base / str(pred)
        if not ppath.exists():
            raise ConfigError(f"{cfg.path}: regulators.predicted_sites not found: {ppath}")
        with open(ppath, newline="") as fh:
            for row in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                tf = (row.get("regulator") or "").strip()
                target = (row.get("target") or "").strip()
                if tf not in ids or target not in ids:
                    continue
                sites.append({
                    "tf": tf,
                    "g": target,
                    "o": _as_int(row.get("offset")),
                    "s": (row.get("strand") or "+").strip(),
                    "sc": _as_float(row.get("score")),
                    "p": _as_float(row.get("p")),
                    "seq": (row.get("matched_sequence") or "").strip().upper(),
                    "chip": str(row.get("chip", "")).strip().lower() in ("true", "1", "yes"),
                    "prec": _as_float(row.get("precision")),
                })  # fmt: skip
        for st in sites:
            tfs.setdefault(st["tf"], {"targets": []})
        n_conf = sum(1 for st in sites if st["chip"])
        log(f"[bundle] predicted binding sites: {len(sites)} "
            f"({n_conf} also seen in the binding experiment)")  # fmt: skip

    # Functional enrichment of each regulator's bound set, already corrected and filtered.
    enr = r.get("enrichment")
    if enr:
        epath = base / str(enr)
        if not epath.exists():
            raise ConfigError(f"{cfg.path}: regulators.enrichment not found: {epath}")
        n_e = 0
        with open(epath, newline="") as fh:
            for row in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"):
                tf = (row.get("regulator") or "").strip()
                if tf not in tfs:
                    continue
                tfs[tf].setdefault("enrichment", []).append({
                    "ont": (row.get("ontology") or "").strip(),
                    "method": (row.get("method") or "").strip(),
                    "label": (row.get("label") or "").strip(),
                    "n_hit": _as_int(row.get("n_hit")),
                    "n_set": _as_int(row.get("n_set")),
                    "stat": _as_float(row.get("stat")),
                    "q": _as_float(row.get("q")),
                })  # fmt: skip
                n_e += 1
        for rec in tfs.values():
            if rec.get("enrichment"):
                rec["enrichment"].sort(key=lambda e: e["q"] if e["q"] is not None else 1)
        log(f"[bundle] enrichment: {n_e} significant results")

    # Correlation of each regulator with each of its targets, per expression data set.
    import numpy as np

    from ocb import correlation

    keys = []
    for d in datasets:
        vp = cfg.work_dir / f"{d['key']}.values.npz"
        if not vp.exists():
            continue
        z = np.load(vp)
        vals, genes = z["values"], [str(g) for g in z["genes"]]
        row_of = {g: i for i, g in enumerate(genes)}
        keys.append(d["key"])
        n_done = 0
        for st in sites:
            i, j = row_of.get(st["tf"]), row_of.get(st["g"])
            st.setdefault("r", {})
            if i is not None and j is not None and st["g"] != st["tf"]:
                v = correlation.pearson_pair(vals[i], vals[j])
                if v is not None:
                    st["r"][d["key"]] = v
        for tf, rec in tfs.items():
            i = row_of.get(tf)
            for t in rec["targets"]:
                j = row_of.get(t["g"])
                v = None
                # A regulator that binds its own promoter would otherwise score r = 1 with itself.
                if i is not None and j is not None and t["g"] != tf:
                    v = correlation.pearson_pair(vals[i], vals[j])
                t.setdefault("r", {})
                if v is not None:
                    t["r"][d["key"]] = v
                    n_done += 1
        log(f"[bundle] regulator-target correlations in {d['name']}: {n_done}")

    for rec in tfs.values():
        rec["targets"].sort(key=lambda t: (EFFECT_ORDER.get(t["e"], 9), abs(t["d"] or 0)))
    n_t = sum(len(v["targets"]) for v in tfs.values())
    extra = f" ({skipped} rows skipped: identifiers not in the reference)" if skipped else ""
    log(f"[bundle] regulators: {len(tfs)} with {n_t} target genes{extra}")
    return {
        "name": str(r.get("name", "DNA binding")),
        "source": str(r.get("source", "")),
        "url": str(r.get("url", "")),
        "effect_label": str(r.get("effect_label", "on perturbation of the regulator")),
        "caveat": str(r.get("caveat", "")),
        "motif_note": str(r.get("motif_note", "")),
        "enrichment_note": str(r.get("enrichment_note", "")),
        "datasets": keys,
        "tfs": tfs,
        "sites": sites,
        "sites_note": str(r.get("sites_note", "")),
        "sites_label": out_label,
        "no_sites_note": str(r.get("no_sites_note", "")),
    }


def _as_int(v) -> int | None:
    try:
        return int(float(str(v).strip()))
    except (TypeError, ValueError):
        return None


def _as_float(v) -> float | None:
    try:
        f = float(str(v).strip())
    except (TypeError, ValueError):
        return None
    return None if f != f else round(f, 4)


def _gene_classes(cfg: Config, ref: list[Replicon], log=print) -> list[dict] | None:
    """Runs of neighbouring genes that belong to the same broad functional class.

    Classes are declared in the configuration as name and product patterns, so this works for any
    organism. Only runs of at least ``min_run`` consecutive genes are kept: the point is to mark
    the landmarks of a genome, not to colour every scattered member of a family.
    """
    import re

    spec = cfg.raw.get("gene_classes")
    if not spec:
        return None
    classes = []
    for c in spec.get("classes", []):
        classes.append({
            "label": str(c["label"]),
            "color": str(c.get("color", "#888")),
            "name": re.compile(c["name_pattern"]) if c.get("name_pattern") else None,
            "product": re.compile(c["product_pattern"], re.I) if c.get("product_pattern") else None,
        })  # fmt: skip
    min_run = int(spec.get("min_run", 3))
    out = []
    for rep in ref:
        genes = sorted(rep.genes, key=lambda g: g.start)
        labels = []
        for g in genes:
            hit = None
            for c in classes:
                if (c["name"] and g.name and c["name"].search(g.name)) or (
                    c["product"] and g.product and c["product"].search(g.product)
                ):
                    hit = c["label"]
                    break
            labels.append(hit)
        i = 0
        while i < len(genes):
            if labels[i] is None:
                i += 1
                continue
            j = i
            while j + 1 < len(genes) and labels[j + 1] == labels[i]:
                j += 1
            if j - i + 1 >= min_run:
                out.append({"rep": rep.id, "label": labels[i], "start": genes[i].start,
                            "end": genes[j].end, "n": j - i + 1,
                            "first": genes[i].id, "last": genes[j].id})  # fmt: skip
            i = j + 1
    order = {c["label"]: k for k, c in enumerate(classes)}
    out.sort(key=lambda r: (order.get(r["label"], 99), r["start"]))
    log(f"[bundle] gene classes: {len(out)} clusters of {min_run}+ neighbouring genes")
    return {"legend": [{"label": c["label"], "color": c["color"]} for c in classes],
            "min_run": min_run, "clusters": out}  # fmt: skip


def _genes_without_data(cfg: Config, d: dict) -> list[str]:
    """Genes with no measured value anywhere in this data set.

    Worth naming in the viewer: with ``gene_row: all`` the row carries tRNA, rRNA and ncRNA genes
    that these platforms never measure, and every diamond touching one is blank. Saying which gene
    is missing beats a bare "no data".
    """
    path = cfg.work_dir / f"{d['key']}.values.npz"
    if not path.exists():
        return []
    import numpy as np

    z = np.load(path)
    vals, genes = z["values"], [str(g) for g in z["genes"]]
    empty = ~np.isfinite(vals).any(axis=1)
    return [g for g, e in zip(genes, empty, strict=True) if e]


def _tour_highlights(
    ref: list[Replicon], ops: list[dict], corr: list[dict], log=print, n: int = 6
) -> list[dict]:
    """The most tightly co-expressed operons, for the guided tour to visit.

    Picked from the published operon maps rather than invented: a unit qualifies if its genes are
    consecutive on the chromosome and every adjacent pair in it has a correlation, and units are
    ranked by the mean of those correlations.
    """
    if not corr or not ops:
        return []
    d = corr[0]
    out = []
    for rep in ref:
        ids = [g.id for g in rep.genes]
        pos = {g: i for i, g in enumerate(ids)}
        names = {g.id: (g.name or "") for g in rep.genes}
        band = (d.get("bands") or {}).get(rep.id)
        if not band:
            continue
        for st in ops:
            for u in st.get("units", []):
                genes = [g for g in u.get("genes", []) if g in pos]
                if len(genes) < 4:
                    continue
                idx = sorted(pos[g] for g in genes)
                if idx[-1] - idx[0] != len(idx) - 1:
                    continue
                rs = []
                for i in range(idx[0], idx[-1]):
                    row = band[i] if i < len(band) else None
                    v = row[0] if row else None
                    if v is None:
                        rs = []
                        break
                    rs.append(v)
                if not rs:
                    continue
                span = [ids[i] for i in range(idx[0], idx[-1] + 1)]
                label = " ".join(x for x in (names[g] for g in span) if x)[:60]
                out.append(
                    {
                        "rep": rep.id,
                        "first": ids[idx[0]],
                        "last": ids[idx[-1]],
                        "middle": ids[(idx[0] + idx[-1]) // 2],
                        "n": len(idx),
                        "mean_r": round(sum(rs) / len(rs), 3),
                        "set": st.get("name", ""),
                        "names": label,
                    }
                )
    out.sort(key=lambda x: -x["mean_r"])
    # ATP synthase is present and tightly co-expressed in essentially every bacterium, so if a
    # unit of it qualifies it leads the tour, whatever organism this build is for.
    picked, seen = [], set()
    anchor = next(
        (h for h in out if sum(w.lower().startswith("atp") for w in h["names"].split()) >= 3),
        None,
    )
    if anchor:
        picked.append(anchor)
        seen.add(anchor["first"][:5])
    for h in out:
        if h["first"][:5] in seen:
            continue
        seen.add(h["first"][:5])
        picked.append(h)
        if len(picked) >= n:
            break
    if picked:
        best = max(h["mean_r"] for h in picked)
        log(f"[bundle] tour: {len(picked)} tightly co-expressed operons, best mean r {best}")
    return picked


def stage_bundle(cfg: Config, log=print, public: bool = False) -> Path:
    ref = read_tables(cfg.work_dir, cfg.reference.key)
    comps = [(c, read_tables(cfg.work_dir, c.key)) for c in cfg.comparisons]
    orth = _read_orthologs(cfg)
    corr = []
    for d in expression_datasets(cfg):
        if public and d.get("redistribute") is False:
            log(
                f"[bundle] public build: leaving out expression data {d['key']} "
                "(redistribute: false)"
            )
            continue
        path = cfg.work_dir / f"{d['key']}.band.json"
        if not path.exists():
            log(f"[bundle] warning: no correlations for {d['key']}; run the correlate stage")
            continue
        band = json.loads(path.read_text())
        st = band.get("stats") or {}
        entry_scatter = write_scatter_data(cfg, d, log)
        corr.append({
            "scatter": entry_scatter,
            "key": d["key"], "name": d["name"], "source": str(d.get("source", "")),
            "short_name": str(d.get("short_name") or d["name"]),
            "flagged": _read_flagged(cfg, d),
            "no_data": _genes_without_data(cfg, d),
            "k": band["k"], "bands": band["bands"],
            "samples": st.get("samples"), "genes_with_data": st.get("genes_with_data"),
        })  # fmt: skip

    summary = [
        f"Operon Correlation Browser {__version__}, built {_dt.date.today().isoformat()}",
        f"Configuration: {cfg.path.name}",
        f"Reference: {cfg.reference.name}, "
        f"{sum(len(r.genes) for r in ref)} genes on {len(ref)} replicon(s)",
    ]
    for c, reps in comps:
        summary.append(
            f"{c.name}: {sum(len(r.genes) for r in reps)} genes, "
            f"{len(orth[c.key])} orthologs of reference genes"
        )
    for c in corr:
        summary.append(f"Expression {c['name']}: {c['samples']} samples, "
                       f"{c['genes_with_data']} reference genes with data")  # fmt: skip
    if not corr:
        summary.append("Expression: none")
    ops = _read_operons(cfg, log, public)
    summary += [
        "Operon sets: " + (", ".join(s.get("name", s["key"]) for s in ops) if ops else "none"),
        f"Output: {cfg.output}",
    ]
    inputs = [p.name for g in [cfg.reference, *cfg.comparisons] for p in g.genbank]
    data = {
        "schema": 1,
        "meta": {
            "title": cfg.title,
            "tool_version": __version__,
            "built": _dt.date.today().isoformat(),
            "genes_in_view": cfg.genes_in_view,
            "max_genes_in_view": cfg.max_genes_in_view,
            "color_min": cfg.color_min,
            "color_max": cfg.color_max,
            "auto_flip": cfg.auto_flip,
            "summary": summary,
            "inputs": inputs,
            "citations": cfg.citations,
        },
        "reference": {
            "key": cfg.reference.key,
            "display_name": cfg.reference.name,
            "genome_version": ", ".join(r.id for r in ref),
            "replicons": [_replicon_dict(r) for r in ref],
        },
        "comparisons": [
            {"key": c.key, "display_name": c.name, "replicons": [_replicon_dict(r) for r in reps]}
            for c, reps in comps
        ],
        "orthologs": orth,
        "correlations": {"default": corr[0]["key"] if corr else None, "datasets": corr},
        "operon_sets": ops,
        "annotation": _read_annotation(
            cfg, [cfg.reference.key] + [c.key for c in cfg.comparisons], log
        ),
        "site_sets": _read_sites(cfg, [r.id for r in ref], log, public),
        "similar_pairs": _similar_pairs(cfg, ref, log),
        "junctions": _read_junctions(cfg, ref, log, public),
        "gene_tables": _read_gene_tables(cfg, ref, log, public),
        "regulators": _read_regulators(cfg, ref, corr, log, public),
        "gene_classes": _gene_classes(cfg, ref, log),
        "tour": _tour_highlights(ref, ops, corr, log),
    }
    if cfg.gene_pages:
        summary.append("Per-gene pages: one redirect page per reference gene, GENE.html")
    index = write_site(data, cfg.output, gene_pages=cfg.gene_pages)
    for line in summary:
        log(f"[bundle] {line}")
    return index
