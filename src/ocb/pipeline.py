"""Run the build stages (plan section 4.3).

Each stage reads the previous stages' files from the work directory and writes
its own, so any stage can be re-run alone and its output inspected.
Stages not yet implemented are skipped with a note.
"""

from __future__ import annotations

import csv
import datetime as _dt
import json
import shutil
from pathlib import Path

from ocb import __version__
from ocb.bundle import write_site
from ocb.config import Config, ConfigError
from ocb.ingest import Replicon, read_genome, read_tables, write_tables

STAGES = ("ingest", "orthology", "correlate", "operons", "bundle")


def run(cfg: Config, stage: str | None = None, log=print) -> Path | None:
    stages = [stage] if stage else list(STAGES)
    index = None
    for s in stages:
        if s == "ingest":
            stage_ingest(cfg, log)
        elif s == "orthology":
            stage_orthology(cfg, log)
        elif s == "correlate":
            stage_correlate(cfg, log)
        elif s == "bundle":
            index = stage_bundle(cfg, log)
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
        bands, stats = {}, {}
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
        out = {"k": k, "bands": bands, "stats": stats}
        (cfg.work_dir / f"{d['key']}.band.json").write_text(json.dumps(out))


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


def stage_bundle(cfg: Config, log=print) -> Path:
    ref = read_tables(cfg.work_dir, cfg.reference.key)
    comps = [(c, read_tables(cfg.work_dir, c.key)) for c in cfg.comparisons]
    orth = _read_orthologs(cfg)
    corr = []
    for d in expression_datasets(cfg):
        path = cfg.work_dir / f"{d['key']}.band.json"
        if not path.exists():
            log(f"[bundle] warning: no correlations for {d['key']}; run the correlate stage")
            continue
        band = json.loads(path.read_text())
        st = band.get("stats") or {}
        corr.append({
            "key": d["key"], "name": d["name"], "source": str(d.get("source", "")),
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
    summary += [
        "Operon sets: none yet",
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
        "operon_sets": [],
        "site_sets": [],
    }
    index = write_site(data, cfg.output)
    for line in summary:
        log(f"[bundle] {line}")
    return index
