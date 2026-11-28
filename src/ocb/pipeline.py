"""Run the build stages (plan section 4.3).

Each stage reads the previous stages' files from the work directory and writes
its own, so any stage can be re-run alone and its output inspected.
Stages not yet implemented are skipped with a note.
"""

from __future__ import annotations

import csv
import datetime as _dt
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
        th = orthology.Thresholds(
            **{
                k: opts[k]
                for k in ("evalue", "min_identity", "min_coverage", "sensitivity")
                if k in opts
            }  # fmt: skip
        )
        exe = opts.get("executable")
        if exe:
            exe = str((cfg.path.parent / exe).resolve()) if "/" in exe else shutil.which(exe)
        try:
            orth = orthology.compute(
                cfg.work_dir / f"{cfg.reference.key}.proteins.faa",
                [(c.key, cfg.work_dir / f"{c.key}.proteins.faa") for c in cfg.comparisons],
                cfg.work_dir, th, exe, log,
            )  # fmt: skip
        except orthology.OrthologyError as exc:
            raise ConfigError(str(exc)) from exc
    orthology.write_table(cfg.work_dir / "orthologs.tsv", ref_ids, orth, cfg.reference.key)
    for c in cfg.comparisons:
        log(f"[orthology] {c.name}: {len(orth[c.key])} orthologs")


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
    summary += [
        "Expression: none yet",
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
        "correlations": {"default": None, "datasets": []},
        "operon_sets": [],
        "site_sets": [],
    }
    index = write_site(data, cfg.output)
    for line in summary:
        log(f"[bundle] {line}")
    return index
