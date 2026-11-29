"""Load and validate the YAML configuration.

Paths in the configuration are relative to the configuration file. Every
problem is reported with the file and key it came from.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import yaml

DEFAULT_QUALIFIERS = ["locus_tag"]
TOPOLOGIES = ("circular", "linear")
GENE_ROWS = ("all", "protein_coding")


class ConfigError(ValueError):
    """An invalid configuration; the message names the file and the problem."""


@dataclass
class Genome:
    key: str
    name: str
    genbank: list[Path]
    id_qualifiers: list[str] = field(default_factory=lambda: list(DEFAULT_QUALIFIERS))
    topology: dict[str, str] = field(default_factory=dict)  # replicon id or "*" -> topology
    id_rewrite: list[tuple[str, str]] = field(default_factory=list)  # (regex, replacement)
    gene_row: str = "all"  # "all" genes, or "protein_coding" (CDS, not pseudogenes) as the original


@dataclass
class Config:
    path: Path
    title: str
    reference: Genome
    comparisons: list[Genome]
    output: Path
    work_dir: Path
    genes_in_view: int = 21
    max_genes_in_view: int = 31
    color_min: float = -0.6
    color_max: float = 1.0
    auto_flip: bool = True
    gene_pages: bool = False
    citations: list[str] = field(default_factory=list)
    raw: dict = field(default_factory=dict)


def slug(text: str) -> str:
    s = re.sub(r"[^a-z0-9]+", "_", text.lower()).strip("_")
    return s or "genome"


def load_config(path: str | Path, max_comparisons: int = 10, max_operon_sets: int = 6) -> Config:
    path = Path(path).resolve()
    if not path.exists():
        raise ConfigError(f"{path}: configuration file not found")
    try:
        raw = yaml.safe_load(path.read_text()) or {}
    except yaml.YAMLError as exc:
        raise ConfigError(f"{path}: not valid YAML: {exc}") from exc
    if not isinstance(raw, dict):
        raise ConfigError(f"{path}: top level must be a mapping of keys to values")
    base = path.parent
    default_gene_row = raw.get("gene_row", "all")

    def err(key: str, msg: str) -> ConfigError:
        return ConfigError(f"{path}: {key}: {msg}")

    def genome(entry, where: str, default_key: str) -> Genome:
        if not isinstance(entry, dict):
            raise err(where, "must be a mapping with at least 'name' and 'genbank'")
        for req in ("name", "genbank"):
            if not entry.get(req):
                raise err(f"{where}.{req}", "is required")
        files = entry["genbank"]
        files = [files] if isinstance(files, str) else list(files)
        paths = [(base / f).resolve() for f in files]
        for f, p in zip(files, paths, strict=True):
            if not p.exists():
                raise err(f"{where}.genbank", f"file not found: {f} (looked in {p.parent})")
        quals = entry.get("id_qualifiers", DEFAULT_QUALIFIERS)
        quals = [quals] if isinstance(quals, str) else list(quals)
        topo = entry.get("topology", {})
        if isinstance(topo, str):
            topo = {"*": topo}
        for k, v in topo.items():
            if v not in TOPOLOGIES:
                raise err(f"{where}.topology", f"{k}: must be 'circular' or 'linear', not {v!r}")
        rewrites = []
        for rule in entry.get("id_rewrite") or []:
            if not (isinstance(rule, list) and len(rule) == 2):
                raise err(f"{where}.id_rewrite", "each rule must be [pattern, replacement]")
            try:
                re.compile(rule[0])
            except re.error as exc:
                raise err(f"{where}.id_rewrite", f"bad pattern {rule[0]!r}: {exc}") from exc
            rewrites.append((str(rule[0]), str(rule[1])))
        gene_row = entry.get("gene_row", default_gene_row)
        if gene_row not in GENE_ROWS:
            raise err(f"{where}.gene_row", f"must be one of {GENE_ROWS}, not {gene_row!r}")
        return Genome(
            gene_row=gene_row,
            id_rewrite=rewrites,
            key=str(entry.get("key") or default_key),
            name=str(entry["name"]),
            genbank=paths,
            id_qualifiers=quals,
            topology=dict(topo),
        )

    if "reference" not in raw:
        raise err("reference", "is required")
    ref = genome(raw["reference"], "reference", "reference")
    comps_raw = raw.get("comparisons") or []
    if not isinstance(comps_raw, list):
        raise err("comparisons", "must be a list")
    if len(comps_raw) > max_comparisons:
        raise err(
            "comparisons",
            f"{len(comps_raw)} genomes given; the maximum is {max_comparisons}",
        )
    comps = [
        genome(
            c, f"comparisons[{i}]", slug(c.get("name", f"genome{i}")) if isinstance(c, dict) else ""
        )
        for i, c in enumerate(comps_raw)
    ]
    keys = [ref.key] + [c.key for c in comps]
    dup = {k for k in keys if keys.count(k) > 1}
    if dup:
        raise err("comparisons", f"duplicate genome keys {sorted(dup)}; set 'key' explicitly")
    ops = raw.get("operon_sets") or []
    if len(ops) > max_operon_sets:
        raise err("operon_sets", f"{len(ops)} sets given; the maximum is {max_operon_sets}")

    display = raw.get("display") or {}
    n = int(display.get("genes_in_view", 21))
    if n < 3 or n % 2 == 0:
        raise err("display.genes_in_view", f"must be an odd number of at least 3, not {n}")
    max_n = int(display.get("max_genes_in_view", max(31, n)))
    if max_n < n:
        raise err("display.max_genes_in_view", "must be at least genes_in_view")
    cmin = float(display.get("color_min", -0.6))
    cmax = float(display.get("color_max", 1.0))
    if not cmin < cmax:
        raise err("display", "color_min must be less than color_max")

    return Config(
        path=path,
        title=str(raw.get("title", "Operon Correlation Browser")),
        reference=ref,
        comparisons=comps,
        output=(base / raw.get("output", "site")).resolve(),
        work_dir=(base / raw.get("work_dir", "work")).resolve(),
        genes_in_view=n,
        max_genes_in_view=max_n,
        color_min=cmin,
        color_max=cmax,
        auto_flip=bool(display.get("auto_flip", True)),
        gene_pages=bool(raw.get("gene_pages", False)),
        citations=list(raw.get("citations") or []),
        raw=raw,
    )
