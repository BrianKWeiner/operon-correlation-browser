"""Build the P. aeruginosa PAO1 RNA-seq compendium from public GEO series.

Usage:  python -I build_expression.py [--limit N] [--series GSE1,GSE2]

All the work is in ocb.geo, which is organism-general; this script only supplies the
organism name and the paths. Writes into ./data/:

  expression_rnaseq.tsv.gz          gene x GSM, log2 scale, blank = missing
  expression_rnaseq_samples.tsv     one row per used GSM
  expression_rnaseq_series.tsv      one row per series considered, with why it was skipped

Raw GEO downloads are cached under ./data/geo_rnaseq/ (git-ignored) so a re-run is cheap.
Every skipped series is recorded with its reason, so the compendium can be audited without
re-running the harvest.

Nothing here is centered across samples: the correlate stage z-scores each gene within each
series, which is what lets series from different labs be combined at all.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from ocb.geo import build_compendium  # noqa: E402

HERE = Path(__file__).resolve().parent
ORGANISM = "Pseudomonas aeruginosa"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--limit", type=int, help="only the newest N series (for a trial run)")
    ap.add_argument("--series", help="comma-separated GSE accessions instead of a search")
    args = ap.parse_args()
    genes = HERE / "work" / "pae.genes.tsv"
    if not genes.exists():
        raise SystemExit(f"{genes} not found: run `ocb build --stage ingest config.yaml` first")
    out = build_compendium(
        ORGANISM,
        genes,
        HERE / "data",
        HERE / "data" / "geo_rnaseq",
        limit=args.limit,
        series=args.series.split(",") if args.series else None,
    )
    print()
    for k, v in out.items():
        print(f"{k}: {v}")


if __name__ == "__main__":
    main()
