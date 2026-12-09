"""Download curated B. subtilis regulatory interactions and convert them to a track.

Usage:  python -I fetch_regulators.py [--refresh]

Writes ./data/regulators/targets.tsv with ``regulator  target  distance  effect
effect_size  effect_p``, both genes as BSU tags. Raw downloads and provenance go to
./data/regulators/raw/ and PROVENANCE.tsv.

Source: the Gold Standard (prior network) of Arrieta-Ortiz ML, Hafemeister C, Bate AR,
et al. 2015, "An experimentally supported model of the Bacillus subtilis global
transcriptional regulatory network", Mol Syst Biol 11:839, doi:10.15252/msb.20156236,
CC BY 4.0. 3,040 previously known regulator-target interactions, each signed: activation
or repression.

Two deliberate choices, both about what the evidence can support.

  The same paper's Dataset EV4 holds 2,258 *inferred* interactions with confidence scores,
  which is a larger and more tempting table. It is not used, because those predictions were
  inferred from expression data. Showing them next to an expression-correlation triangle
  would be circular: a strong correlation would appear to corroborate an interaction that
  the correlation itself helped infer. The Gold Standard is literature-curated from
  experiments and is independent of the compendium, so agreement between the two means
  something.

  This is curated regulation, not measured binding. The tuberculosis and E. coli tracks
  come from ChIP experiments and carry peak coordinates, so those browsers can draw a site
  on the figure and say how far it sits from a start codon. There is no comparable
  genome-wide binding compendium for B. subtilis: GEO holds only four sequence-specific
  transcription-factor ChIP-seq series, the rest being condensin and replication proteins.
  So there are no coordinates here, the distance column is empty, and no site track or
  motif logo is produced. What this track does carry, and the E. coli one does not, is the
  direction of each interaction.

SubtiWiki's 244 curated regulons would be the natural complement and are better maintained,
but no first-party licence statement exists anywhere on that site; a permission request is
outstanding and nothing from it is included until that is answered in writing.

Downloaded files are only parsed, never executed. Run with ``python -I``.
"""

from __future__ import annotations

import argparse
import csv
import io
import sys
import zipfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))

from ocb.sources import GeneMap, Provenance, write_summary  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "data" / "regulators"
RAW = OUT / "raw"
GENES = HERE / "work" / "bsu.genes.tsv"

SUPP = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4670728/supplementaryFiles"
MEMBER = "MSB-11-839-s005.xls"  # Dataset EV2, the Gold Standard
EFFECT = {1: "IND", -1: "REP"}  # the viewer's vocabulary: induced / repressed


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--refresh", action="store_true")
    args = ap.parse_args()
    if not GENES.exists():
        raise SystemExit(f"{GENES} not found: run `ocb build --stage ingest config.yaml` first")
    gm = GeneMap(GENES)
    prov = Provenance(OUT / "PROVENANCE.tsv")
    zpath = prov.fetch("arrieta2015", "PMC4670728_supplementary.zip", SUPP, RAW,
                       note="Arrieta-Ortiz 2015 supplementary files (CC BY 4.0)",
                       refresh=args.refresh)  # fmt: skip
    with zipfile.ZipFile(zpath) as zf:
        data = zf.read(MEMBER)
    frame = pd.read_excel(io.BytesIO(data), sheet_name="Gold Standard", header=1)
    cols = list(frame.columns)
    # Columns are (regulator BSU, regulator name, target BSU, target name, word, sign).
    reg_c, tgt_c, sign_c = cols[0], cols[2], cols[-1]

    rows: list[tuple] = []
    seen: set[tuple[str, str]] = set()
    unmapped: set[str] = set()
    tfs: set[str] = set()
    for _, r in frame.iterrows():
        reg, tgt = gm(str(r[reg_c]).strip()), gm(str(r[tgt_c]).strip())
        if reg is None:
            unmapped.add(str(r[reg_c]).strip())
        if tgt is None:
            unmapped.add(str(r[tgt_c]).strip())
        if reg is None or tgt is None or (reg, tgt) in seen:
            continue
        seen.add((reg, tgt))
        tfs.add(reg)
        try:
            eff = EFFECT.get(int(float(r[sign_c])), "NA")
        except (TypeError, ValueError):
            eff = "NA"
        rows.append((reg, tgt, "", eff, "", ""))

    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "targets.tsv", "w", newline="") as fh:
        fh.write(
            "# Curated regulator-target interactions, the Gold Standard (prior network) of\n"
            "# Arrieta-Ortiz et al. 2015, Mol Syst Biol 11:839, CC BY 4.0.\n"
            "# Literature-curated from experiments, so independent of the expression\n"
            "# compendium: agreement between an interaction and a correlation is real\n"
            "# corroboration rather than the same evidence counted twice.\n"
            "# effect is the curated direction, IND = activation, REP = repression. distance\n"
            "# is empty because these are regulatory relationships, not binding coordinates;\n"
            "# no genome-wide binding compendium exists for this organism.\n"
        )
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["regulator", "target", "distance", "effect", "effect_size", "effect_p"])
        w.writerows(sorted(rows))
    prov.write()
    stats = [{"key": "arrieta2015", "regulators": len(tfs), "pairs": len(rows),
              "activation": sum(1 for r in rows if r[3] == "IND"),
              "repression": sum(1 for r in rows if r[3] == "REP"),
              "unmapped_ids": len(unmapped),
              "unmapped_examples": ",".join(sorted(unmapped)[:6])}]  # fmt: skip
    write_summary(OUT / "SUMMARY.tsv", stats)
    s = stats[0]
    print(f"{s['regulators']} regulators, {s['pairs']} curated interactions "
          f"({s['activation']} activation, {s['repression']} repression)")  # fmt: skip
    if unmapped:
        print(f"  {s['unmapped_ids']} identifiers unmapped: {s['unmapped_examples']}")


if __name__ == "__main__":
    main()
