"""Map PA14 locus tags onto PAO1 ones.

Almost every genome-wide transcript-structure dataset for *P. aeruginosa* was produced in
UCBPP-PA14, not in PAO1: Wurtzel 2012 mapped start sites in PA14, and Konikkat 2021 mapped
3' ends in PA14. The browser's reference is PAO1 (NC_002516.2), whose chromosome is 273 kb
shorter and differently arranged, so those coordinates cannot be lifted by position the way
an assembly-version change can. They have to travel by gene.

The map itself needs no extra download and no alignment. Wurtzel's Table S7 lists, for each
transcription unit, the PA14 genes it contains and their PAO1 homologs, in the same order,
and the two lists have the same length in all 3,505 rows that carry both. Zipping them gives
5,304 PA14-to-PAO1 pairs, which covers 86% of the gene names Konikkat uses. Using the
authors' own homology calls is also better than recomputing them: it keeps the whole chain
inside one CC BY source, and it is the assignment the measurements were interpreted under.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

PA14_TAG = re.compile(r"PA14_\d+", re.I)
PAO1_TAG = re.compile(r"PA\d{4}", re.I)


def _split(cell: object) -> list[str]:
    s = str(cell or "").strip()
    if not s or s.lower() == "nan":
        return []
    return [x.strip() for x in s.split(",") if x.strip()]


def build(
    table, pa14_col: str = "Genes in TU", pao1_col: str = "Gene homologs in PAO1"
) -> dict[str, str]:
    """Derive the tag map from Wurtzel's transcription-unit table.

    Rows whose two gene lists differ in length are skipped rather than aligned by guesswork;
    in the published table there are none, but a silently mis-zipped row would attach a real
    measurement to the wrong gene, which is the one failure mode worth refusing outright.
    """
    out: dict[str, str] = {}
    for _, r in table.iterrows():
        a, b = _split(r.get(pa14_col)), _split(r.get(pao1_col))
        if not b or len(a) != len(b):
            continue
        for x, y in zip(a, b, strict=True):
            if PA14_TAG.fullmatch(x) and PAO1_TAG.fullmatch(y):
                out.setdefault(x.upper(), y.upper())
    return out


def write(path: Path, mapping: dict[str, str], kept: set[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["pa14", "pao1", "in_reference"])
        for k in sorted(mapping):
            w.writerow([k, mapping[k], "" if kept is None else int(mapping[k] in kept)])
