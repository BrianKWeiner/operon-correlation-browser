"""Offline tests of the tuberculosis expression builders (examples/tuberculosis/).

Strain calling in the three --strains modes, the BCG/M. bovis -> Rv locus tag map
(synthetic GenBank records in tests/fixtures/tb_expression/), and the labeling of
array samples in a SuperSeries seen by the RNA-seq builder.
"""

import gzip
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "examples" / "tuberculosis"))
FIX = Path(__file__).resolve().parent / "fixtures" / "tb_expression"

pytest.importorskip("Bio")
import bovis_map as B  # noqa: E402
import build_expression as A  # noqa: E402
import build_expression_rnaseq as R  # noqa: E402

MODES = ("h37rv", "extended", "extended+bcg")


def calls(text, series="", **kw):
    return {m: A.call_strain(text, series, m, **kw) for m in MODES}


# ------------------------------------------------------------------ strain calling


def test_h37rv_accepted_in_every_mode():
    assert set(calls("strain: H37Rv | wild type").values()) == {("H37Rv", True)}


def test_h37rv_derived_in_every_mode():
    assert set(calls("strain: H37Rv | genotype: ΔphoP").values()) == {("H37Rv-derived", True)}
    assert set(calls("mc2 6206 culture").values()) == {("H37Rv-derived", True)}


def test_cdc1551():
    c = calls("strain: CDC1551 | genotype: wild type")
    assert c["h37rv"] == ("other", False)
    assert c["extended"] == ("CDC1551", True)
    assert c["extended+bcg"] == ("CDC1551", True)


def test_erdman_mutant():
    c = calls("strain: Erdman | genotype: pstA1 knockout")
    assert c["h37rv"] == ("other", False)
    assert c["extended"] == c["extended+bcg"] == ("Erdman-derived", True)


def test_h37ra_including_a_digit_suffix():
    assert calls("strain: H37Ra")["extended"] == ("H37Ra", True)
    assert calls("sample H37Ra19 day 3")["extended"] == ("H37Ra", True)
    assert calls("strain: H37Ra")["h37rv"] == ("other", False)


def test_bcg_from_organism_and_strain_field():
    org = "Mycobacterium tuberculosis variant bovis BCG str. Pasteur 1173P2"
    own = "Log phase control rep1 | culture | strain: Pasteur 1173P2"
    c = calls(own + " | " + org, own=own, organism=org)
    assert c["h37rv"] == ("other", False)
    assert c["extended"] == ("other (M. bovis BCG)", False)
    assert c["extended+bcg"] == ("BCG Pasteur", True)


@pytest.mark.parametrize(
    "own, expected",
    [
        ("strain: BCG SSI 1331 wild type", "BCG Danish"),
        ("BCG Japan hypoxia", "BCG Tokyo"),
        ("bacille Calmette-Guerin (BCG) Connaught JPG strain", "BCG Connaught"),
        ("BCG Danish obtained from Institut Pasteur", "BCG Danish"),
        ("M. bovis BCG culture", "BCG"),
        ("Mycobacterium bovis AF2122/97 culture", "M. bovis"),
        ("BCG with empty pMV361", "BCG-derived"),
        ("M. bovis delta nadABC mutant", "M. bovis-derived"),
    ],
)
def test_bcg_strain_names(own, expected):
    assert A.call_strain(own, "", "extended+bcg", own=own) == (expected, True)


def test_two_strain_hybridization_is_mixed():
    own = "H37Rv dosR KO vs BCG with pMFdosR | strain: H37Rv | strain: BCG"
    assert calls(own, own=own)["extended+bcg"] == ("mixed (M. tuberculosis and M. bovis)", False)


def test_common_h37rv_reference_design():
    """GSE11315-like: each array is a BCG strain against an H37Rv reference channel."""
    desc = "12 BCG strains were examined as well as M. tuberculosis H37Rv and M. bovis."
    org = "Mycobacterium tuberculosis H37Rv | Mycobacterium tuberculosis variant bovis BCG"
    own = "BCG Moscow NO | log phase broth culture | bacille Calmette-Guerin (BCG) Moscow strain"
    assert A.call_strain(" ".join([own, org, desc]), "", "extended+bcg", own=own,
                         organism=org) == ("BCG Moscow", True)  # fmt: skip
    # the H37Rv arrays of the same series: rejected by default (the description names
    # M. bovis), called by their own text with extended+bcg
    own = "Mycobacterium tuberculosis H37Rv NO | M. tuberculosis wild-type strain H37Rv"
    org = "Mycobacterium tuberculosis H37Rv"
    c = calls(" ".join([own, org, desc]), own=own, organism=org)
    assert c["h37rv"] == ("other", False)
    assert c["extended+bcg"] == ("H37Rv", True)


def test_clinical_isolate_rejected_in_every_mode():
    for text in ("Beijing clinical isolate 1", "strain: HN878", "GC1237ΔphoPR::phoPR-bovis"):
        c = calls(text, own=text)
        assert not any(ok for _, ok in c.values()), (text, c)


def test_series_text_fallback():
    c = calls("rep1", "Transcriptome of M. tuberculosis H37Rv under starvation")
    assert set(c.values()) == {("H37Rv (series description)", True)}
    c = calls("rep1", "RNA-seq of M. tuberculosis CDC1551 in hypoxia")
    assert c["h37rv"] == ("other (series description)", False)
    assert c["extended"] == c["extended+bcg"] == ("CDC1551 (series description)", True)
    c = calls("rep1", "Gene expression profiling of M. bovis BCG strain under hypoxia")
    assert c["h37rv"] == ("other (series description)", False)
    assert c["extended"] == ("other (M. bovis BCG, series description)", False)
    assert c["extended+bcg"] == ("BCG (series description)", True)
    assert set(calls("rep1", "Gene expression").values()) == {("unknown", True)}


# ------------------------------------------------------------------ BCG / Mb -> Rv map


@pytest.mark.parametrize(
    "raw, key",
    [
        ("BCG_0002c", "BCG_0002"),
        ("bcg_0002C", "BCG_0002"),
        ("BCG_RS00005", "BCG_RS00005"),
        ("Mb0006c", "MB0006"),
        ("BQ2027_MB0006C", "MB0006"),
        ("BQ2027_MB3229A", "MB3229A"),
        ("gene:BCG_0001", "BCG_0001"),
        ("Rv0001", None),
        ("BCG_0001;BCG_0002", None),
    ],
)
def test_bovis_ids(raw, key):
    assert B.find_bovis_id(raw) == key


def reference():
    ids = [ln.split("\t")[1] for ln in (FIX / "genes.tsv").read_text().splitlines()[1:]]
    keys = {next(iter(A.tags_in(g))): g for g in ids}

    def rv_of(text):
        t = A.tags_in(text)
        return keys.get(t.pop()) if len(t) == 1 else None

    return rv_of


def test_bovis_map_evidence():
    rv_of = reference()
    loci = B.parse_loci([FIX / "bcg_refseq.gbk", FIX / "bcg_original.gbk", FIX / "mb_original.gbk"])
    ref = B.h37rv_evidence(FIX / "h37rv.gbk", rv_of, {"dnaq": "Rv0004"})
    out, rows = B.build_map(loci, rv_of, ref)
    ev = {r["tags"]: (r["rv"], r["evidence"]) for r in rows}
    # RefSeq tag and old tag form one locus; the curated note beats the RefSeq inference
    assert ev["BCG_0001,BCG_RS00005"] == ("Rv0001", "note")
    assert ev["BCG_0002,BCG_RS00010"] == ("Rv0002", "identical protein")
    assert ev["BCG_0003,BCG_RS00015"] == ("Rv0003", "protein inference")
    assert ev["BCG_0004,BCG_RS00020"] == ("Rv0004", "name")
    assert ev["BCG_0005"] == ("Rv0005", "via Mb")
    assert ev["BCG_RS00025"] == ("", "none")
    assert ev["MB0005"] == ("Rv0005", "note")  # 'similar to Rv1417' later in the note
    assert ev["MB0006"] == ("", "none")  # fusion of Rv0006c and Rv0007: ambiguous
    assert ev["MB0008"] == ("Rv0008c", "note")  # 5' end of Rv0008c
    assert out["BCG_RS00005"] == out["BCG_0001"] == "Rv0001"
    assert "BCG Pasteur 1173P2: 5/5 loci" in B.coverage(rows, 10)


def test_rnaseq_mapper_uses_the_map_only_for_bcg_ids(monkeypatch, tmp_path):
    monkeypatch.setattr(R, "GENES", FIX / "genes.tsv")
    monkeypatch.setattr(R, "BOVIS_CACHE", tmp_path)
    monkeypatch.setattr(R, "H37RV_GENBANK", FIX / "h37rv.gbk")
    paths = [FIX / "bcg_refseq.gbk", FIX / "bcg_original.gbk", FIX / "mb_original.gbk"]
    monkeypatch.setattr(R, "ensure_records", lambda cache, download: paths)

    monkeypatch.setitem(R.OPTS, "strains", "h37rv")
    m = R.GeneMapper()
    assert m("BCG_0002c") is None and m.bovis is None  # default build: never loaded
    assert m("Rv0002") == "Rv0002"

    monkeypatch.setitem(R.OPTS, "strains", "extended+bcg")
    m = R.GeneMapper()
    assert m("Rv0003") == "Rv0003" and m.bovis is None  # Rv ids alone: not loaded
    assert m("BCG_0002c") == "Rv0002"
    assert m("BQ2027_MB0008") == "Rv0008c"
    assert m("BCG_RS00025") is None
    assert (tmp_path / "bovis_rv_map.tsv").exists()


# ------------------------------------------------------------------ rejected-series reasons


def superseries(tmp_path, monkeypatch):
    d = tmp_path / "GSE900001" / "matrix"
    d.mkdir(parents=True)
    for f in FIX.glob("GSE900001-*_series_matrix.txt"):
        with open(f, "rb") as src, gzip.open(d / (f.name + ".gz"), "wb") as dst:
            shutil.copyfileobj(src, dst)
    monkeypatch.setattr(R, "RAW", tmp_path)
    return {"accession": "GSE900001", "title": "Synthetic SuperSeries", "summary": ""}


def test_array_samples_do_not_outvote_the_real_reason(tmp_path, monkeypatch):
    rec = superseries(tmp_path, monkeypatch)
    monkeypatch.setitem(R.OPTS, "strains", "h37rv")
    ok, why, samples, _ = R.is_eligible_series("GSE900001", rec)
    calls = {s["gsm"]: s["strain_call"] for s in samples}
    assert calls["GSM9000001"] == R.ARRAY_SAMPLE  # three array samples ...
    assert calls["GSM9000004"] == "other"  # ... and two CDC1551 RNA-seq samples
    assert not ok and why == "no H37Rv sample (strain: other)"

    monkeypatch.setitem(R.OPTS, "strains", "extended")
    ok, why, samples, _ = R.is_eligible_series("GSE900001", rec)
    assert ok and [s["gsm"] for s in samples if s["strain_ok"]] == ["GSM9000004", "GSM9000005"]


def test_majority_reason_skips_array_samples():
    reasons = [R.ARRAY_SAMPLE] * 12 + ["already used in GSE119106"] * 6 + ["only 54226 reads"] * 2
    assert R.majority_reason(reasons, "x") == "already used in GSE119106"
    assert R.majority_reason([R.ARRAY_SAMPLE] * 3, "no RNA-seq samples") == "no RNA-seq samples"
