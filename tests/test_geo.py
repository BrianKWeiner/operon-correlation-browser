"""The organism-general GEO RNA-seq builder, ocb.geo.

Only the offline parts: deciding what a column of numbers is, finding the identifier
column, and reading the shapes of file real supplements arrive in. The harvest itself
needs the network and is not tested here.
"""

from __future__ import annotations

import csv
import gzip
import io
import tarfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

from ocb.geo import SeriesMeta, column_type, columns_to_gsm, map_index, tables_in, to_float
from ocb.sources import GeneMap

rng = np.random.default_rng(0)


def _genes(tmp_path: Path, n: int = 800) -> Path:
    p = tmp_path / "genes.tsv"
    with open(p, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "replicon",
                "id",
                "name",
                "product",
                "start",
                "end",
                "strand",
                "type",
                "pseudo",
                "aliases",
            ]
        )
        for i in range(n):
            w.writerow(
                [
                    "NC_000913.3",
                    f"b{i:04d}",
                    f"gene{i}",
                    "",
                    i * 10 + 1,
                    i * 10 + 9,
                    "+",
                    "CDS",
                    0,
                    f"ECK{i:04d}",
                ]
            )
    return p


def _col(values) -> pd.Series:
    return pd.Series(values, dtype=float)


def test_counts_are_recognised_and_normalised_as_counts():
    v = _col(rng.integers(0, 5000, 900))
    kind, _ = column_type("GSM1_raw_counts", v, "")
    assert kind == "counts"


def test_small_nonnegative_range_reads_as_log_not_linear():
    """A TPM column and a log2 column look alike until you look at the range."""
    assert column_type("sample1", _col(rng.uniform(0, 14, 900)), "")[0] == "log"
    assert column_type("sample1_TPM", _col(rng.uniform(0, 9000, 900)), "")[0] == "linear"


def test_differential_expression_columns_are_rejected():
    for name in ("log2FoldChange", "padj", "pvalue", "baseMean", "FDR"):
        kind, why = column_type(name, _col(rng.uniform(0, 5000, 900)), "")
        assert kind == "reject", f"{name} was accepted as {kind}"


def test_annotation_columns_are_rejected():
    for name in ("start", "end", "strand", "gene_length", "chromosome"):
        assert column_type(name, _col(rng.integers(1, 5e6, 900)), "")[0] == "reject"


def test_fractions_and_centred_ratios_are_rejected():
    assert column_type("x", _col(rng.uniform(0, 1, 900)), "")[0] == "reject"
    assert column_type("x", _col(rng.normal(0, 1.5, 900)), "")[0] == "reject"


def test_too_few_values_is_rejected_not_guessed():
    assert column_type("GSM1", _col(rng.uniform(0, 100, 10)), "")[0] == "reject"


def test_map_index_finds_the_id_column_wherever_it_sits(tmp_path):
    gm = GeneMap(_genes(tmp_path))
    df = pd.DataFrame(
        {
            "description": [f"some product {i}" for i in range(800)],
            "locus": [f"b{i:04d}" for i in range(800)],
            "GSM1": rng.integers(0, 999, 800),
        }
    )
    out, n = map_index(df, gm)
    assert n == 800 and list(out.index[:2]) == ["b0000", "b0001"]
    assert "locus" not in out.columns and "GSM1" in out.columns


def test_map_index_resolves_through_aliases(tmp_path):
    gm = GeneMap(_genes(tmp_path))
    df = pd.DataFrame(
        {"id": [f"ECK{i:04d}" for i in range(800)], "GSM1": rng.integers(0, 999, 800)}
    )
    out, n = map_index(df, gm)
    assert n == 800 and out.index[0] == "b0000"


def test_map_index_survives_blanks_in_the_id_column(tmp_path):
    """A nullable string dtype carries NA through astype(str); this used to crash."""
    gm = GeneMap(_genes(tmp_path))
    ids: list = [f"b{i:04d}" for i in range(800)] + [None, float("nan")]
    df = pd.DataFrame(
        {"id": pd.array(ids, dtype="string"), "GSM1": list(rng.integers(0, 999, 802))}
    )
    out, n = map_index(df, gm)
    assert n == 800 and not out.empty


def test_map_index_rejects_a_table_of_the_wrong_organism(tmp_path):
    gm = GeneMap(_genes(tmp_path))
    df = pd.DataFrame(
        {"id": [f"YAL{i:03d}W" for i in range(800)], "GSM1": rng.integers(0, 999, 800)}
    )
    out, n = map_index(df, gm)
    assert out.empty and n == 0


def test_to_float_handles_the_junk_real_tables_contain():
    got = to_float(pd.Series(["1.5", "NA", "", "-", "2,5", "#N/A", "3"]))
    assert got.tolist()[0] == 1.5 and got.tolist()[4] == 2.5
    assert got.isna().sum() == 4


def test_columns_are_tied_to_samples_by_accession_in_the_header():
    meta = SeriesMeta(gse="GSE1", samples={"GSM100001": {}, "GSM100002": {}})
    got = columns_to_gsm(["GSM100001_counts", "GSM100002.bam", "other"], meta, set())
    assert got == {"GSM100001_counts": "GSM100001", "GSM100002.bam": "GSM100002"}


def test_already_used_samples_are_not_claimed_twice():
    meta = SeriesMeta(gse="GSE1", samples={"GSM100001": {}})
    assert columns_to_gsm(["GSM100001_counts"], meta, {"GSM100001"}) == {}


def _tsv_bytes() -> bytes:
    buf = io.StringIO()
    buf.write("gene\tGSM1\n")
    for i in range(800):
        buf.write(f"b{i:04d}\t{i}\n")
    return buf.getvalue().encode()


def test_tables_are_found_inside_gz_zip_and_tar(tmp_path):
    raw = _tsv_bytes()
    assert len(list(tables_in("x.tsv", raw))) == 1
    assert len(list(tables_in("x.tsv.gz", gzip.compress(raw)))) == 1

    zbuf = io.BytesIO()
    with zipfile.ZipFile(zbuf, "w") as zf:
        zf.writestr("a/counts.tsv", raw)
        zf.writestr("a/reads.bam", b"not a table")
    assert len(list(tables_in("x.zip", zbuf.getvalue()))) == 1  # the .bam is skipped

    tbuf = io.BytesIO()
    with tarfile.open(fileobj=tbuf, mode="w") as tf:
        info = tarfile.TarInfo("GSM1_counts.tsv")
        info.size = len(raw)
        tf.addfile(info, io.BytesIO(raw))
    assert len(list(tables_in("x.tar", tbuf.getvalue()))) == 1


def test_a_ragged_csv_is_skipped_row_wise_not_dropped_whole():
    """Real supplements have trailing commas; the C parser dies, the python one copes."""
    text = "gene,GSM1\n" + "".join(f"b{i:04d},{i}\n" for i in range(800)) + "oops,1,2,3,4\n"
    got = list(tables_in("x.csv", text.encode()))
    assert len(got) == 1 and got[0][1].shape[0] >= 800


def test_an_unreadable_file_is_a_skip_not_a_crash():
    assert list(tables_in("x.xlsx", b"definitely not a spreadsheet")) == []


def test_columns_are_tied_to_samples_by_title():
    """The common case: headers are sample titles, not accessions. Without this route
    every multi-organism or partial table falls back to pairing by order."""
    meta = SeriesMeta(
        gse="GSE1",
        samples={
            "GSM100001": {"title": "WT, Replicate 1", "source": ""},
            "GSM100002": {"title": "WT, Replicate 2", "source": ""},
        },
    )
    got = columns_to_gsm(["WT_Replicate_1_counts", "WT-replicate-2"], meta, set())
    assert got == {"WT_Replicate_1_counts": "GSM100001", "WT-replicate-2": "GSM100002"}


def test_title_matching_does_not_invent_a_pairing():
    """GSE291667 holds two organisms whose titles and column names disagree entirely.
    Guessing there would silently mix strains, which is worse than skipping the series."""
    meta = SeriesMeta(gse="GSE1", samples={"GSM100001": {"title": "TOP52, Replicate 2, pH 4.8"}})
    assert columns_to_gsm(["PAL2036-Isol1-pH6-8"], meta, set()) == {}


def test_one_sample_is_never_claimed_by_two_columns():
    meta = SeriesMeta(gse="GSE1", samples={"GSM100001": {"title": "WT"}})
    got = columns_to_gsm(["WT_counts", "WT_tpm"], meta, set())
    assert len(got) == 1


def test_mixed_organism_series_are_filtered_per_sample():
    """GEO's [Organism] filter works at the series level. GSE206047 holds 1,120 E. coli and
    224 B. subtilis samples in one deposit; without a per-sample check, 189 B. subtilis
    samples landed in the E. coli compendium with counts against E. coli gene rows."""
    from ocb.geo import same_organism

    eco = "Escherichia coli K-12"
    assert same_organism("Escherichia coli str. K-12 substr. MG1655", eco)
    assert same_organism("Escherichia coli BW25113", eco)
    assert not same_organism("Bacillus subtilis subsp. subtilis str. 168", eco)
    assert not same_organism("Salmonella enterica subsp. enterica", eco)
    # B. subtilis side of the same series
    bsu = "Bacillus subtilis"
    assert same_organism("Bacillus subtilis subsp. subtilis str. 168", bsu)
    assert not same_organism("Escherichia coli str. K-12 substr. MG1655", bsu)
    # GEO sometimes gives no organism; the series-level filter is then all we have
    assert same_organism("", eco)
