import numpy as np
import pytest

from ocb.correlation import pearson_band, pearson_pair


def test_perfect_and_anti_correlation():
    a = np.array([1.0, 2, 3, 4, 5])
    assert pearson_pair(a, 2 * a + 1) == 1.0
    assert pearson_pair(a, -a) == -1.0


def test_missing_values_are_pairwise():
    a = np.array([1.0, 2, np.nan, 4, 5])
    b = np.array([2.0, 4, 6, np.nan, 10])
    assert pearson_pair(a, b) == 1.0  # uses the three shared samples
    assert pearson_pair(a, b, min_shared=4) is None


def test_zero_variance_is_no_data():
    assert pearson_pair(np.ones(5), np.arange(5.0)) is None


def test_band_linear_vs_circular():
    rng = np.random.default_rng(0)
    expr = rng.normal(size=(5, 20))
    lin = pearson_band(expr, k=2, circular=False)
    circ = pearson_band(expr, k=2, circular=True)
    assert lin[4] == [None, None] and lin[3][1] is None
    assert circ[4][0] == pearson_pair(expr[4], expr[0])
    assert circ[3][1] == pearson_pair(expr[3], expr[0])
    assert lin[0] == circ[0]


def test_values_rounded():
    rng = np.random.default_rng(1)
    v = pearson_band(rng.normal(size=(3, 10)), k=1, circular=False)[0][0]
    assert round(v, 3) == v


def test_load_expression_aliases_and_centering(tmp_path):
    from ocb.correlation import load_expression

    # Two series with different baselines: uncentered, genes a and b look correlated
    # only because both are high in series 2.
    (tmp_path / "e.tsv").write_text(
        "gene\ts1\ts2\ts3\ts4\ts5\ts6\n"
        "a\t1\t2\t1\t11\t10\t11\n"
        "B_OLD\t2\t1\t2\t10\t11\t10\n"
        "zzz\t1\t1\t1\t1\t1\t1\n"
    )
    (tmp_path / "s.tsv").write_text("gsm\tgse\ns1\tX\ns2\tX\ns3\tX\ns4\tY\ns5\tY\ns6\tY\n")
    ids = ["a", "b", "c"]
    raw, rep = load_expression(tmp_path / "e.tsv", ids, {"B_OLD": "b"})
    assert rep["rows_unmatched"] == 1 and rep["unmatched"] == ["zzz"]
    assert rep["genes_with_data"] == 2 and np.isnan(raw[2]).all()
    assert pearson_pair(raw[0], raw[1]) > 0.9
    cen, _ = load_expression(tmp_path / "e.tsv", ids, {"B_OLD": "b"}, tmp_path / "s.tsv", "gse")
    assert pearson_pair(cen[0], cen[1]) == -1.0


def test_band_from_square_and_long(tmp_path):
    from ocb.correlation import band_from_correlation

    (tmp_path / "sq.tsv").write_text(
        "x\ta\tb\tc\na\t1\t0.5\t0.2\nb\t0.5\t1\t-0.3\nc\t0.2\t-0.3\t1\n"
    )
    (tmp_path / "long.tsv").write_text("gene_a\tgene_b\tr\na\tb\t0.5\nb\tc\t-0.3\n")
    sq = band_from_correlation(tmp_path / "sq.tsv", ["a", "b", "c"], 2, circular=False)
    lg = band_from_correlation(tmp_path / "long.tsv", ["a", "b", "c"], 2, circular=False)
    assert sq == [[0.5, 0.2], [-0.3, None], [None, None]]
    assert lg == [[0.5, None], [-0.3, None], [None, None]]


def test_zscore_within_group_and_small_groups(tmp_path):
    from ocb.correlation import load_expression

    (tmp_path / "e.tsv").write_text("gene\ts1\ts2\ts3\ts4\ts5\ts6\ts7\na\t1\t2\t3\t10\t30\t50\t5\n")
    (tmp_path / "s.tsv").write_text("gsm\tgse\ns1\tX\ns2\tX\ns3\tX\ns4\tY\ns5\tY\ns6\tY\ns7\tZ\n")
    m, rep = load_expression(tmp_path / "e.tsv", ["a"], None, tmp_path / "s.tsv", "gse",
                             scale="zscore", min_group_size=2)  # fmt: skip
    assert rep["samples"] == 6  # the one-sample group Z is dropped
    assert np.allclose(m[0, :3], m[0, 3:])  # both series identical after z-scoring


def test_samples_listed_twice_must_agree(tmp_path):
    from ocb.correlation import load_expression

    (tmp_path / "e.tsv").write_text("gene\ts1\ts2\ts3\ts4\na\t1\t2\t3\t4\nb\t2\t1\t4\t3\n")
    (tmp_path / "ok.tsv").write_text("sample\tgse\ns1\tA\ns1\tA\ns2\tA\ns3\tB\ns4\tB\n")
    load_expression(tmp_path / "e.tsv", ["a", "b"], samples=tmp_path / "ok.tsv", center_by="gse")
    (tmp_path / "bad.tsv").write_text("sample\tgse\ns1\tA\ns1\tC\ns2\tA\ns3\tB\ns4\tB\n")
    with pytest.raises(ValueError, match="listed twice"):
        load_expression(
            tmp_path / "e.tsv", ["a", "b"], samples=tmp_path / "bad.tsv", center_by="gse"
        )
