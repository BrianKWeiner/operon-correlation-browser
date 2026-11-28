import numpy as np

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
