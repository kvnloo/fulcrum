"""Several looks at one study: what is said about its cells is averaged, p-values by the evidence that they are."""
import numpy as np
import pytest
from scipy.special import ndtr

from fulcrum.looks import together


def test_average_over_the_looks():
    """A cell gets the mean over looks of what each says about the leaf in which it has the cell, a leaf of the last look the mean over its cells; one look is left as it is."""
    rng = np.random.default_rng(0)
    one, two, last = rng.integers(0, 3, 500), np.zeros(500, dtype=int), rng.integers(0, 4, 500)
    a, b, c = rng.random(3), rng.random(1), rng.random(5)                # nobody is in the fifth leaf of the last look
    cells, leaves = together([(one, {"size": a}), (two, {"size": b}), (last, {"size": c})], "size")
    np.testing.assert_allclose(cells, (a[one] + b[0] + c[last]) / 3)
    np.testing.assert_allclose(leaves[:4], [cells[last == k].mean() for k in range(4)])
    assert leaves[4] == c[4]
    cells, leaves = together([(last, {"p": c})], "p")
    assert leaves is c and np.array_equal(cells, c[last])


def test_p_values_of_looks_that_agree_stay_what_they_are():
    for p in (np.arange(1, 100) / 100, np.array([1 / 476, 1 / 35, 1.0])):    # to the last digit: what is asked is p <= alpha
        at = np.arange(len(p))
        cells, leaves = together([(at, {"p": p})] * 4, "p")
        np.testing.assert_allclose(cells, p, rtol=1e-11)
        assert np.all(cells <= p) and np.array_equal(leaves, cells)
    p = np.array([1 / 476, 0.01, 0.05, 0.3, 0.9, 1.0])
    mixed = together([(np.arange(6), {"p": p}), (np.arange(6), {"p": p[::-1]})], "p")[0]
    assert np.all(mixed >= np.minimum(p, p[::-1])) and np.all(mixed <= np.maximum(p, p[::-1])) and np.allclose(mixed, mixed[::-1])


@pytest.mark.parametrize("alike", [0.0, 0.3, 0.6, 0.9])
@pytest.mark.parametrize("looks", [2, 4, 8])
def test_p_values_put_together_are_right_however_much_the_looks_have_in_common(alike, looks):
    rng = np.random.default_rng(1)
    z = np.sqrt(alike) * rng.normal(size=(1, 100_000)) + np.sqrt(1 - alike) * rng.normal(size=(looks, 100_000))
    p, at = np.ceil(ndtr(-z) * 476) / 476, np.arange(100_000)            # as from 475 reference sets
    mixed = together([(at, {"p": q}) for q in p], "p")[0]
    assert np.mean(mixed <= 0.05) < 0.052 and np.mean(mixed <= 0.01) < 0.0105
    if alike == 0.9:
        assert np.mean(mixed <= 0.05) > 0.046
