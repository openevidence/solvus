"""A cheaper prefix is not a legal predecessor until a full segment fits."""
import numpy as np
import pytest

from solvus.ploidy import _pelt_joint, segment_bins_joint


@pytest.mark.parametrize("channel", ["log_ratio", "allele_depth"])
def test_short_terminal_excursion_is_not_a_breakpoint(channel):
    # At six bins the best cut is after four. A final bin reverses
    # the excursion: cutting after six is illegal and no split is best.
    x = np.array([0, 0, 0, 0, 4, 4, -4])
    bins = np.arange(x.size)
    empty = np.empty(0, dtype=int)
    for v in (x, x[::-1]):
        if channel == "log_ratio":
            lrr = 0.02 * v
            where = depth = alt = empty
        else:
            lrr = np.zeros(v.size)
            where = bins
            depth = np.full(v.size, 400)
            alt = 200 + 3 * (v + 4)
        result = segment_bins_joint(["chr1"] * v.size, bins, lrr, where, depth, alt, end=bins + 1)
        assert [(left, right) for _, left, right, _ in result] == [(0, v.size)]
        np.testing.assert_array_equal(result[0][3], bins)


def test_joint_fit_allows_the_best_legal_split_in_both_directions():
    x = np.array([-4., 4., 0., 4., -4., -4., -4., 4.])
    y = np.array([4., -4., 4., 0., 4., -4., -4., -4.])
    w = np.array([1., 4., 0., 1., 4., 0., 1., 4.])
    # With width three, all partitions have zero or one breakpoint.
    def loss(a, b):
        s = slice(a, b)
        dx = x[s] - np.mean(x[s])
        dy = y[s] - np.average(y[s], weights=w[s])
        return np.sum(dx**2 + w[s] * dy**2)

    costs = {k: loss(0, k) + loss(k, 8) for k in (3, 4, 5)}
    assert costs[5] < min(loss(0, 8), costs[3], costs[4])
    assert _pelt_joint(x, y, w, 0., min_seg=3) == [(0, 5), (5, 8)]
    assert _pelt_joint(x[::-1], y[::-1], w[::-1], 0., min_seg=3) == [(0, 3), (3, 8)]
