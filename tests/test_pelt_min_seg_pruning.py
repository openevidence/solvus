"""`_pelt_joint` must return the optimal partition when `min_seg` > 1."""
import math

import numpy as np
import pytest

from solvus.ploidy import _pelt_joint

PEN = 4.0 * math.log(30_000)


def _cost(z_lrr, z_baf, w_baf, s, t):
    x, y, w = z_lrr[s:t], z_baf[s:t], w_baf[s:t]
    c = float(np.sum((x - x.mean()) ** 2))
    if w.sum() > 0.0:
        c += float(np.sum(w * (y - np.average(y, weights=w)) ** 2))
    return c


def _objective(segs, z_lrr, z_baf, w_baf, pen):
    return sum(_cost(z_lrr, z_baf, w_baf, s, t) for s, t in segs) + pen * (len(segs) - 1)


def _best_objective(z_lrr, z_baf, w_baf, pen, min_seg):
    """Unpruned O(n^2) optimal partition."""
    m = z_lrr.size
    f = np.full(m + 1, np.inf)
    f[0] = -pen
    for t in range(min_seg, m + 1):
        f[t] = min(f[s] + _cost(z_lrr, z_baf, w_baf, s, t) + pen for s in range(t - min_seg + 1))
    return float(f[m])


def test_start_beaten_at_t_can_still_win_before_t_opens_a_segment():
    z = np.zeros(40)
    z[37:] = [7.0, 7.0, -14.0]
    w = np.zeros(40)
    # Start 0 loses at t = 39, but 39 cannot open a 2-bin segment, so start 0 is still the optimum at 40.
    assert _pelt_joint(z, w, w, PEN) == [(0, 40)]
    assert _pelt_joint(z[::-1], w, w, PEN) == [(0, 40)]


@pytest.mark.parametrize("min_seg", [1, 2, 3])
def test_noise_free_steps_are_recovered_exactly(min_seg):
    z = np.repeat([0.0, 5.0, 0.0], 20)
    w = np.zeros(60)
    assert _pelt_joint(z, w, w, PEN, min_seg=min_seg) == [(0, 20), (20, 40), (40, 60)]


@pytest.mark.parametrize("min_seg", [1, 2, 3])
def test_matches_unpruned_optimal_partition(min_seg):
    rng = np.random.default_rng(7)
    for _ in range(60):
        m = int(rng.integers(2 * min_seg, 26))
        level = np.repeat(rng.normal(0.0, 6.0, m), rng.integers(1, 6, m))[:m]
        z_lrr = level + rng.normal(size=m)
        w_baf = np.where(rng.random(m) < 0.8, rng.uniform(80.0, 1500.0, m), 0.0)
        z_baf = rng.normal(size=m) / np.sqrt(np.maximum(w_baf, 1.0))
        segs = _pelt_joint(z_lrr, z_baf, w_baf, PEN, min_seg=min_seg)
        assert segs[0][0] == 0 and segs[-1][1] == m
        assert all(a[1] == b[0] for a, b in zip(segs, segs[1:]))
        assert min(t - s for s, t in segs) >= min_seg
        rev = _pelt_joint(z_lrr[::-1], z_baf[::-1], w_baf[::-1], PEN, min_seg=min_seg)
        assert rev == [(m - t, m - s) for s, t in reversed(segs)]
        got = _objective(segs, z_lrr, z_baf, w_baf, PEN)
        assert got == pytest.approx(_best_objective(z_lrr, z_baf, w_baf, PEN, min_seg), rel=1e-9)
