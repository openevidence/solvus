"""The mixture of clones behind the allele fractions of SNVs."""
from __future__ import annotations

import numpy as np
import pytest
from scipy.stats import betabinom, binom

from solvus.ploidy import _fit_snv_clones_bic


def _planted(seed, n, depth, rho, clones, states, least=3):
    """Calls with at least so many mutated molecules; clones: (ccf, weight), the first on one or all major copies."""
    rng = np.random.default_rng(seed)
    a, b = np.array(states).T
    seg = rng.integers(0, len(states), n)
    which = rng.choice(len(clones), n, p=[w for _, w in clones])
    copies = np.where((which == 0) & (rng.random(n) < 0.5), a[seg], 1) * np.array([c for c, _ in clones])[which]
    dp = rng.poisson(depth, n)
    alt = rng.binomial(dp, np.minimum(rho * copies / (rho * (a + b)[seg] + 2 * (1 - rho)), 1.0))
    keep = alt >= least
    return seg[keep].astype(np.int32), dp[keep].astype(np.int32), alt[keep].astype(np.int32), a.astype(np.int32), b.astype(np.int32), which[keep], copies[keep]


@pytest.mark.parametrize("conc", [0.0, 42.0])
def test_one_clone_has_the_likelihood_of_counts_that_can_be_called(conc):
    rng = np.random.default_rng(5)
    dp = rng.integers(20, 90, 400).astype(np.int32)
    alt = np.maximum(3, rng.binomial(dp, 0.4)).astype(np.int32)
    one = np.ones(1, dtype=np.int32)
    fit = _fit_snv_clones_bic(np.zeros(400, dtype=np.int32), dp, alt, one, one, 0.8, conc=conc)
    assert alt.min() == 3 and fit["n_clones"] == 1
    law = betabinom(dp, 0.4 * conc, 0.6 * conc) if conc else binom(dp, 0.4)
    assert fit["ll"] == pytest.approx(np.sum(law.logpmf(alt) - law.logsf(2)), rel=1e-9)


@pytest.mark.parametrize("conc", [0.0, 60.0])
def test_order_repeats_and_threads_change_nothing(conc):
    seg, dp, alt, a, b, *_ = _planted(3, 900, 60, 0.8, [(1.0, 0.6), (0.4, 0.4)], [(1, 1), (2, 1), (3, 0), (2, 2)])
    first = _fit_snv_clones_bic(seg, dp, alt, a, b, 0.8, conc=conc)
    order = np.random.default_rng(1).permutation(seg.size)
    again = _fit_snv_clones_bic(seg[order], dp[order], alt[order], a, b, 0.8, conc=conc, threads=4)
    for key in ("ll", "bic", "evidence", "n_clones", "clone_ccfs", "clone_weights"):
        assert first[key] == again[key], key
    np.testing.assert_array_equal(first["snv_ccf"][order], again["snv_ccf"])
    np.testing.assert_array_equal(first["snv_mult"][order], again["snv_mult"])


def test_planted_clones_come_back():
    states = [(1, 1), (2, 1), (2, 0), (2, 2)]
    seg, dp, alt, a, b, which, copies = _planted(11, 3000, 120, 0.9, [(1.0, 0.5), (0.55, 0.3), (0.2, 0.2)], states)
    fit = _fit_snv_clones_bic(seg, dp, alt, a, b, 0.9, conc=0.0)
    assert fit["n_clones"] == 3
    np.testing.assert_allclose(fit["clone_ccfs"], [1.0, 0.55, 0.2], atol=0.03)
    assert np.mean(fit["snv_mult"][which == 0] == copies[which == 0]) > 0.9


def test_mutations_lie_on_copies_that_part_of_the_cells_have():
    """A segment with 1.5 major copies has mutations in all cells on one copy, and on both copies of half of them."""
    rng = np.random.default_rng(2)
    dp = np.full(1200, 200, dtype=np.int32)
    copies = np.where(rng.random(1200) < 0.5, 1.0, 1.5)
    alt = rng.binomial(dp, copies / 2.5).astype(np.int32)
    fit = _fit_snv_clones_bic(np.zeros(1200, dtype=np.int32), dp, alt, np.array([1.5]), np.array([1.0]), 1.0, conc=0.0)
    whole = _fit_snv_clones_bic(np.zeros(1200, dtype=np.int32), dp, alt, np.array([2]), np.array([1]), 1.0, conc=0.0)
    assert fit["n_clones"] == 1 and fit["bic"] < whole["bic"] - 20
