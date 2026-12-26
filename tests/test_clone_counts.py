"""Exact reductions and detection probabilities for the SNV clone mixture."""
from __future__ import annotations

import numpy as np
import pytest

from solvus import _core, ploidy


@pytest.mark.parametrize("width", [1, 2, 5, 7, 8, 9])
def test_ordered_clone_counts(width):
    # Very unequal weights: counting duplicates then multiplying rounds
    # differently. The uncompressed row order is part of the fit.
    rng = np.random.default_rng(71)
    weights = np.exp(rng.uniform(-700, 20, (73, width)))
    rows = rng.integers(0, len(weights), 1027, dtype=np.intp)
    group = rng.integers(0, 6, rows.size, dtype=np.intp)
    for w in (weights, np.asfortranarray(weights), weights[::-1, ::-1]):
        expected = np.zeros((7, width))
        np.add.at(expected, group, w[rows])
        actual = _core._ordered_clone_counts(w, rows, group, len(expected))
        assert actual.shape == expected.shape and actual.tobytes() == expected.tobytes()
        if width > 1:
            total = _core._ordered_clone_counts(w, rows, np.zeros_like(group), 1)
            assert total[0].tobytes() == w[rows].sum(axis=0).tobytes()


def test_ordered_clone_counts_rejects_invalid_views():
    w = np.ones((2, 3))
    r = np.arange(2, dtype=np.intp)
    bad = np.ndarray(r.shape, dtype=r.dtype, buffer=bytearray(r.nbytes + 1), offset=1)
    bad[:] = r
    for args in (
        (w, r - 1, r, 2), (w, r + 1, r, 2), (w, r, r, 1), (w, r, r - 1, 2),
        (w, r[:1], r, 2), (w, r, r[:, None], 2), (w, bad, r, 2), (w, r, r, 0),
    ):
        with pytest.raises(ValueError):
            _core._ordered_clone_counts(*args)


@pytest.mark.parametrize("copies,conc,lowest", [(2, 0., 0), (3, 42., 2), (7, 0., 3), (8, 47., 3), (9, 50., 65)])
def test_compressed_clone_fit_matches_expanded_arrays(monkeypatch, copies, conc, lowest):
    # Same total copy number but different multiplicity distributions;
    # same depth but different observed counts; duplicated rows, shuffled.
    maj = np.array([1, 2, 3, copies], dtype=np.int32)
    minor = np.array([1, 2, 1, 0], dtype=np.int32)
    rng = np.random.default_rng(5)
    seg = np.tile(np.arange(4, dtype=np.int32), 31)
    dp = rng.integers(94, 99, seg.size, dtype=np.int32)
    alt = rng.integers(lowest, max(lowest + 6, 40), seg.size, dtype=np.int32)
    alt[0] = lowest
    idx = rng.permutation(np.tile(np.arange(seg.size), 3))
    args = seg[idx], dp[idx], alt[idx], maj, minor, 0.85, conc, 12
    actual = ploidy._fit_snv_clones_bic(*args)

    # Retain every observation instead of reducing equal rows. Use the
    # ordinary array implementation rather than the native scatter.
    def all_rows(a, *, axis, return_index, return_inverse):
        assert axis == 0 and return_index and return_inverse
        order = np.arange(len(a))
        return a, order, order

    monkeypatch.setattr(ploidy, "_core", None)
    with monkeypatch.context() as m:
        m.setattr(ploidy.np, "unique", all_rows)
        expected = ploidy._fit_snv_clones_bic(*args)
    assert actual.keys() == expected.keys()
    for key, value in expected.items():
        np.testing.assert_array_equal(actual[key], value, err_msg=key)
