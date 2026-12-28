# ruff: noqa: E501
"""Focused tests of task origin-13.  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts pytest -o addopts= agents/opus-5.5-high/scripts/origin13_test.py"""
import itertools

import numpy as np
import pytest
from origin13_counts import draw
from origin13_eight import EV, SIG, Eight, charge_sums, fermions, models
from origin13_planes import gauge_copies, heisenberg, word
from origin13_search import complete


@pytest.fixture(scope="module")
def cases():
    return [Eight(N, m) for _, N, m in models()]  # asserts: unimodular, characteristic vector, exchange is a symmetry


def test_square_minus_one_is_anomalous(cases):
    # sigma^2 = (-1)^F exactly: 4 x the level of sigma is always 1/2 mod 1
    rng = np.random.default_rng(0)
    for e in (cases[0], cases[2]):
        assert min(e.anom % 1, 1 - e.anom % 1) < 1e-6
        g0, kl = e.affine(4)
        pure = [c for c in itertools.product(range(2), repeat=len(kl)) if e.inside((g0 + np.array(c) @ kl) / 2 - EV)[0]]
        assert len(pure) == 1
        for _ in range(64):
            c = np.array(pure[0]) + 2 * rng.integers(0, 2, len(kl))
            v = e.shift(((g0 - 2 * e.beta + c @ kl) / 4)[:18])
            E = ((EV + v) ** 2 * SIG).sum() / 2 + (e.nL - 1) / 16 - 0.5
            assert abs(4 * E % 1 - 0.5) < 1e-6


def test_order_four_is_closed():
    for i in (0, 2):
        _, out, others = complete(i, 4)
        assert not others and out["no forced tachyon, S2 = (-1)^F"] == 1


def test_divided_strings_are_consistent_and_violate_c(cases):
    rng, broken = np.random.default_rng(3), 0
    for e in cases:
        for n in (4, 8):
            v = draw(e, n, rng)
            z = rng.normal(size=len(e.tor))
            t = charge_sums(fermions(e, v, n), z / np.linalg.norm(z))
            assert abs(t[1]) < 1e-6 and abs(t[5] - 5 / 6 * t[3]) < 1e-6
            broken += abs(t[3]) > 1e-3
    assert broken >= 4


def test_one_plane_splits_three_points_but_not_a_gauge_triplet():
    assert heisenberg() == {(1, 2): 9}
    e, n, v = gauge_copies()
    w = word(e, v)
    assert n == 8 and list(w.values()) == [24, 24, 24] and {k[0] for k in w} == {(1, 1, 1)}
