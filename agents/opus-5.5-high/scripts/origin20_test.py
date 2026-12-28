# ruff: noqa: E501, E741
"""Checks of origin-20.  Run: pytest -o addopts= origin20_test.py   (about 40 s)"""
import numpy as np
import pytest
from origin20_dims import masses, shifts
from origin20_energy import MASS, Psi
from origin20_minima import degree, light, seven, three
from origin20_quarter import scan_e8


def point(S, cap=1.06, eps=.012):
    """A generic tachyon-free plane orthogonal to the fixed roots."""
    for seed in range(20):
        rng = np.random.default_rng(seed)
        N, b = S.climb(S.start(rng), cap=cap)
        for _ in range(10 if b > 1.04 else 0):
            E = S.left(N)
            M = S.ortho(S.move(N, eps * rng.normal(size=(2, len(E))), E))
            if S.room(M) > 1.002:
                return M, S.room(M)
    raise AssertionError


def test_c_violation_without_massless_scalars_of_h():
    """Two kinds of C violation (degree 3 and 7), each inside the tachyon-free region, with every scalar of h massive."""
    found = set()
    for S in (three(), seven()):
        M, b = point(S)
        w, n, r = S.vectors(M, 1.0)
        assert b > 1 and not ((n <= 1) & (n >= -1)).any()
        found.add(degree(S, M))
    assert found == {3, 7}


def test_slope_and_trace():
    S = three()
    N, _ = point(S)
    E = S.left(N)
    X = np.random.default_rng(0).normal(size=(2, len(E)))
    v, s, h = S.value(N, cut=4.5, E=E)
    e = 1e-3
    a, b = (S.value(S.move(N, t * X, E), 0, 4.5)[0] for t in (e, -e))
    assert abs((a - b) / 2 / e - s @ X.ravel()) < 3e-2 * np.linalg.norm(s)
    # the space is curved by the three fixed roots: the sum over all 32 directions needs the full frame
    S.roots, S.basis = S.roots[:0], np.eye(len(S.g))
    _, _, h = S.value(N, cut=4.5)
    S.cls = Psi
    assert abs(S.value(N, 0, 4.5)[0] - np.trace(h)) < 1e-3 * abs(np.trace(h))
    assert np.trace(h) * MASS < -900


def test_leading_count():
    """Factors that carry the spinor weight (Q1 + Q2 + Q3)/2: twice the index of its orbit is above the Coxeter number."""
    index = lambda dim, norm, rank: dim * norm / rank                 # noqa: E731
    rows = {"E7": (index(56, 1.5, 7), 18), "D6": (index(32, 1.5, 6), 10), "A5": (index(20, 1.5, 5), 6), "A1 of (2,2,2)": (8 * .5, 2), "A1 of (2n,2), n = 2": (4 * 2 * .5, 2)}
    assert all(2 * i > h for i, h in rows.values())


def test_four_dimensions():
    """Independent value for the scalars of 1005 and 1114 (nosusy-z3: 40.63 +- 1.16, 62.4 +- 1.2)."""
    for (m, _), d in shifts("E6").items():
        if m:
            r, _, lo, _ = masses("E7", "E7" if abs(m - 1) < 1e-6 else "D8", "E6", 4, d)
            assert abs(r["E7 (1)"] / 3 - (40.63 if abs(m - 1) < 1e-6 else 62.4)) < 1.5 and lo > 1.33


@pytest.mark.parametrize(("M", "left"), [(4, 3), (8, 0), (12, 0)])
def test_even_turns(M, left):
    assert len(scan_e8(M)[2]) == left


def test_light_has_spinor():
    S = three()
    N, _ = point(S)
    assert len(light(S, N)[1]) >= 8
