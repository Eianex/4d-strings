# ruff: noqa: E501, E741
"""Checks of origin-21.  Run: pytest -o addopts= origin21_test.py   (about 2 min)"""
from fractions import Fraction as Fr

import numpy as np
from origin20_dims import shifts
from origin21_bound import taus
from origin21_chiral import Chiral, solve
from origin21_identity import symmetric
from origin21_quarter import Quarter
from origin21_turns import program


def test_identity_six_dimensions():
    """Laplacian from the momenta = c V + second term, D = 6, A2 + A2, h breaking to SO(16)^2 (no massless scalar of h)."""
    dM = next(d for (m, _), d in shifts("A2+A2").items() if m == 0)
    v, lap, a, t = symmetric("A2+A2", 6, "D8", "D8", dM, 4.)
    assert abs(a / v + 24) < 1e-9 and abs(lap - a - t) < 1e-5 * abs(lap) and lap < 0


def test_chiral_bound():
    """Both kinds of C violation: a mean of masses^2 is negative for every lattice point."""
    for d in (3, 7):
        b, act, _ = solve(Chiral(d), taus(4, 2), top=12., dx=.05, verbose=False)
        assert b < -5


def test_right_ground_energy():
    """Least NS energy of a turn: O class -(1 - S)/2, S = sum |theta|; only three planes reach 0 without half turns."""
    def e(th, odd):
        r = min(sum((x + y) ** 2 for x, y in zip(c, th, strict=True)) for c in _charges(len(th), odd))
        return -Fr(1, 2) + r / 2 + sum(abs(x) * (1 - abs(x)) for x in th) / 2
    for th in ([Fr(1, 4)], [Fr(1, 2)], [Fr(1, 3)] * 2, [Fr(1, 2)] * 2, [Fr(1, 3)] * 3, [Fr(1, 4), Fr(1, 4), Fr(1, 2)]):
        assert e(th, 0) == -(1 - sum(th)) / 2
    assert e([Fr(1, 4)], 1) == -Fr(1, 8) and e([Fr(1, 3)] * 3, 0) == 0


def _charges(n, odd):
    import itertools
    return [c for c in itertools.product((-1, 0, 1), repeat=n) if sum(c) % 2 == odd]


def test_programs():
    assert program(4, (), 16, (1, 1))[0] is not None                  # the space of origin-20
    assert all((r := program(8, (2,) * p, q, ())) is None or r[0] is None for p in range(1, 4) for q in range(4))   # quarter turn, no unit vector: nothing neutral is kept


def test_quarter_engine():
    """Unit vectors with three phases 1/4 or more leave a tachyon in g^2."""
    Q = Quarter("D12D12", 0, 1)
    t, good = Q.search(starts=8)
    assert Q.k == 8 and t == 0 and good
    for v in good:
        n, moved, sp = Q.square(v)
        assert n and (moved or any(min(x) for x in sp))
    assert np.isclose(Q.det2, 1)


def test_sixth_engine():
    """The energies of the six sectors fall where the order of each power asks; every shift tried keeps a tachyon."""
    from origin21_sixth import cases
    rng, n = np.random.default_rng(3), 0
    for Q in cases("E6E6E6E6"):
        n += 1
        done = 0
        while done < 3:
            v = rng.integers(0, 12, len(Q.I)) @ Q.I / 12
            if Q.level(v):
                done += 1
                assert all(Q.quantised(v))
        assert Q.search(starts=2)[0] > 0
    assert n == 2
