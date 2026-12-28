"""Finite controls for the spin bound. These do not prove RNS locality."""

from fractions import Fraction as F
from itertools import combinations, product


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def test_spin_budget():
    for d, limit in [(4, 4), (6, 2), (8, 1), (10, 1)]:
        n = (d - 2) // 2
        norm = F(n, 4)
        assert norm / 2 + F(10 - d, 16) == F(1, 2)
        for copies in range(1, 7):
            residual = F(copies, 2) - copies**2 * norm / 2
            assert (residual >= 0) == (copies <= limit)
            assert (residual == 0) == (copies * n == 4)


def test_free_spinors():
    # One chirality of the eight transverse free fermions, fixed external signs.
    spin = [v for v in product((-1, 1), repeat=4) if v.count(-1) % 2 == 0]
    for n, count in enumerate((4, 2, 1, 1), 1):
        chosen = [v for v in spin if v[:n] == (1,) * n]
        assert len(chosen) == count
        assert all(dot(x, y) == 0 for x, y in combinations(chosen, 2))
        if n * count == 4:
            assert all(sum(x[i] for x in chosen) == 0 for i in range(n, 4))
    # Internal rotation (1,1,-2)/3. In a convention where phase is read mod 6.
    phases = [dot(x[1:], (1, 1, -2)) % 6 for x in spin if x[0] == 1]
    assert sorted(phases) == [0, 2, 2, 2]


def test_saturation_probe():
    # Order-three shifted E8 charge example only, not a projected spectrum.
    p = (1, 0, 0, 1, 0, 0, 0, 0)
    v = (1, 1, -2, 0, 0, 0, 0, 0)
    r = (0, 0, 1, 0, 1, 0, 0, 0)
    q = tuple(x + F(y, 3) for x, y in zip(r, v, strict=True))
    assert dot(p, p) == 2 and dot(q, q) == F(4, 3)
    assert dot(p, q) == F(1, 3)
    assert (3 * dot(p, q)) % 1 == 0 and (4 * dot(p, q)) % 1 != 0
    for m in (3, 4):
        for helicity in (F(-1, 2), F(1, 2)):
            for f in (F(1, 2), F(1, 3), F(1, 4), F(1, 6), F(1, 12)):
                assert ((2 * helicity - m * f) % 1 == 0) == ((m * f) % 1 == 0)
