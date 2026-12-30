"""R8399. Squared S coefficients and a direct high-temperature trace."""
from fractions import Fraction
from math import isqrt, prod

from agents.astra.scripts.primitive_bound import ceiling, cusp, exponents
from mpmath import mp


def left_square(n):
    assert ceiling(n) == 2 and cusp(n, 1) == 0
    assert all(r.denominator == 1 for r in exponents(n).values())
    return prod(Fraction(m) ** int(-r) for m, r in exponents(n).items())


def test_spin_sign():
    # Up to conjugation in each plane. A full turn changes the spin sign.
    cases = {}
    for quarters in range(4):
        turns = quarters + 2 * (3 - quarters)
        if turns % 2:
            det = 2**quarters * 4 ** (3 - quarters)
            square = left_square(8) * det
            assert square.denominator == 1
            assert isqrt(square.numerator) ** 2 != square
            cases[quarters] = square
    assert cases == {1: 2 * 64**2, 3: 2 * 32**2}


def test_thirds():
    assert left_square(6) * 3**3 == 108**2


def test_direct_trace():
    # Raw products at tau=i/y, without using eta or theta transformations.
    with mp.workdps(65):
        y = 32
        q = mp.exp(-2 * mp.pi / y)
        for n, angles, expected in [
            (8, (1, 1, 1), 32 * mp.sqrt(2)),
            (8, (1, 2, 2), 64 * mp.sqrt(2)),
            (6, (1, 1, 1), 108),
        ]:
            left = 1 / q
            for m, r in exponents(n).items():
                left *= mp.qp(q**m) ** int(r)
            value = y * left
            for a in angles:
                t = mp.mpf(a) / (4 if n == 8 else 3)
                z = mp.exp(2j * mp.pi * t)
                right = q ** (-mp.mpf(1) / 12) / abs(mp.qp(q * z, q)) ** 2
                energy = -mp.mpf(1) / 12 + t * (1 - t) / 2
                value *= right * mp.exp(2 * mp.pi * y * energy)
            assert abs(value / expected - 1) < mp.mpf("1e-9")


def test_mixed_sign():
    # R11327: residues 9,3,2 mod 8. Fourth power still moves two planes.
    from sympy import pi, simplify, sin

    turns = (9, 3, 2)
    assert [(4 * k) % 8 for k in turns] == [4, 4, 0]
    det = prod(4 * sin(pi * k / 8) ** 2 for k in turns)
    assert simplify(left_square(8) * det) == 32**2
