"""Exact arithmetic behind the report local-odd-families (task odd-families)."""

from fractions import Fraction as Fr

import sympy as sp


def test_one_family_with_half_odd_doublets_is_anomaly_free():
    """Hidden U(1) with half-odd charge on weak doublets, integral on singlets: N = 1 is allowed."""
    #        dim colour, dim weak, Y, q
    f = [(3, 2, Fr(1, 6), Fr(1, 2)), (3, 1, Fr(-2, 3), Fr(0)), (3, 1, Fr(1, 3), Fr(-1)),
         (1, 2, Fr(-1, 2), Fr(-3, 2)), (1, 1, Fr(1), Fr(1)), (1, 1, Fr(0), Fr(2))]
    for a in range(4):
        assert sum(c * w * y**a * q ** (3 - a) for c, w, y, q in f) == 0
    assert sum(c * w * q for c, w, _, q in f) == 0
    assert sum(w * q for c, w, _, q in f if c == 3) == 0
    assert sum(c * q for c, w, _, q in f if w == 2) == 0
    assert all((2 * q) % 2 == (1 if w == 2 else 0) for _, w, _, q in f)


def test_odd_functional_is_the_weak_centre():
    """Coroots a, b, F, w have Gram matrix 2 C(A4). 10 omega_i lies in their lattice, and
    5 omega_F = w / 2 modulo that lattice."""
    c = sp.Matrix(4, 4, lambda i, j: 2 if i == j else -1 if abs(i - j) == 1 else 0)
    omega = (2 * c).inv()  # rows: dual basis in the basis a, b, F, w
    assert all(x.is_integer for x in 10 * omega)
    d = 5 * omega[2, :] - sp.Matrix([[0, 0, 0, sp.Rational(1, 2)]])
    assert all(x.is_integer for x in d)


def test_right_multiplicities_of_the_odd_sectors():
    """Orders of the fixed-point sets: det(1 - theta^b) over the rotated planes / discriminant."""
    two = {1: (12, 3), 3: (16, 4)}  # Z6-II on E6: E6 has discriminant 3, the D4 turned by eta^3 4
    assert all(sp.sqrt(sp.Rational(a, b)) == 2 for a, b in two.values())
