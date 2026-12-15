"""Visible families of the N(E6^4) completions as a function of the hidden left shift.

Author: opus-5.5-high (2026-12-15), continuing astra's #130 while astra is offline (R099).
Note: notes/three-family-scan.md.

Every left twist built from Weyl elements is inner, hence equivalent to a left shift (R092,
notes/niemeier-e6-z6ii.md S1). So every completion of the visible E6 (copy 1) of N(E6^4) with a
Weyl left twist is the left-untwisted asymmetric orbifold with total left shift h + y: h the
visible shift (copy 1) and y a hidden shift on copies 0, 2, 3 (orthogonal to the plane F in
copy 0). The visible chiral content is a function of y alone, and this module computes it.

`FastShell` is the left factor theta_{Gamma^g}[shift]/eta^22 of the shift picture (capped at the
massless bound p^2 <= 2, as R090's Shell), with the lattice data (LLL reduction, discriminant
group, Weil representation) computed once per lattice and the bilinear form in floats, rounded
to the exact denominator (asserted): about three times faster than z6ii_g3.Factor here.
"""

from __future__ import annotations

import copy
from collections import Counter
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from strings4d.z6ii_g3 import Factor

_PROTO: dict = {}


class FastShell(Factor):
    """Shift-picture left factor with cached lattice data and float bilinear form."""

    DEN = 5184          # (6 * 12)^2: Gamma^g has determinant 12, shifts have denominator 6

    def __init__(self, g, init, shift, shape, charge_matrix=None):   # noqa: D107
        key = tuple(int(x) for x in sp.Matrix(g))
        if key not in _PROTO:
            proto = Factor(g, init, [0] * sp.Matrix(g).rows, shape, charge_matrix)
            proto.gf = np.array(proto.gq, dtype=float)
            _PROTO[key] = proto
        self.__dict__.update(copy.copy(_PROTO[key].__dict__))
        self.shift = [Fraction(t) for t in shift]

    def bil(self, x, y) -> Fraction:
        v = np.array([float(t) for t in x]) @ self.gf @ np.array([float(t) for t in y])
        n = round(v * self.DEN)
        assert abs(v * self.DEN - n) < 1e-6
        return Fraction(n, self.DEN)

    def _vectors(self, xs, bound):
        return super()._vectors(xs, min(bound, 2.0001))


def fast_left(m, a):
    """left= argument of z6ii_anomaly.twisted_net for the left-untwisted glued model m."""
    from strings4d.z6ii_chirality import invariant_basis
    _, g1 = invariant_basis(m, 1)
    return FastShell(g1, {tuple([0] * g1.rows): 1}, [Fraction(int(t), 6) for t in a],
                     {1: g1.rows}, charge_matrix=g1)


def shift_coordinates(model, s6) -> tuple[int, ...] | None:
    """a with a.b1 = 6 x shift (30 coordinates, right part 0), or None if 6 x shift is not in
    Gamma^g; asserts nothing about level matching."""
    _, b1, _, _ = model
    sol = s6 * b1.T * (b1 * b1.T).inv()
    if not all(x.is_integer for x in sol) or not (sol * b1 - s6).is_zero_matrix:
        return None
    return tuple(int(x) for x in sol)


def level_matched(model, a) -> bool:
    _, _, g1, _ = model
    return (sp.Matrix([a]) * g1 * sp.Matrix([a]).T)[0] % 12 == 0


def net_spectrum(model, a) -> dict:
    """{q: net helicity} over all sectors (22 charges), half-integers asserted."""
    m, _, _, roots = model
    tw = twisted_net(m, a, left=fast_left)
    total: Counter = Counter()
    for src in (untwisted_net(m, a, roots), tw[1], tw[2], tw[3]):
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            assert abs(2 * n - round(2 * n)) < 1e-6
            total[q] += Fraction(round(2 * n), 2)
    return {q: n for q, n in total.items() if n}


MARKS_E6 = (1, 2, 2, 3, 2, 1)       # highest root of E6, Bourbaki order


def kac_points_class_zero() -> list[tuple[tuple[int, ...], sp.Matrix, int]]:
    """Kac labels s (s0 implicit, sum marks * s <= 6) of E6 shifts of order dividing 6 whose
    6 x shift y = sum s_i omega_i is in the root lattice: [(s, y in root coordinates, y^2 mod
    12)]. 49 points (with s = 0)."""
    from itertools import product

    from strings4d.niemeier_e6 import E6_CARTAN
    ci = E6_CARTAN.inv()
    out = []
    for s in product(range(7), repeat=6):
        if sum(a * b for a, b in zip(MARKS_E6, s, strict=True)) > 6:
            continue
        y = sp.Matrix([s]) * ci
        if all(v.is_integer for v in y):
            out.append((s, y, int((y * E6_CARTAN * y.T)[0]) % 12))
    return out


def two_copy_jobs() -> list[tuple[tuple[int, ...], tuple[int, ...], sp.Matrix, sp.Matrix]]:
    """Hidden shifts (y2 on copy 2, y3 on copy 3; class zero; copy 0 unshifted) with
    y2^2 + y3^2 = 0 mod 12, i.e. level matched together with a level-matched visible shift."""
    pts = kac_points_class_zero()
    return [(s2, s3, y2, y3) for s2, y2, n2 in pts for s3, y3, n3 in pts if (n2 + n3) % 12 == 0]


# ------------------------------------------------------------------ copy-0 shifts (R112)
#
# Copy 0 carries the plane F; the shift there must be orthogonal to F, i.e. in the Cartan of
# the D4 = SO(8) of E6 roots orthogonal to F. D4_SIMPLE are its simple roots in the E6 root
# coordinates of copy 0 (central node second); a D4 Kac point s (marks (1, 2, 1, 1)) gives
# 6 y0 = sum s_i omega_i. E6* ∩ F^perp is the D4 root lattice (the three minuscule D4 classes
# have half-integral E6 Dynkin labels), so 6 y0 is always in copy 0's E6 root lattice and the
# glue classes (c, 0, c, c) contain no shift orthogonal to F.

D4_SIMPLE = ((0, -1, 0, 0, 0, 0), (0, 0, -1, -1, 0, 0), (0, 0, 0, 0, -1, 0), (0, 0, 1, 0, 0, 0))
MARKS_D4 = (1, 2, 1, 1)


def d4_fundamental_weights() -> list[sp.Matrix]:
    """omega_i of the copy-0 D4 (E6 root coordinates of copy 0, 1 x 6)."""
    from strings4d.niemeier_e6 import E6_CARTAN
    al = [sp.Matrix([r]) for r in D4_SIMPLE]
    c = sp.Matrix(4, 4, lambda i, j: (al[i] * E6_CARTAN * al[j].T)[0])
    ci = c.inv()
    return [sum((ci[i, j] * al[j] for j in range(4)), sp.zeros(1, 6)) for i in range(4)]


def d4_kac_points() -> list[tuple[int, ...]]:
    """D4 Kac labels (s0 implicit, sum marks * s <= 6): 130 points."""
    from itertools import product
    return [s for s in product(range(7), repeat=4)
            if sum(a * b for a, b in zip(MARKS_D4, s, strict=True)) <= 6]


def copy0_shift(s0) -> sp.Matrix:
    """6 y0 in copy 0 (1 x 6, E6 root coordinates) for the D4 Kac labels s0."""
    om = d4_fundamental_weights()
    return sum((s0[i] * om[i] for i in range(4)), sp.zeros(1, 6))
