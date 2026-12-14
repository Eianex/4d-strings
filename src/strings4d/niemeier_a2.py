"""An SU(3) version of the 6A + Z6-II construction: the Niemeier lattice N(A2^12).

Author: opus-5.5-high (2026-12-08). Note: notes/niemeier-a2-z6ii.md.

N(A2^12) = A2^12 glued by the extended ternary Golay code C12 ([12, 6, 6] over F3, class c of a
component = c * omega1). Its automorphism group is W(A2)^12 . 2.M12 (monomial automorphisms of
C12). An element of M12 of cycle type 1.2.3.6 whose monomial lift has every cycle sign product +1
acts on R^24 with frame shape 1^2 2^2 3^2 6^2, the frame shape of 6A in Co0. So it can replace
6A in the asymmetric Z6-II construction of strings4d.leech_plane, with SU(3) components instead
of SU(2) ones: a d-cycle of A2 components orthogonal to the spacetime plane F gives SU(3) at
level d.

Coordinates: 24 = 12 components x (coefficients on the simple roots alpha1, alpha2), left form
LEFT_FORM = diag(A2 Gram)^12. GluedModelA2 is GluedModel with this left form and action.
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
from strings4d.leech_plane import GluedModel, _primitive, find_anti_isometry, right_lattice

A2_GRAM = sp.Matrix([[2, -1], [-1, 2]])
LEFT_FORM = sp.diag(*([A2_GRAM] * 12))
OMEGA1 = sp.Matrix([[sp.Rational(2, 3), sp.Rational(1, 3)]])   # fundamental weight, root coords

# Generator [I6 | A] of the extended ternary Golay code.
TERNARY_A = [[0, 1, 1, 1, 1, 1], [1, 0, 1, 2, 2, 1], [1, 1, 0, 1, 2, 2],
             [1, 2, 1, 0, 1, 2], [1, 2, 2, 1, 0, 1], [1, 1, 2, 2, 1, 0]]

# A monomial automorphism of the code: component i -> PERM_6B[i], multiplied by SIGNS_6B[i]
# (in F3; 2 = -1). Cycle type 1.2.3.6 with every cycle sign product +1. Found by enumerating M12
# as the automorphism group of the hexads (weight-6 supports), sharply 5-transitive.
PERM_6B = (0, 2, 1, 4, 5, 7, 11, 10, 3, 6, 8, 9)
SIGNS_6B = (1, 1, 1, 2, 2, 1, 1, 2, 1, 1, 2, 1)

# A second element with the same frame shape: an M12 involution of cycle type 1^4 2^4 with a
# Coxeter element of A2 on one component of two 1-cycles and of two 2-cycles (TWIST_1422).
PERM_1422 = (0, 1, 2, 3, 11, 10, 8, 9, 6, 7, 5, 4)
SIGNS_1422 = (1, 1, 1, 1, 2, 2, 1, 1, 1, 1, 2, 2)
TWIST_1422 = (2, 3, 6, 7)
COXETER_A2 = sp.Matrix([[0, 1], [-1, -1]])     # alpha1 -> alpha2, alpha2 -> -alpha1 - alpha2
ELEMENTS = {"6B": (PERM_6B, SIGNS_6B, ()), "1422": (PERM_1422, SIGNS_1422, TWIST_1422)}


def ternary_golay_generator() -> list[list[int]]:
    return [[1 if i == j else 0 for j in range(6)] + TERNARY_A[i] for i in range(6)]


@cache
def ternary_golay_words() -> frozenset:
    g = np.array(ternary_golay_generator())
    return frozenset(tuple(int(x) for x in (np.array(c) @ g) % 3)
                     for c in itertools.product(range(3), repeat=6))


def is_code_automorphism(perm, signs) -> bool:
    words = ternary_golay_words()
    for row in ternary_golay_generator():
        y = [0] * 12
        for i in range(12):
            y[perm[i]] = (signs[i] * row[i]) % 3
        if tuple(y) not in words:
            return False
    return True


def component_cycles(perm=PERM_6B) -> list[list[int]]:
    seen: set = set()
    out = []
    for i in range(12):
        if i in seen:
            continue
        c, j = [], i
        while j not in seen:
            seen.add(j)
            c.append(j)
            j = perm[j]
        out.append(c)
    return out


@cache
def niemeier_a2_basis() -> sp.Matrix:
    """24 x 24 basis (rows, simple-root coordinates) of N(A2^12)."""
    gens = [list(sp.eye(24).row(i)) for i in range(24)]
    for row in ternary_golay_generator():
        v: list = []
        for c in row:
            v += list(c * OMEGA1)
        gens.append(v)
    h, _, r = _int_row_reduce(np.array([[int(3 * x) for x in row] for row in gens], dtype=object))
    assert r == 24
    return sp.Matrix([[sp.Rational(int(x), 3) for x in row] for row in h[:r]])


def element_6b() -> sp.Matrix:
    """24 x 24 matrix of the lattice automorphism (x -> x M on row vectors)."""
    return element_matrix("6B")


@cache
def element_matrix(name: str) -> sp.Matrix:
    """Matrix of ELEMENTS[name]: component i -> perm[i], times the sign, times the Coxeter element
    on the components listed as twisted."""
    perm, signs, twisted = ELEMENTS[name]
    m = sp.zeros(24)
    for i in range(12):
        s = 1 if signs[i] == 1 else -1
        blk = COXETER_A2 if i in twisted else sp.eye(2)
        m[2 * i:2 * i + 2, 2 * perm[i]:2 * perm[i] + 2] = s * blk
    return m


@cache
def fixed_lattice_a2(name: str = "6B") -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows in left coordinates, Gram) of N(A2^12)^g, LLL-reduced (rank 8)."""
    b = niemeier_a2_basis()
    gram = b * LEFT_FORM * b.T
    coef = b * element_matrix(name) * LEFT_FORM * b.T * gram.inv()
    mm = np.array([[int(x) for x in row] for row in (coef - sp.eye(24)).tolist()], dtype=object)
    _, u, r = _int_row_reduce(mm)
    f8 = sp.Matrix(u[r:]) * b
    g8 = f8 * LEFT_FORM * f8.T
    t, _ = lll_gram([[Fraction(int(x)) for x in row] for row in g8.tolist()])
    f8 = sp.Matrix(t) * f8
    return f8, f8 * LEFT_FORM * f8.T


def a2_2_planes_a2(name: str = "6B") -> dict[tuple[int, ...], list]:
    """Planes F in N^g with N ∩ F = A2(2), grouped by the lengths of the untwisted component
    cycles orthogonal to F (whose SU(3)'s survive). Values: [(ku, kw)] in left coordinates."""
    f8, g8 = fixed_lattice_a2(name)
    gq = [[Fraction(int(x)) for x in row] for row in g8.tolist()]
    vs = [tuple(v) for v in short_vectors(gq, 4.5)]
    n4 = [v for v in vs if any(v) and (sp.Matrix([v]) * g8 * sp.Matrix(v))[0] == 4]
    perm, _, twisted = ELEMENTS[name]
    cyc = [c for c in component_cycles(perm) if not set(c) & set(twisted)]

    def orth(vecs, c):
        return all(not any((vv * LEFT_FORM)[0, 2 * i:2 * i + 2]) for i in c for vv in vecs)

    out: dict = {}
    for i, a in enumerate(n4):
        for b in n4[i + 1:]:
            if abs((sp.Matrix([a]) * g8 * sp.Matrix(b))[0]) == 2 and _primitive(a, b):
                va, vb = sp.Matrix([a]) * f8, sp.Matrix([b]) * f8
                key = tuple(sorted(len(c) for c in cyc if orth([va, vb], c)))
                out.setdefault(key, []).append((va, vb))
    return out


class GluedModelA2(GluedModel):
    """GluedModel with N(A2^12), left form LEFT_FORM and g = element_matrix(name) + theta."""

    def __init__(self, ku: sp.Matrix, kw: sp.Matrix, name: str = "6B"):
        self.name = name
        self.ku, self.kw = ku, kw
        kb = sp.Matrix.vstack(ku, kw)
        self.gk = kb * LEFT_FORM * kb.T
        self.gn, self.theta = right_lattice()
        self.chi = find_anti_isometry(self.gk, self.gn)
        assert self.chi is not None
        gki = self.gk.inv()
        basis = niemeier_a2_basis()
        gens = []
        for i in range(24):
            lam = basis.row(i)
            c = (lam * LEFT_FORM * kb.T) * gki
            cd = c * self.gk
            y = sum((cd[j] * self.chi[j] for j in range(2)), sp.zeros(1, 6))
            gens.append(list(lam - c * kb) + list(y))
        for j in range(6):
            gens.append([0] * 24 + list(sp.eye(6).row(j)))
        den = sp.ilcm(*[sp.Rational(x).q for row in gens for x in row])
        h, _, r = _int_row_reduce(
            np.array([[int(x * den) for x in row] for row in gens], dtype=object))
        assert r == 28
        self.coords = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in h[:r]])
        self.form = sp.diag(LEFT_FORM, -self.gn)
        self.gram = self.coords * self.form * self.coords.T

    def action(self, k: int = 1) -> sp.Matrix:
        return sp.diag(element_matrix(self.name) ** k, self.theta ** k)

    def g_cubed_even(self) -> bool:
        m = self.coords * self.action(3) * self.form * self.coords.T
        return all(m[i, i] % 2 == 0 for i in range(m.rows))
