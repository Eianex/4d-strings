"""The 6A + Z6-II construction on the Niemeier lattice N(E6^4): SU(3)'s that the twist acts in.

Author: opus-5.5-high (2026-12-09). Note: notes/niemeier-e6-z6ii.md.

N(E6^4) = E6^4 glued by the tetracode ([4, 2, 3] over F3; class c of a component = c * omega1).
Weyl group elements act trivially on E6*/E6, so any (w0, w1, w2, w3) in W(E6)^4 preserves N.
Choosing the classes so that prod_i charpoly(w_i) = prod_{d=1,2,3,6} (x^d - 1)^2 gives the frame
shape 1^2 2^2 3^2 6^2 of 6A, and the element replaces 6A in the asymmetric Z6-II construction of
strings4d.leech_plane. Unlike N(A2^12), the twist now acts *inside* E6 components: the unbroken
gauge group of a component is the centraliser of w_i in E6 (e.g. SU(3) x SU(3) for an A2
Coxeter element, two of the three trinification factors of E6 > SU(3)^3), and twisted sectors can
carry its charges through the twisted directions (lean/FourDStrings/LevelSelection.lean: level-1
triplets only in the 1/3 and 1/2 sectors).

Coordinates: 24 = 4 components x (coefficients on the simple roots, Bourbaki order
1-3-4-5-6 chain, 2 attached to 4); left form LEFT_FORM = diag(E6 Cartan)^4; x -> x M on rows.
"""

from __future__ import annotations

from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
from strings4d.leech_plane import GluedModel, _primitive, find_anti_isometry, right_lattice

E6_CARTAN = sp.Matrix([
    [2, 0, -1, 0, 0, 0], [0, 2, 0, -1, 0, 0], [-1, 0, 2, -1, 0, 0],
    [0, -1, -1, 2, -1, 0], [0, 0, 0, -1, 2, -1], [0, 0, 0, 0, -1, 2]])
LEFT_FORM = sp.diag(*([E6_CARTAN] * 4))
OMEGA1 = E6_CARTAN.inv()[0, :]            # fundamental weight of the 27, root coordinates
TETRACODE = [[1, 0, 1, 1], [0, 1, 1, 2]]


def simple_reflection(i: int) -> sp.Matrix:
    """s_i on root coordinates, row-vector convention."""
    s = sp.eye(6)
    for j in range(6):
        s[j, i] -= E6_CARTAN[j, i]
    return s


def weyl_word(word) -> sp.Matrix:
    m = sp.eye(6)
    for i in word:
        m = m * simple_reflection(i)
    return m


HIGHEST_ROOT = sp.Matrix([[1, 2, 2, 3, 2, 1]])


def highest_root_reflection() -> sp.Matrix:
    return sp.eye(6) - E6_CARTAN * HIGHEST_ROOT.T * HIGHEST_ROOT


# Weyl elements by class name: (word in simple reflections, 0-based Bourbaki labels; whether to
# multiply by the highest-root reflection) and the cyclotomic profile of the charpoly {n: mult}.
#   A2    Coxeter element of {a1, a3}; centraliser roots A2 x A2 (two trinification SU(3)'s)
#   D4    Coxeter element of {a3, a4, a5, a2}; fixed lattice E6 ∩ D4^perp = A2(2)
#   A5xA1 Coxeter of {a1, a3, a4, a5, a6} times s_theta; no fixed vector
#   3A2   Coxeter of {a1, a3}, {a5, a6}, {a2, -theta}; no fixed vector
#   4A1   -1 on a D4 (product of four orthogonal reflections); fixed lattice E6 ∩ D4^perp = A2(2)
#   C3C6C6  charpoly Phi3 Phi6^2, no fixed vector (words found by length descent from a class
#           representative; opus-5.5-high 2026-12-10)
WEYL_CLASSES = {
    "1": ((), False, {1: 6}),
    "A2": ((0, 2), False, {1: 4, 3: 1}),
    "D4": ((2, 3, 4, 1), False, {1: 2, 2: 2, 6: 1}),
    "A5xA1": ((0, 2, 3, 4, 5), True, {2: 2, 3: 1, 6: 1}),
    "3A2": ((0, 2, 4, 5, 1), True, {3: 3}),
    "4A1": ((0, 1, 2, 4, 3, 1, 2, 3, 4, 5, 4, 3, 1, 2, 0, 3, 4, 5), False, {1: 2, 2: 4}),
    "C3C6C6": ((0, 1, 2, 0, 3, 1, 2, 3, 4, 3, 5, 4), False, {3: 1, 6: 2}),
}
# Elements of W(E6)^4 with frame shape 1^2 2^2 3^2 6^2 (one class per component).
ELEMENTS = {
    "I": ("A2", "A2", "A5xA1", "A5xA1"),
    "IV": ("D4", "1", "A5xA1", "3A2"),
    "V": ("4A1", "1", "C3C6C6", "3A2"),
}


def weyl_class(name: str) -> sp.Matrix:
    word, theta, _ = WEYL_CLASSES[name]
    m = weyl_word(word)
    return m * highest_root_reflection() if theta else m


def element(name: str) -> sp.Matrix:
    return element_from_blocks([weyl_class(c) for c in ELEMENTS[name]])


def a2_2_plane_in_component(g: sp.Matrix, comp: int) -> tuple[sp.Matrix, sp.Matrix]:
    """An A2(2) basis (ku, kw) of the g-fixed lattice of one component, when that lattice is
    A2(2) (e.g. the D4 class: E6 ∩ D4^perp). Raises if there is none."""
    from sympy.matrices.normalforms import smith_normal_decomp
    w = g[6 * comp:6 * comp + 6, 6 * comp:6 * comp + 6]
    ns = (w - sp.eye(6)).T.nullspace()
    b = sp.Matrix.hstack(*ns).T
    b = b * sp.ilcm(*[x.q for x in b])
    _, _, v = smith_normal_decomp(b, domain=sp.ZZ)
    sat = v.inv()[:b.rows, :]
    vecs = [sp.Matrix([[i, j]]) * sat
            for i in range(-3, 4) for j in range(-3, 4) if (i, j) != (0, 0)]
    n4 = [x for x in vecs if (x * E6_CARTAN * x.T)[0] == 4]
    for i, x in enumerate(n4):
        for y in n4[i + 1:]:
            if (x * E6_CARTAN * y.T)[0] == -2:
                ku, kw = sp.zeros(1, 24), sp.zeros(1, 24)
                ku[0, 6 * comp:6 * comp + 6], kw[0, 6 * comp:6 * comp + 6] = x, y
                return ku, kw
    raise ValueError("no A2(2) plane in this component")


def massless_untwisted_roots(m) -> list[tuple[tuple, int]]:
    """(alpha, orbit length d) for every root of N(E6^4) orthogonal to F (untwisted massless
    left vectors), the input of z6ii_anomaly.untwisted_net."""
    out = []
    g = m.element
    for c in range(4):
        for r in roots_e6():
            v = sp.zeros(1, 24)
            v[0, 6 * c:6 * c + 6] = sp.Matrix([r])
            if (m.ku * LEFT_FORM * v.T)[0] != 0 or (m.kw * LEFT_FORM * v.T)[0] != 0:
                continue
            d, x = 1, v * g
            while x != v:
                x, d = x * g, d + 1
            out.append((tuple(v), d))
    return out


def even_orbit_signs_trivial(m) -> bool:
    """Standard lift on root orbits: alpha . g^(d/2) alpha even for every orbit of even length d
    (otherwise the untwisted phases need an extra sign)."""
    g = m.element
    def pairing(a, d):
        v = sp.Matrix([list(a)])
        return (v * g ** (d // 2) * LEFT_FORM * v.T)[0]

    return all(pairing(a, d) % 2 == 0 for a, d in massless_untwisted_roots(m) if d % 2 == 0)


@cache
def niemeier_e6_basis() -> sp.Matrix:
    """24 x 24 basis (rows, root coordinates) of N(E6^4)."""
    gens = [list(sp.eye(24).row(i)) for i in range(24)]
    for row in TETRACODE:
        v: list = []
        for c in row:
            v += list(c * OMEGA1)
        gens.append(v)
    h, _, r = _int_row_reduce(np.array([[int(3 * x) for x in row] for row in gens], dtype=object))
    assert r == 24
    return sp.Matrix([[sp.Rational(int(x), 3) for x in row] for row in h[:r]])


def element_from_blocks(blocks) -> sp.Matrix:
    """Block-diagonal element (w0, w1, w2, w3) of W(E6)^4 (no permutation of components)."""
    return sp.diag(*blocks)


def cyclotomic_profile(m: sp.Matrix) -> dict[int, int]:
    x = sp.symbols("x")
    cp = sp.Poly(m.charpoly(x).as_expr(), x)
    out = {}
    for n in (1, 2, 3, 4, 5, 6, 8, 9, 10, 12):
        c = sp.Poly(sp.cyclotomic_poly(n, x), x)
        e = 0
        while True:
            q, r = sp.div(cp, c)
            if not r.is_zero:
                break
            cp, e = q, e + 1
        if e:
            out[n] = e
    return out


def fixed_lattice(g: sp.Matrix) -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows, Gram) of N^g, LLL-reduced."""
    b = niemeier_e6_basis()
    gram = b * LEFT_FORM * b.T
    coef = b * g * LEFT_FORM * b.T * gram.inv()
    assert all(x.is_integer for x in coef), "g does not preserve N(E6^4)"
    mm = np.array([[int(x) for x in row] for row in (coef - sp.eye(24)).tolist()], dtype=object)
    _, u, r = _int_row_reduce(mm)
    f = sp.Matrix(u[r:]) * b
    gf = f * LEFT_FORM * f.T
    t, _ = lll_gram([[Fraction(int(x)) for x in row] for row in gf.tolist()])
    f = sp.Matrix(t) * f
    return f, f * LEFT_FORM * f.T


def a2_2_planes(g: sp.Matrix) -> list[tuple[sp.Matrix, sp.Matrix]]:
    """Planes F in N^g with N ∩ F ⊇ an A2(2) basis (two norm-4 vectors, inner product ±2)."""
    f, gf = fixed_lattice(g)
    gq = [[Fraction(int(x)) for x in row] for row in gf.tolist()]
    vs = [tuple(v) for v in short_vectors(gq, 4.5)]
    n4 = [v for v in vs if any(v) and (sp.Matrix([v]) * gf * sp.Matrix(v))[0] == 4]
    out = []
    for i, a in enumerate(n4):
        for b in n4[i + 1:]:
            if abs((sp.Matrix([a]) * gf * sp.Matrix(b))[0]) == 2 and _primitive(a, b):
                out.append((sp.Matrix([a]) * f, sp.Matrix([b]) * f))
    return out


def roots_e6() -> list[tuple[int, ...]]:
    """The 72 roots of E6 in root coordinates."""
    gq = [[Fraction(int(x)) for x in row] for row in E6_CARTAN.tolist()]
    return [tuple(int(t) for t in v) for v in short_vectors(gq, 2.5)
            if any(v) and (sp.Matrix([v]) * E6_CARTAN * sp.Matrix(v))[0] == 2]


class GluedModelE6(GluedModel):
    """GluedModel with N(E6^4), left form LEFT_FORM and g = element (24 x 24) + theta."""

    def __init__(self, ku: sp.Matrix, kw: sp.Matrix, element: sp.Matrix):
        self.element = element
        self.ku, self.kw = ku, kw
        kb = sp.Matrix.vstack(ku, kw)
        self.gk = kb * LEFT_FORM * kb.T
        self.gn, self.theta = right_lattice()
        self.chi = find_anti_isometry(self.gk, self.gn)
        assert self.chi is not None
        gki = self.gk.inv()
        basis = niemeier_e6_basis()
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
        return sp.diag(self.element ** k, self.theta ** k)

    def g_cubed_even(self) -> bool:
        m = self.coords * self.action(3) * self.form * self.coords.T
        return all(m[i, i] % 2 == 0 for i in range(m.rows))
