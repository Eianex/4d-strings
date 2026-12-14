"""The swapping order-six class of N(A8^3) as a 6A-type + Z6-II heterotic model.

Author: astra (2026-12-11). Note: notes/niemeier-a8.md (section "El modelo pegado").

notes/niemeier-a8.md showed that among the six Aut(N)-classes with frame shape 1^2 2^2 3^2 6^2 on
N(A8^3) only the one that fixes component 0 (return permutation 1^3 3^2) and swaps components 1
and 2 (return permutation 1^3 3^2) lifts with order six. This module builds that element in
simple-root coordinates, finds the planes F in the rank-8 fixed lattice with N ∩ F = A2(2), and
glues L = N ∩ F^perp to the Z6-II right lattice (A2 + D4)(-1) exactly as strings4d.niemeier_a2
does for N(A2^12).

Coordinates: 24 = 3 components x 8 simple-root coefficients; LEFT_FORM = diag(Cartan(A8))^3.
"""

from __future__ import annotations

from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
from strings4d.leech_plane import GluedModel, _primitive, find_anti_isometry, right_lattice
from strings4d.niemeier_a8 import GLUE_GENERATORS, frame_actions

SIMPLE = sp.eye(9)[:8, :] - sp.eye(9)[1:, :]           # rows e_i - e_(i+1)
CARTAN = SIMPLE * SIMPLE.T
LEFT_FORM = sp.diag(CARTAN, CARTAN, CARTAN)
ORTHO = sp.diag(SIMPLE, SIMPLE, SIMPLE)                 # 24 x 27: root coords -> R^27
# Root coordinates of the fundamental weight omega_a of A8: inverse Cartan row a-1.
_CINV = CARTAN.inv()


def swap_action():
    """The FrameAction of the swapping class (cycles of lengths 1 and 2)."""
    return next(a for a in frame_actions() if len(a.cycles) == 2)


@cache
def element_matrix(act=None) -> sp.Matrix:
    """24 x 24 matrix M (x -> x M on rows in root coordinates) of a FrameAction (default: the
    swapping element)."""
    act = act or swap_action()
    p = sp.eye(27)[list(act.coordinate_permutation()), :] * act.sign
    dual = ORTHO.T * (ORTHO * ORTHO.T).inv()
    m = ORTHO * p * dual
    assert all(x.is_integer for x in m)
    return m


@cache
def niemeier_a8_basis() -> sp.Matrix:
    """24 x 24 basis (rows, root coordinates) of N(A8^3): A8^3 plus the glue (1,1,4),(1,4,1),
    (4,1,1) with class a of a component represented by the fundamental weight omega_a."""
    gens = [list(sp.eye(24).row(i)) for i in range(24)]
    for word in GLUE_GENERATORS:
        v: list = []
        for a in word:
            v += list(_CINV.row(a - 1))
        gens.append(v)
    h, _, r = _int_row_reduce(np.array([[int(9 * x) for x in row] for row in gens],
                                       dtype=object))
    assert r == 24
    return sp.Matrix([[sp.Rational(int(x), 9) for x in row] for row in h[:r]])


@cache
def fixed_lattice_a8(act=None) -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows in root coordinates, Gram) of N^g, LLL-reduced (rank 8)."""
    b = niemeier_a8_basis()
    gram = b * LEFT_FORM * b.T
    coef = b * element_matrix(act) * LEFT_FORM * b.T * gram.inv()
    mm = np.array([[int(x) for x in row] for row in (coef - sp.eye(24)).tolist()], dtype=object)
    _, u, r = _int_row_reduce(mm)
    f8 = sp.Matrix(u[r:]) * b
    g8 = f8 * LEFT_FORM * f8.T
    t, _ = lll_gram([[Fraction(int(x)) for x in row] for row in g8.tolist()])
    f8 = sp.Matrix(t) * f8
    return f8, f8 * LEFT_FORM * f8.T


def to_orthonormal(v: sp.Matrix) -> sp.Matrix:
    """Row in root coordinates -> row in R^27."""
    return v * ORTHO


def a2_2_planes_a8(act=None) -> list[tuple[sp.Matrix, sp.Matrix]]:
    """Primitive planes F of N^g spanned by norm-4 vectors u, w with u.w = -2 (Gram A2(2)),
    one (u, w) pair per unordered pair of vectors; rows in root coordinates."""
    f8, g8 = fixed_lattice_a8(act)
    gq = [[Fraction(int(x)) for x in row] for row in g8.tolist()]
    vs = [tuple(v) for v in short_vectors(gq, 4.5)]
    n4 = [v for v in vs if any(v) and (sp.Matrix([v]) * g8 * sp.Matrix(v))[0] == 4]
    out = []
    for i, a in enumerate(n4):
        for b in n4[i + 1:]:
            if (sp.Matrix([a]) * g8 * sp.Matrix(b))[0] == -2 and _primitive(a, b):
                out.append((sp.Matrix([a]) * f8, sp.Matrix([b]) * f8))
    return out


def roots_orthogonal(ku: sp.Matrix, kw: sp.Matrix) -> list[tuple[int, ...]]:
    """Roots e_i - e_j of A8^3 (as R^27 index pairs, i < j in one block) orthogonal to F."""
    u, w = to_orthonormal(ku), to_orthonormal(kw)
    out = []
    for blk in range(3):
        for i in range(9 * blk, 9 * blk + 9):
            for j in range(i + 1, 9 * blk + 9):
                if u[i] == u[j] and w[i] == w[j]:
                    out.append((i, j))
    return out


class GluedModelA8(GluedModel):
    """GluedModel with N(A8^3), left form LEFT_FORM and g = element_matrix() + theta."""

    def __init__(self, ku: sp.Matrix, kw: sp.Matrix, act=None):
        self.act = act
        self.ku, self.kw = ku, kw
        kb = sp.Matrix.vstack(ku, kw)
        self.gk = kb * LEFT_FORM * kb.T
        self.gn, self.theta = right_lattice()
        self.chi = find_anti_isometry(self.gk, self.gn)
        assert self.chi is not None
        gki = self.gk.inv()
        basis = niemeier_a8_basis()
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
        return sp.diag(element_matrix(self.act) ** k, self.theta ** k)
