"""Choosing a different spacetime plane inside the 6A fixed space of the Leech lattice.

Author: opus-5.5-high (2026-12-07). Note: notes/leech-spacetime-plane.md.

notes/leech-spacetime-test.md showed that if the two *fixed strands* of 6A are spacetime, the
plane lattice is <4> + <4> and no N = 1 right-moving twist of order dividing 6 can be glued on.
Any rational 2-plane F inside the 8-dimensional fixed space of 6A can serve as spacetime. This
module:

- lists the even binary forms with minimum >= 4 (Leech has no roots) whose discriminant group
  has exponent dividing P(1), P the minimal polynomial of a fixed-point-free N = 1 twist;
- finds planes F in Lambda^g with Lambda ∩ F = A2(2) (Gram [[4,2],[2,4]]), the form Z6-II needs;
- builds the even self-dual lattice Gamma of signature (22, 6) obtained by gluing
  L = Lambda ∩ F^perp to M = (A2 + D4)(-1), with g = 6A on L and theta = a Z6-II Weyl element on M;
- checks: Gamma even and unimodular, g + theta preserves it, the lift has order 6 (no doubling),
  spin quantisation in the g-twisted sector, and the Narain-Sarmadi-Vafa degeneracies.

Exact arithmetic throughout (sympy Rationals). Leech coordinates are the scaled ones of
strings4d.leech (norm = x.x / 8).
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d.leech import (
    ELEMENT_6A,
    _int_row_reduce,
    _perm_matrix,
    fixed_sublattice,
    gram,
    leech_basis,
    lll_gram,
    power,
    short_vectors,
)

# Minimal polynomials of the fixed-point-free 4D N = 1 twists, evaluated at 1 (Phi_d(1) = p if
# d = p^k, else 1). A twist acting trivially on A_M kills A_M with P(1).
N1_TWISTS = {
    "Z3 (1,1,-2)/3": 3,          # Phi3
    "Z4 (1,1,-2)/4": 4,          # Phi4 Phi2
    "Z6-I (1,1,-2)/6": 3,        # Phi6 Phi3
    "Z6-II (1,2,-3)/6": 6,       # Phi6 Phi3 Phi2
    "Z7 (1,2,-3)/7": 7,          # Phi7
    "Z8-I (1,2,-3)/8": 4,        # Phi8 Phi4
    "Z8-II (1,3,-4)/8": 4,       # Phi8 Phi2
    "Z12-I (1,4,-5)/12": 3,      # Phi12 Phi3
    "Z12-II (1,5,-6)/12": 2,     # Phi12 Phi2
}


def _zz_smith(m) -> list[int]:
    s = smith_normal_form(sp.Matrix(m), domain=sp.ZZ)
    return [abs(int(s[i, i])) for i in range(min(s.shape))]


def binary_forms_with_exponent(e: int, min_norm: int = 4) -> list[tuple[int, int, int]]:
    """Reduced even binary forms (2a, b, 2c), 0 <= b <= 2a... written as Gram [[2a, b], [b, 2c]],
    with 2a >= min_norm, |b| <= a <= c, whose discriminant group has exponent dividing e.
    Rank 2 and exponent e force det <= e^2, which bounds the search."""
    out = []
    for a in range(min_norm // 2, e * e + 1):
        for c in range(a, e * e + 1):
            for b in range(0, a + 1):
                d = 4 * a * c - b * b
                if d > e * e:
                    continue
                if all(e % x == 0 for x in _zz_smith([[2 * a, b], [b, 2 * c]])):
                    out.append((2 * a, b, 2 * c))
    return out


# ------------------------------------------------------------------ the 6A fixed lattice

@cache
def fixed_lattice():
    """(basis rows in scaled Leech coordinates, Gram) of Lambda^g, LLL-reduced."""
    return fixed_lattice_of(leech_basis())


def fixed_lattice_of(basis):
    """(basis rows, Gram) of the 6A-fixed sublattice of the lattice with the given 24 x 24 basis
    (scaled coordinates, norm x.x/8), LLL-reduced."""
    f1 = fixed_sublattice(basis, ELEMENT_6A)
    t, _ = lll_gram(gram(f1).tolist())
    b = np.array(t, dtype=object).dot(f1)
    return b, sp.Matrix(gram(b).tolist())


def _primitive(u, w) -> bool:
    return _zz_smith([list(u), list(w)]) == [1, 1]


def _perp_det(g8, u, w):
    """det of the sublattice of Lambda^g orthogonal to span(u, w) (u, w in Lambda^g coords)."""
    a = sp.Matrix([list(g8 * sp.Matrix(u)), list(g8 * sp.Matrix(w))])
    ns = [v * sp.ilcm(*[x.q for x in v]) for v in a.nullspace()]
    b = sp.Matrix.hstack(*ns).T
    inv = _zz_smith(b)
    return (b * g8 * b.T).det() / sp.prod(inv) ** 2


def a2_2_planes():
    """All ordered-up-to-swap pairs (u, w) of norm-4 vectors of Lambda^g with |u.w| = 2 spanning a
    primitive plane; returns {det(Lambda^g ∩ F^perp): [pairs]} (pairs in Lambda^g coordinates)."""
    _, g8 = fixed_lattice()
    gq = [[Fraction(int(x)) for x in row] for row in g8.tolist()]
    vs = [tuple(v) for v in short_vectors(gq, 4.5)]
    vs = [v for v in vs if any(v) and (sp.Matrix([v]) * g8 * sp.Matrix(v))[0] == 4]
    out: dict = {}
    for i, u in enumerate(vs):
        for w in vs[i + 1:]:
            if abs((sp.Matrix([u]) * g8 * sp.Matrix(w))[0]) == 2 and _primitive(u, w):
                out.setdefault(_perp_det(g8, u, w), []).append((u, w))
    return out


# ------------------------------------------------------------------ right-moving lattice N

A2_GRAM = sp.Matrix([[2, -1], [-1, 2]])
# D4 basis in orthonormal R^4: e1-e2, e2-e3, e3-e4, e3+e4
D4_BASIS = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])


def right_lattice():
    """N = A2 + D4 (positive definite; M = N(-1)) and theta in N coordinates (rows = images).

    theta = Coxeter element s1 s2 of A2 (char. poly Phi3) + the signed permutation
    x1 -> x2 -> x3 -> -x1, x4 -> -x4 of W(D4) (char. poly (x^3 + 1)(x + 1) = Phi6 Phi2^2).
    Both are Weyl group elements, so theta acts trivially on N*/N."""
    gn = sp.diag(A2_GRAM, D4_BASIS * D4_BASIS.T)
    cox = sp.Matrix([[0, 1], [-1, -1]])  # alpha1 -> alpha2, alpha2 -> -alpha1 - alpha2
    r4 = sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])  # rows = images
    t4 = D4_BASIS * r4 * D4_BASIS.inv()
    assert all(x.is_integer for x in t4)
    return gn, sp.diag(cox, t4)


# ------------------------------------------------------------------ discriminant forms

def _disc_elements(gm):
    """Representatives (rational coefficient rows in the lattice basis) of the discriminant group,
    as a dict {key mod 1: (vector, q mod 2)}."""
    gi = gm.inv()
    n = gm.rows
    d = abs(gm.det())
    seen: dict = {}
    for co in itertools.product(range(int(d)), repeat=n):
        v = sp.Matrix([co]) * gi
        key = tuple(x % 1 for x in v)
        if key not in seen:
            seen[key] = (sp.Matrix([key]), (v * gm * v.T)[0, 0] % 2)
        if len(seen) == d:
            break
    return seen


def find_anti_isometry(gk, gn):
    """A group isomorphism chi: K*/K -> N*/N with q_N(chi x) = -q_K(x) (mod 2), as the images of the
    dual basis vectors of K (rational rows in N coordinates)."""
    ek = _disc_elements(gk)
    en = _disc_elements(gn)
    gki = gk.inv()
    gens = [gki.row(i) for i in range(gk.rows)]
    cand = [v for v, _ in en.values()]
    for imgs in itertools.product(cand, repeat=len(gens)):
        # well defined: K maps to N (rows of gk are the coefficients of K in the dual basis)
        if not all(all(x.is_integer for x in sum((gk[r, i] * imgs[i] for i in range(len(gens))),
                                                   sp.zeros(1, gn.rows)) * gn)
                   for r in range(gk.rows)):
            continue
        ok, images = True, set()
        for v, q in ek.values():
            c = v * gk  # integer coefficients in the dual basis
            y = sum((c[i] * imgs[i] for i in range(len(gens))), sp.zeros(1, gn.rows))
            yk = tuple(x % 1 for x in y * 1)
            images.add(yk)
            if ((y * gn * y.T)[0, 0] + q) % 2 != 0:
                ok = False
                break
        if ok and len(images) == len(ek):
            return imgs
    return None


# ------------------------------------------------------------------ the glued lattice Gamma

class GluedModel:
    """Gamma = {(pi_{F^perp} lam, n) : lam in Lambda, n in N*, n = chi(pi_K lam) mod N}, with
    left norm x.x/8 and right norm -n.n. Basis vectors are rows of `coords` = (x (24), n (6))."""

    def __init__(self, u, w, basis=None):
        """u, w: the plane F in the coordinates of fixed_lattice_of(basis); basis: the 24 x 24
        basis of the even unimodular lattice (default: Leech)."""
        if basis is None:
            basis = leech_basis()
            b8, _ = fixed_lattice()
        else:
            b8, _ = fixed_lattice_of(basis)
        self.ku = sp.Matrix([list(sp.Matrix([u]) * sp.Matrix(b8.tolist()))])
        self.kw = sp.Matrix([list(sp.Matrix([w]) * sp.Matrix(b8.tolist()))])
        kb = sp.Matrix.vstack(self.ku, self.kw)                       # 2 x 24
        self.gk = (kb * kb.T) / 8
        self.gn, self.theta = right_lattice()
        self.chi = find_anti_isometry(self.gk, self.gn)
        assert self.chi is not None
        leech = sp.Matrix(basis.tolist())
        gki = self.gk.inv()
        gens = []
        for i in range(24):
            lam = leech.row(i)
            c = (lam * kb.T / 8) * gki                                 # pi_K lam = c . kb
            x = lam - c * kb
            # chi on K*: the coefficient of pi_K lam on the dual basis is c * gk
            cd = c * self.gk
            y = sum((cd[j] * self.chi[j] for j in range(2)), sp.zeros(1, 6))
            gens.append(list(x) + list(y))
        for j in range(6):
            gens.append([0] * 24 + list(sp.eye(6).row(j)))
        den = sp.ilcm(*[sp.Rational(x).q for row in gens for x in row])
        gi = np.array([[int(x * den) for x in row] for row in gens], dtype=object)
        h, _, r = _int_row_reduce(gi)
        assert r == 28
        self.coords = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in h[:r]])
        self.form = sp.diag(sp.eye(24) / 8, -self.gn)
        self.gram = self.coords * self.form * self.coords.T

    # g acts on the 24 left coordinates by the permutation, theta on the N coordinates.
    def action(self, k: int = 1) -> sp.Matrix:
        p = sp.Matrix(_perm_matrix(power(ELEMENT_6A, k)).tolist())
        t = self.theta ** k
        return sp.diag(p, t)

    def action_in_basis(self, k: int = 1) -> sp.Matrix:
        """Matrix A with coords * action = A * coords; integral iff Gamma is preserved."""
        img = self.coords * self.action(k)
        return img * self.form * self.coords.T * self.gram.inv()

    def invariant_lattice(self, k: int = 1) -> sp.Matrix:
        """Gram matrix of Gamma^{g^k} (the integer left kernel of A - 1 is saturated)."""
        a = self.action_in_basis(k)
        m = np.array([[int(x) for x in row] for row in (a - sp.eye(28)).tolist()], dtype=object)
        _, u, r = _int_row_reduce(m)
        kern = sp.Matrix(u[r:])
        return kern * self.gram * kern.T

    def g_cubed_even(self) -> bool:
        """p . g^3 p is even for every p in Gamma (the lift of g has order 6, not 12). Cross terms
        are even because g^3 is a symmetric involution, so the basis suffices."""
        m = self.coords * self.action(3) * self.form * self.coords.T
        return all(m[i, i] % 2 == 0 for i in range(m.rows))

    def spin_quantised(self, k: int) -> bool:
        """(p_L^2 - p_R^2)/2 lies in Z/n, n = order of g^k, for all p in (Gamma^{g^k})*."""
        n = 6 // sp.gcd(6, k)
        gi = self.invariant_lattice(k).inv()
        return all((n * gi[i, j] / (2 if i == j else 1)).is_integer
                   for i in range(gi.rows) for j in range(gi.rows))


# Characteristic polynomial of g + theta on Gamma ⊗ R: Phi1^6 Phi2^6 Phi3^5 Phi6^3, so
# det'(1 - g^k) over the moving directions is:
DET_PRIME = {1: 2**6 * 3**5, 2: 3**8, 3: 2**12, 4: 3**8, 5: 2**6 * 3**5}


def nsv_degeneracy(model: GluedModel, k: int) -> sp.Rational:
    """D_k^2 = det'(1 - g^k) / |(Gamma^{g^k})* / Gamma^{g^k}| (Narain-Sarmadi-Vafa)."""
    return sp.Rational(DET_PRIME[k]) / abs(model.invariant_lattice(k).det())


def massless_g_sector(model: GluedModel) -> int:
    """Left-moving massless states per fixed point of the g-twisted sector with no shift: left
    vacuum -1/6, so p^2/2 + N_L = 1/6. Two oscillators of frequency 1/6 (eigenvalue e^{2 pi i/6}
    has multiplicity 2 on L) plus the vectors of (Gamma^g)* of norm 1/3."""
    gi = model.invariant_lattice(1).inv()
    den = sp.ilcm(*[sp.Rational(x).q for x in gi])
    t, _ = lll_gram([[Fraction(int(x * den)) for x in row] for row in gi.tolist()])
    tm = sp.Matrix(t)
    gd = tm * gi * tm.T
    vs = short_vectors([[Fraction(str(x)) for x in row] for row in gd.tolist()], 1 / 3)
    third = sum(1 for v in vs if (sp.Matrix([v]) * gd * sp.Matrix(v))[0] == sp.Rational(1, 3))
    return 2 + third
