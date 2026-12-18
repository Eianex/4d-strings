"""Front B-35: why Z6-I with D_1 = 3 never nets its three fixed points (a general argument).

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-35.md (R1760-). Issue #606.
Continues front_b29 (R1490-R1494), front_b22 (R1440-R1445) and front_b25.

Setting (R1441): Z6-I needs the spacetime plane K = N ∩ F = A2 and the right lattice E6 with the
twist of class C3C6C6. N is any rank-24 even unimodular lattice, w any isometry with the 6A
frame shape (characteristic polynomial Phi1^8 Phi2^4 Phi3^4 Phi6^2). The lattices that decide
the chirality are all eigenlattices of w in N:

    S = N^w (rank 8),  T = N^{w^2} (rank 12),  J = N ∩ ker(w + 1) (rank 4),
    U = N ∩ ker(w^3 + 1) (rank 8),

and the charge lattices I = S ∩ F^perp (sector 1/6) and I_2 = T ∩ F^perp (sector theta^2). The
1/6-sector family charges are the q in I* + h with q^2 = 1/3; the theta^2-sector momenta with
I-charge -q are -q + y, y in J* with y^2 = 1/3 and a 2-adic class fixed by q (front-b-35, §2).
The helpers below check, on explicit lattices, the lemmas of the general proof:

* ``two_torsion_integral``: H1 (g^3 even) makes every 2-torsion class of S* have integral norm;
* ``even_quaternary_forms``: the even rank-4 lattices of determinant 9 are all A2 + A2, so
  J = A2(2) + A2(2) when D_1 = 3;
* ``norm_third_by_two_class``: in J* the classes of discriminant value 1/2 carry exactly one pair
  +-y of norm 1/3, the others none;
* ``epsilon``: the 3-adic sign of a discriminant form (oddity formula bookkeeping);
* ``two_shift_obstructed``: no level-matched shift has a 2-part (I has an anisotropic 2-adic
  unimodular part).

Conventions: as niemeier_glue (root coordinates, row vectors, x -> x w).
"""

from __future__ import annotations

import itertools
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
from strings4d.niemeier_glue import niemeier

# characteristic polynomials (coefficients, lowest degree first) whose kernels give the lattices
POLYS = {"S": (-1, 1), "T": (-1, 0, 1), "J": (1, 1), "U": (1, 0, 0, 1)}


def _poly_of(a: sp.Matrix, coeffs) -> sp.Matrix:
    out = sp.zeros(a.rows, a.cols)
    p = sp.eye(a.rows)
    for c in coeffs:
        out += c * p
        p = p * a
    return out


def eigen_lattice(name: str, w: sp.Matrix, which: str) -> np.ndarray:
    """LLL-reduced integer Gram of N ∩ ker(P(w)) for P = POLYS[which] (S, T, J or U)."""
    basis, form = niemeier(name)
    gram = basis * form * basis.T
    act = basis * w * form * basis.T * gram.inv()          # rows: images of the N-basis
    assert all(x.is_integer for x in act), "w does not preserve N"
    pm = _poly_of(act, POLYS[which])
    _, u, r = _int_row_reduce(np.array([[int(x) for x in row] for row in pm.tolist()],
                                        dtype=object))
    f = np.array(u[r:], dtype=object)
    g = f @ np.array([[int(x) for x in row] for row in gram.tolist()], dtype=object) @ f.T
    t, gt = lll_gram([[Fraction(int(x)) for x in row] for row in g])
    return np.array([[int(x) for x in row] for row in gt], dtype=object)


def _as_int(g) -> np.ndarray:
    return np.array([[int(x) for x in row] for row in (g.tolist() if hasattr(g, "tolist")
                                                       else g)], dtype=object)


def det(g) -> int:
    return int(sp.Matrix(_as_int(g).tolist()).det())


# ---------------------------------------------------------------- 2-adic lemmas

def _cube(n: int, m: int):
    return itertools.product(range(m), repeat=n)


def two_torsion_integral(g) -> bool:
    """Every x in L* with 2x in L has x^2 in Z (x = i/2 with G i = 0 mod 2, i^2 = 0 mod 4).
    Equivalently the 2-part of disc(L) only takes the values 0, 1/2 (it has 'even type')."""
    g = _as_int(g)
    n = len(g)
    for i in _cube(n, 2):
        v = np.array(i, dtype=object)
        if all(x % 2 == 0 for x in g @ v) and (v @ g @ v) % 4:
            return False
    return True


def two_shift_obstructed(g) -> bool:
    """No i in I with i/2 not in I* and i^2 = 0 mod 4. Since 3h = i/2 for a shift h in I/6, and
    3h^2 in Z forces i^2 = 0 mod 4, this says: no level-matched shift h has a 2-part mod I*."""
    g = _as_int(g)
    n = len(g)
    for i in _cube(n, 2):
        v = np.array(i, dtype=object)
        if any(x % 2 for x in g @ v) and (v @ g @ v) % 4 == 0:
            return False
    return True


def even_quaternary_forms(d: int) -> list[np.ndarray]:
    """Even positive definite 4x4 Gram matrices of determinant d in Minkowski-reduced shape:
    a11 <= a22 <= a33 <= a44, |2 a_ij| <= a_ii (i < j), and a11 a22 a33 a44 <= 4 d (Minkowski's
    constant for rank 4; here the search uses the generous bound 8 d)."""
    out = []
    diags = [dg for dg in itertools.product(range(2, 8 * d + 1, 2), repeat=4)
             if list(dg) == sorted(dg) and np.prod(dg) <= 8 * d]
    for dg in diags:
        ranges = [range(-(dg[i] // 2), dg[i] // 2 + 1) for i in range(4) for _ in range(i + 1, 4)]
        for off in itertools.product(*ranges):
            m = np.diag(np.array(dg, dtype=object))
            k = 0
            for i in range(4):
                for j in range(i + 1, 4):
                    m[i, j] = m[j, i] = off[k]
                    k += 1
            mm = sp.Matrix(m.tolist())
            if mm.det() == d and all(mm[:r, :r].det() > 0 for r in range(1, 5)):
                out.append(m)
    return out


def count_norm(g, norm) -> int:
    """Number of vectors of the given norm (exact) in the lattice with Gram g."""
    gq = [[Fraction(x) if not isinstance(x, Fraction) else x for x in row]
          for row in (g.tolist() if hasattr(g, "tolist") else g)]
    t, gr = lll_gram(gq)
    gm = sp.Matrix([[sp.Rational(str(x)) for x in row] for row in gr])
    n = 0
    for v in short_vectors(gr, float(norm) + 1e-6):
        vv = sp.Matrix([v])
        if (vv * gm * vv.T)[0] == norm:
            n += 1
    return n


def norm_third_by_two_class(g) -> dict[tuple, tuple[Fraction, int]]:
    """For an even lattice J with Gram g: {2-torsion class of J*/J (as fractional J-coordinates
    of x = i/2): (discriminant value x^2/2 mod 1, number of y in J* with y^2 = 1/3 whose 2-class
    is that class)}. The 2-class of y is the class of 3y (which kills the 3-part)."""
    gm = sp.Matrix(_as_int(g).tolist())
    gi = gm.inv()
    n = gm.rows
    table: dict[tuple, list] = {}
    for i in _cube(n, 2):
        v = sp.Matrix([i])
        if all(x % 2 == 0 for x in v * gm):
            key = tuple(sp.Rational(x, 2) % 1 for x in i)
            table[key] = [sp.Rational((v * gm * v.T)[0], 8) % 1, 0]
    # J* in dual coordinates: y = c . (dual basis), Gram gi
    gq = [[Fraction(str(x)) for x in row] for row in gi.tolist()]
    t, gr = lll_gram(gq)
    tm = sp.Matrix([[int(x) for x in row] for row in t])
    grm = sp.Matrix([[sp.Rational(str(x)) for x in row] for row in gr])
    for c in short_vectors(gr, 1 / 3 + 1e-6):
        cv = sp.Matrix([c])
        if (cv * grm * cv.T)[0] != sp.Rational(1, 3):
            continue
        dual = cv * tm                                   # coordinates in the dual basis
        jc = 3 * dual * gi                                # 3y in J-basis coordinates
        key = tuple(x % 1 for x in jc)
        assert all(2 * x % 1 == 0 for x in key)
        table[key][1] += 1
    return {k: (Fraction(int(v[0].p), int(v[0].q)), v[1]) for k, v in table.items()}


# ---------------------------------------------------------------- 3-adic sign

def _nullspace_mod(g: np.ndarray, p: int) -> list[list[int]]:
    """Basis of {v mod p : g v = 0 mod p} (row reduction over F_p)."""
    m = [[int(x) % p for x in row] for row in g.tolist()]
    n = len(m[0])
    piv, r = [], 0
    for c in range(n):
        k = next((i for i in range(r, len(m)) if m[i][c]), None)
        if k is None:
            continue
        m[r], m[k] = m[k], m[r]
        inv = pow(m[r][c], -1, p)
        m[r] = [(x * inv) % p for x in m[r]]
        for i in range(len(m)):
            if i != r and m[i][c]:
                f = m[i][c]
                m[i] = [(a - f * b) % p for a, b in zip(m[i], m[r], strict=True)]
        piv.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv]
    basis = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-m[i][fc]) % p
        basis.append(v)
    return basis


def epsilon(g, p: int = 3) -> tuple[int, int]:
    """(a, eps) for a lattice whose p-part of disc is elementary: a = its rank and eps the
    Legendre symbol of det B, B(x, x') = p (x.x') on the p-torsion classes x = i/p (i in L with
    G i = 0 mod p). Conventions: A2 has eps = -1, A2(2) has eps = +1, the hyperbolic plane over
    F_3 has eps = -1. eps is multiplicative under orthogonal sums and under passing to G^perp/G."""
    gi = _as_int(g)
    ns = _nullspace_mod(gi, p)
    if not ns:
        return 0, 1
    w = np.array(ns, dtype=object)
    b = (w @ gi @ w.T)
    assert all(x % p == 0 for x in b.flatten())
    bm = sp.Matrix((b // p).tolist())
    dd = int(bm.det()) % p
    assert dd != 0, "p-part not elementary or degenerate"
    return len(ns), int(sp.legendre_symbol(dd, p))


def three_excess(rank: int, a: int, eps: int) -> int:
    """3-excess (mod 8) of a lattice with a 3-elementary discriminant (Z/3)^a and sign eps:
    a (3 - 1) + 4 [eps = -1] (Conway-Sloane, SPLAG ch. 15, §7.7)."""
    return (2 * a + (4 if eps == -1 else 0)) % 8


__all__ = ["POLYS", "count_norm", "det", "eigen_lattice", "epsilon", "even_quaternary_forms",
           "norm_third_by_two_class", "three_excess", "two_shift_obstructed",
           "two_torsion_integral"]
