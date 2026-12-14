"""Can the two strands fixed by 6A be our spacetime? Lattice tests for a heterotic completion.

Author: opus-5.5-high (2026-12-07). Note: notes/leech-spacetime-test.md.

The 6A permutation of the Leech coordinates fixes two strands. For D = 4 those two directions
must be the non-compact transverse spacetime, F. This module computes
- the lattice Lambda ∩ F and its discriminant group (Z/4 x Z/4),
- an exhaustive check on Aut(A3 + A3) (a right-moving lattice with the matching discriminant
  form) of which order-6 rotations act trivially on the discriminant group,
- an explicit right-moving lattice that does admit an order-3 rotation with a fixed plane,
- how many currents of a shifted 6A orbifold are neutral along F.
All arithmetic is exact (integers / Fractions); Gram matrices use the scaled Leech coordinates
(norm = x.x / 8).
"""

from __future__ import annotations

import itertools
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.leech import (
    ELEMENT_6A,
    _int_row_reduce,
    fixed_sublattice,
    gram,
    leech_basis,
    lll_gram,
)

FIXED_STRANDS = (2, 7)  # the two 1-cycles of ELEMENT_6A


def fixed_strands(perm=ELEMENT_6A) -> tuple[int, ...]:
    return tuple(i for i in range(24) if perm[i] == i)


def plane_lattice(strands=FIXED_STRANDS) -> np.ndarray:
    """Basis (rows, scaled coordinates) of Lambda ∩ span(e_i : i in strands)."""
    b = leech_basis()
    others = [i for i in range(24) if i not in strands]
    _, u, r = _int_row_reduce(b[:, others])
    return np.array(u[r:], dtype=object).dot(b)


def smith_invariants(g) -> list[int]:
    """Invariant factors (> 1) of an integer Gram matrix = the discriminant group."""
    m = sp.Matrix(g)
    from sympy.matrices.normalforms import smith_normal_form

    d = smith_normal_form(m, domain=sp.ZZ)
    return sorted(abs(int(d[i, i])) for i in range(min(d.shape)) if abs(int(d[i, i])) > 1)


# ---------------------------------------------------------------- right-moving lattices

def _a3a3():
    """A3 + A3 as integer 6x8 basis inside Z^8 (two sum-zero blocks)."""
    r = [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1)]
    rows = [list(v) + [0] * 4 for v in r] + [[0] * 4 + list(v) for v in r]
    return sp.Matrix(rows)


def a3a3_order6_automorphisms():
    """Every order-6 automorphism of A3 + A3 (Aut = (S4 x ±1) wr S2, 4608 elements), as
    (characteristic polynomial, acts trivially on the discriminant group)."""
    B = _a3a3()
    G = B * B.T
    Gi = G.inv()
    coord = Gi * B  # coords of a vector v (column, 8-dim) = coord * v
    dual = [Gi.row(i) * B for i in range(6)]
    x = sp.symbols("x")
    perms = list(itertools.permutations(range(4)))
    out = []
    for p1, s1, p2, s2, sw in itertools.product(perms, (1, -1), perms, (1, -1), (0, 1)):
        P = sp.zeros(8, 8)
        for i in range(4):
            P[i if not sw else 4 + i, p1[i]] = s1
            P[4 + i if not sw else i, 4 + p2[i]] = s2
        M = coord * P * B.T  # 6x6: images of basis vectors in lattice coordinates
        if any(not e.is_integer for e in M):
            continue
        if M**6 != sp.eye(6) or any(M**k == sp.eye(6) for k in (1, 2, 3)):
            continue
        triv = all(
            all(e.is_integer for e in coord * (P - sp.eye(8)) * d.T) for d in dual
        )
        out.append((sp.factor(M.charpoly(x).as_expr()), triv))
    return out


def eisenstein_n2_lattice():
    """Right-moving lattice N (positive form; M = N(-1)) of rank 6 for an order-3 rotation with
    a fixed plane: <12> + <12> + A2 + A2 glued along the diagonal Z/3 x Z/3.
    Returns (basis rows in R^6 coordinates with Gram matrix, theta matrix on the basis)."""
    # coordinates: e1, e2 (norm 12 each, written with scale), then A2 + A2 in a 4-dim
    # Eisenstein basis with Gram [[2,-1],[-1,2]] each.
    g12 = sp.diag(12, 12)
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    G0 = sp.diag(g12, a2, a2)
    # glue vectors: (e/3) + (A2 weight) — the weight w = (2a1 + a2)/3 has norm 2/3, e/3 has
    # norm 4/3; together 2 (even). Two glue vectors, one per pair.
    w = sp.Matrix([sp.Rational(2, 3), sp.Rational(1, 3)])
    glue1 = [sp.Rational(1, 3), 0] + list(w) + [0, 0]
    glue2 = [0, sp.Rational(1, 3)] + [0, 0] + list(w)
    gens = [list(r) for r in sp.eye(6).tolist()] + [glue1, glue2]
    # Hermite basis of the Z-span of gens (rational coordinates w.r.t. the sublattice basis)
    den = 3
    Mz = sp.Matrix([[int(sp.Rational(v) * den) for v in g] for g in gens])
    from sympy.matrices.normalforms import hermite_normal_form

    H = hermite_normal_form(Mz.T).T
    H = sp.Matrix([r for r in H.tolist() if any(r)])
    basis = H / den
    G = basis * G0 * basis.T
    # theta: identity on e1, e2; on each A2 the rotation a1 -> a2, a2 -> -a1-a2 (order 3,
    # a Weyl element, so trivial on the A2 discriminant group).
    rot = sp.Matrix([[0, 1], [-1, -1]])  # row i = image of basis vector i in A2 coords
    T0 = sp.diag(sp.eye(2), rot, rot)
    T = basis * T0 * basis.inv()  # theta in the glued basis (rows = images)
    return G, T


def acts_trivially_on_discriminant(G, T) -> bool:
    """T (rows = images of basis vectors, integer) acts trivially on N*/N."""
    Gi = G.inv()
    # dual basis in lattice coordinates = rows of Gi; T acts on coordinates by right mult.
    return all(all(e.is_integer for e in (Gi.row(i) * T - Gi.row(i))) for i in range(G.rows))


def discriminant_q_values(G) -> list[Fraction]:
    """Values q(x) = x.x mod 2 of the order-4 elements of N*/N (for checking the form)."""
    Gi = G.inv()
    vals = []
    n = G.rows
    rows = [Gi.row(i) for i in range(n)]
    for coeffs in itertools.product(range(4), repeat=n):
        if sum(coeffs) == 0:
            continue
        v = sum((c * r for c, r in zip(coeffs, rows, strict=True)), sp.zeros(1, n))
        if all(e.is_integer for e in 2 * v):
            continue  # order <= 2 or zero
        if not all(e.is_integer for e in 4 * v):
            continue
        q = (v * G * v.T)[0, 0]
        vals.append(Fraction(int(sp.numer(q % 2)), int(sp.denom(q % 2))))
    return vals


# ---------------------------------------------------------------- currents neutral along F

def f_neutral_currents(h_lambda) -> dict:
    """Weight-one states of the shifted 6A orbifold of V_Lambda (h = lambda/6, lambda given in
    the LLL basis of Lambda^g), split by whether their momentum along F vanishes."""
    from strings4d.leech_orbifold import SixAOrbifold, weight_one_summary

    leech = leech_basis()
    f1 = fixed_sublattice(leech, ELEMENT_6A)
    t, _ = lll_gram(gram(f1).tolist())
    b1 = np.array(t, dtype=object).dot(f1)
    others = [i for i in range(24) if i not in FIXED_STRANDS]
    _, u, r = _int_row_reduce(b1[:, others])
    kf = np.array(u[r:], dtype=object)  # Lambda ∩ F in b1 coefficients (2 rows)
    s = weight_one_summary(SixAOrbifold.build(h_lambda=list(h_lambda)))

    def along_f(c):
        return [sum(Fraction(int(k[i])) * c[i] for i in range(8)) for k in kf]

    neutral = s["charge0"] + sum(1 for _, c in s["roots"] if not any(along_f(c)))
    shift_f = [
        sum(int(b1[i, j]) * h_lambda[i] for i in range(8)) for j in FIXED_STRANDS
    ]
    return {"dim": s["dim"], "charge0": s["charge0"], "f_neutral": neutral,
            "shift_on_F": shift_f}
