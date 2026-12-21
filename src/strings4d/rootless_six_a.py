"""Left 6A with a rootless parent: CHL Z6 from the Leech lattice and an N = 2 rotation model.

Author: opus-5.5-high (2026-12-16). Note: notes/rootless-6a.md (R185-R189).

R173 showed that the number of 1-cycles m_1 of the left twist depends on the presentation when
the parent left lattice has roots on which the twist acts. This module builds the two settings in
which the twisted part of the parent has no roots, and checks them exactly:

1. CHL Z6: Gamma^{24,8} = Leech + E8(-1) (light cone), g = 6A on Leech (an M24 permutation, so
   an element of Co0), identity on E8(-1), plus a shift of order 6 along a circle.
2. Right rotation v = (1/6, -1/6, 0): an explicit even self-dual Gamma^{22,6} glued from four
   blocks,
       K2 = D4(3)             g = -1           (left, rank 4, minimum 6)
       K3 = A2 x D4           g = omega x 1    (left, rank 8, minimum 4)
       G6 = A2 x (U + U(2))   g = rho60 x 1    (signature (4,4): left and right Phi6^2)
       G1 = D4 + U(3) + U(3)  g = 1            (signature (6,2): invariant)
   so that Gamma ∩ (Phi2- and Phi3-eigenspaces) = K2 + K3 has no roots.

Conventions: lattices are given by integer Gram matrices in a basis; vectors are row vectors of
coordinates; an automorphism is an integer matrix R acting as x -> x R, with R G R^T = G.
Exact arithmetic throughout (sympy Rationals and Python Fractions).
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache
from math import gcd

import numpy as np
import sympy as sp

from strings4d.k3_narain import integer_kernel, right_energies, right_ns_vacuum
from strings4d.leech import (
    ELEMENT_6A,
    _int_row_reduce,
    _perm_matrix,
    cycle_shape,
    fixed_sublattice,
    gram,
    leech_basis,
    lll_gram,
    power,
    short_vectors_exact,
)

F = Fraction
N_ORDER = 6
FRAME_6A = {1: 2, 2: 2, 3: 2, 6: 2}

# ------------------------------------------------------------------------------ small lattices

A2 = sp.Matrix([[2, -1], [-1, 2]])
R60 = sp.Matrix([[1, 1], [-1, 0]])  # rotation by 60 degrees of A2 (row convention), char Phi6
D4 = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
U = sp.Matrix([[0, 1], [1, 0]])


def kron(a: sp.Matrix, b: sp.Matrix) -> sp.Matrix:
    return sp.Matrix(sp.kronecker_product(a, b))


def is_automorphism(g: sp.Matrix, r: sp.Matrix) -> bool:
    return r * g * r.T == g


@cache
def blocks() -> dict[str, tuple[sp.Matrix, sp.Matrix]]:
    """The four blocks of the rotation model: name -> (Gram, g)."""
    m6 = sp.diag(U, 2 * U)
    return {
        "K2": (3 * D4, -sp.eye(4)),
        "K3": (kron(A2, D4), kron(R60**4, sp.eye(4))),
        "G6": (kron(A2, m6), kron(R60, sp.eye(4))),
        "G1": (sp.diag(D4, 3 * U, 3 * U), sp.eye(8)),
    }


# ------------------------------------------------------------------------ discriminant forms


def _frac_row(v) -> tuple[Fraction, ...]:
    return tuple(F(int(sp.Rational(x).p), int(sp.Rational(x).q)) % 1 for x in v)


class Disc:
    """Discriminant group L*/L of an even lattice, elements as coordinate tuples mod 1."""

    def __init__(self, gram: sp.Matrix, g: sp.Matrix | None = None):
        self.gram = gram
        self.g = g
        self.n = gram.shape[0]
        inv = gram.inv()
        gens = [_frac_row(inv.row(i)) for i in range(self.n)]
        zero = tuple(F(0) for _ in range(self.n))
        elems = {zero}
        frontier = [zero]
        while frontier:
            new = []
            for x in frontier:
                for s in gens:
                    y = tuple((a + b) % 1 for a, b in zip(x, s, strict=True))
                    if y not in elems:
                        elems.add(y)
                        new.append(y)
            frontier = new
        self.elements = sorted(elems)
        assert len(self.elements) == abs(int(gram.det()))

    def b(self, x, y) -> Fraction:
        return sum(
            x[i] * int(self.gram[i, j]) * y[j] for i in range(self.n) for j in range(self.n)
        ) % 1

    def q(self, x) -> Fraction:
        return sum(
            x[i] * int(self.gram[i, j]) * x[j] for i in range(self.n) for j in range(self.n)
        ) % 2

    def act(self, x):
        """x -> x g mod 1."""
        return tuple(
            sum(x[i] * int(self.g[i, j]) for i in range(self.n)) % 1 for j in range(self.n)
        )

    @staticmethod
    def order(x) -> int:
        d = 1
        for a in x:
            d = d * a.denominator // gcd(d, a.denominator)
        return d

    def p_part(self, p: int) -> list:
        out = []
        for x in self.elements:
            o = self.order(x)
            while o % p == 0:
                o //= p
            if o == 1:
                out.append(x)
        return out


def _add(x, y, c=1):
    return tuple((a + c * b) % 1 for a, b in zip(x, y, strict=True))


def elementary_basis(elems: list, p: int) -> list:
    """F_p basis of an elementary abelian p-group given as a list of elements."""
    zero = elems[0] if all(a == 0 for a in elems[0]) else None
    assert zero is not None
    span = {zero}
    basis = []
    for x in elems:
        if x in span:
            continue
        basis.append(x)
        span = {_add(s, x, c) for s in span for c in range(p)}
    assert len(span) == len(elems), "not elementary abelian"
    return basis


def _combo(basis, coeffs):
    x = tuple(F(0) for _ in basis[0])
    for c, b in zip(coeffs, basis, strict=True):
        x = _add(x, b, c)
    return x


def anti_isometry(src: Disc, a_elems: list, tgt: Disc, b_elems: list, p: int, equivariant=True):
    """An isomorphism phi from the elementary p-group a_elems (in src) onto b_elems (in tgt) with
    q_tgt(phi x) = -q_src(x) and, if asked, phi(x g) = phi(x) g. Returns {basis vector: image}."""
    basis = elementary_basis(a_elems, p)
    r = len(basis)
    if len(b_elems) != len(a_elems):
        return None
    coeff = {}
    for cs in itertools.product(range(p), repeat=r):
        coeff[_combo(basis, cs)] = cs
    cand = [y for y in b_elems if any(a != 0 for a in y)]
    images: list = []

    def extend(i):
        if i == r:
            phi = {x: _combo(images, coeff[x]) for x in a_elems}
            if len(set(phi.values())) != len(a_elems):
                return None
            if any(tgt.q(phi[x]) != (-src.q(x)) % 2 for x in a_elems):
                return None
            if equivariant and any(phi[src.act(x)] != tgt.act(phi[x]) for x in a_elems):
                return None
            return phi
        for y in cand:
            if tgt.q(y) != (-src.q(basis[i])) % 2:
                continue
            if any(tgt.b(y, images[j]) != (-src.b(basis[i], basis[j])) % 1 for j in range(i)):
                continue
            images.append(y)
            res = extend(i + 1)
            if res is not None:
                return res
            images.pop()
        return None

    phi = extend(0)
    return None if phi is None else {x: phi[x] for x in basis}


# ------------------------------------------------------------------------- the glued lattice

GLUE_PLAN = (("K2", 3, "G6"), ("K3", 2, "G6"), ("K2", 2, "G1"), ("K3", 3, "G1"))


@cache
def rotation_model() -> dict:
    """Glue the four blocks along GLUE_PLAN. Returns Gram and g of Gamma^{22,6} in a basis,
    plus the block offsets and the glue maps."""
    bl = blocks()
    names = list(bl)
    sizes = [bl[n][0].shape[0] for n in names]
    offs = dict(zip(names, np.cumsum([0, *sizes[:-1]]).tolist(), strict=True))
    total = sum(sizes)
    gtot = sp.diag(*[bl[n][0] for n in names])
    rtot = sp.diag(*[bl[n][1] for n in names])
    discs = {n: Disc(*bl[n]) for n in names}
    glue_rows = []
    maps = {}
    for src, p, tgt in GLUE_PLAN:
        a = discs[src].p_part(p)
        b = discs[tgt].p_part(p)
        phi = anti_isometry(discs[src], a, discs[tgt], b, p)
        assert phi is not None, (src, p, tgt)
        maps[(src, p, tgt)] = phi
        for x, y in phi.items():
            row = [F(0)] * total
            for i, v in enumerate(x):
                row[offs[src] + i] = v
            for i, v in enumerate(y):
                row[offs[tgt] + i] = v
            glue_rows.append(row)
    den = 1
    for row in glue_rows:
        for v in row:
            den = den * v.denominator // gcd(den, v.denominator)
    gens = [[den * int(i == j) for j in range(total)] for i in range(total)]
    gens += [[int(v * den) for v in row] for row in glue_rows]
    h, _, rank = _int_row_reduce(gens)
    assert rank == total
    basis = sp.Matrix(h[:total]) / den
    g_gamma = basis * gtot * basis.T
    r_gamma = basis * rtot * basis.inv()
    return {
        "basis": basis,
        "gram": g_gamma,
        "g": r_gamma,
        "offsets": offs,
        "sizes": dict(zip(names, sizes, strict=True)),
        "maps": maps,
    }


def signature(g: sp.Matrix) -> tuple[int, int]:
    ev = np.linalg.eigvalsh(np.array(g.tolist(), dtype=float))
    return int((ev > 0).sum()), int((ev < 0).sum())


def lattice_checks() -> dict:
    m = rotation_model()
    g, r = m["gram"], m["g"]
    x = sp.symbols("x")
    return {
        "integral": all(v.is_integer for v in g),
        "even": all(int(g[i, i]) % 2 == 0 for i in range(g.shape[0])),
        "det": int(g.det()),
        "signature": signature(g),
        "g_integral": all(v.is_integer for v in r),
        "g_isometry": is_automorphism(g, r),
        "order": next(k for k in range(1, 13) if r**k == sp.eye(r.shape[0])),
        "charpoly": sp.factor(r.charpoly(x).as_expr()),
    }


# ------------------------------------------------------------- consistency of the orbifold


def invariant_gram(k: int) -> sp.Matrix:
    m = rotation_model()
    ker = integer_kernel(m["g"] ** k - sp.eye(m["g"].shape[0]))
    return ker * m["gram"] * ker.T


def det_prime(k: int) -> int:
    x = sp.symbols("x")
    p = sp.Poly((rotation_model()["g"] ** k).charpoly(x).as_expr(), x)
    while p.eval(1) == 0:
        p = sp.Poly(sp.quo(p.as_expr(), x - 1), x)
    return abs(int(p.eval(1)))


def nsv_degeneracy_sq(k: int) -> Fraction:
    return F(det_prime(k), abs(int(invariant_gram(k).det())))


def left_vacuum(k: int, frame=FRAME_6A) -> Fraction:
    """Twisted left vacuum of g^k for a frame shape prod d^{m_d} on 24 bosons."""
    return -F(1, 24) * sum(F(m * gcd(d, k) ** 2, d) for d, m in frame.items())


def momentum_spin_ok(k: int) -> bool:
    """n_k p^2/2 in Z for every p in I_k^* (spin quantisation of the twisted momenta)."""
    nk = N_ORDER // gcd(N_ORDER, k)
    gk = invariant_gram(k)
    d = Disc(gk)
    return all((nk * d.q(x) / 2).denominator == 1 for x in d.elements)


def even_power_ok() -> bool:
    """lambda . g^3 lambda in 2Z on Gamma (needed for the sectors with n_k even)."""
    m = rotation_model()
    q = m["gram"] * (m["g"] ** 3).T
    n = q.shape[0]
    return all(q[i, i] % 2 == 0 for i in range(n)) and all(
        (q[i, j] + q[j, i]) % 2 == 0 for i in range(n) for j in range(i + 1, n)
    )


def level_matching_table() -> list[dict]:
    rows = []
    for k in range(1, N_ORDER):
        nk = N_ORDER // gcd(N_ORDER, k)
        el = left_vacuum(k)
        er = right_ns_vacuum([k * v for v in (F(1, 6), F(-1, 6), F(0))])
        rows.append(
            {
                "k": k,
                "n_k": nk,
                "E_L": el,
                "E_R": er,
                "vacuum_ok": (nk * (el - er)).denominator == 1,
                "fermion_classes_ok": all(
                    (nk * (el - e)).denominator == 1 for e in right_energies(k)
                ),
                "momenta_ok": momentum_spin_ok(k),
                "D2": nsv_degeneracy_sq(k),
            }
        )
    return rows


def twisted_part_gram() -> sp.Matrix:
    """Gram of Gamma ∩ (Phi2 + Phi3 eigenspaces): the left-moving lattice that no modulus can
    lift, i.e. where persistent non-invariant roots would live."""
    m = rotation_model()
    r = m["g"]
    one = sp.eye(r.shape[0])
    ker = integer_kernel((r + one) * (r**2 + r + one))
    return ker * m["gram"] * ker.T


def count_short(gram: sp.Matrix, norm: int | Fraction) -> int:
    """Number of nonzero vectors of norm <= `norm` in a positive-definite lattice."""
    _, reduced = lll_gram([[int(x) for x in row] for row in gram.tolist()])
    vecs = short_vectors_exact(reduced, norm)
    return sum(1 for v in vecs if any(v))


# --------------------------------------------------- massless left states in twisted sectors


def dual_vectors_of_norm(gram: sp.Matrix, classes: list, norm: Fraction) -> int:
    """Count vectors of L + c (c in classes, coordinates mod 1) with x G x^T == norm."""
    tot = 0
    for c in classes:
        center = [-a for a in c]
        for v in short_vectors_exact(gram.tolist(), norm, center=center):
            x = [vi + ci for vi, ci in zip(v, c, strict=True)]
            val = sum(
                x[i] * int(gram[i, j]) * x[j] for i in range(len(x)) for j in range(len(x))
            )
            if val == norm:
                tot += 1
    return tot


def twisted_massless_left() -> dict[int, dict]:
    """Left-moving massless excitations above the g^k vacuum at a generic point (only the rigid
    left-moving momenta in K2 or K3 can stay massless): oscillators and momenta."""
    bl = blocks()
    out = {}
    # k = 1: level 1/6 needs alpha_{-1/6}: one per 6-cycle -> 2; I_1 = G1 has no rigid momenta.
    out[1] = {"level": F(1, 6), "oscillators": 2, "momenta": 0}
    # k = 2: g^2 has frame 1^6 3^6: six modes at 1/3; momenta in K2 + (K2*)_3 of norm 2/3.
    d2 = Disc(*bl["K2"])
    out[2] = {
        "level": F(1, 3),
        "oscillators": 6,
        "momenta": dual_vectors_of_norm(bl["K2"][0], d2.p_part(3), F(2, 3)),
    }
    # k = 3: g^3 has frame 1^8 2^8: eight modes at 1/2; momenta in K3 + (K3*)_2 of norm 1.
    d3 = Disc(*bl["K3"])
    out[3] = {
        "level": F(1, 2),
        "oscillators": 8,
        "momenta": dual_vectors_of_norm(bl["K3"][0], d3.p_part(2), F(1)),
    }
    return out


# ----------------------------------------------------------------------- CHL Z6 from Leech


def leech_frame() -> dict[int, int]:
    return cycle_shape(ELEMENT_6A)


@cache
def leech_pieces() -> dict:
    """Leech lattice, its 6A-fixed lattice and coinvariant lattice (Gram matrices)."""
    b = leech_basis()
    fixed = fixed_sublattice(b, ELEMENT_6A)
    # coinvariant: Leech vectors orthogonal to the fixed lattice
    m = b.dot(fixed.T)
    _, u, r = _int_row_reduce(m)
    co = np.array(u[r:], dtype=object).dot(b)
    return {
        "leech": sp.Matrix(gram(b)),
        "fixed": sp.Matrix(gram(fixed)),
        "coinvariant": sp.Matrix(gram(co)),
        "basis": b,
        "fixed_basis": fixed,
        "co_basis": co,
    }


def twining_weight_one(frame: dict[int, int], k: int = 1) -> int:
    """tr of g^k on the weight-one space of a rootless lattice theory = sum_{d | k} d m_d."""
    return sum(d * m for d, m in frame.items() if k % d == 0)


def _fractions(m: sp.Matrix) -> list[list[Fraction]]:
    return [[F(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row] for row in m.tolist()]


def coinvariant_dual_min() -> Fraction:
    """Minimal norm of the projection of Leech onto the 6A-coinvariant space (= Lambda_g^*).
    If it is < 2, mixed roots a + b (a in Lambda_g^*, b in (Gamma^g)^*) appear at special points
    of the CHL moduli space."""
    co = leech_pieces()["coinvariant"]
    inv = _fractions(co.inv())
    _, reduced = lll_gram(inv)
    best = None
    for v in short_vectors_exact(reduced, 2):
        if not any(v):
            continue
        val = sum(v[i] * reduced[i][j] * v[j] for i in range(len(v)) for j in range(len(v)))
        best = val if best is None else min(best, val)
    return best


def chl_checks() -> dict:
    """Exact data of the CHL Z6 model on Leech + E8(-1) (E8 part invariant, so it drops out)."""
    p = leech_pieces()
    b = p["basis"]
    perm = _perm_matrix(ELEMENT_6A)
    rows = []
    for k in range(1, N_ORDER):
        nk = N_ORDER // gcd(N_ORDER, k)
        fk = fixed_sublattice(b, power(ELEMENT_6A, k))
        gk = sp.Matrix(gram(fk))
        shape = cycle_shape(power(ELEMENT_6A, k))
        detp = 1
        for d, m in shape.items():
            detp *= d**m
        d = Disc(gk)
        rows.append(
            {
                "k": k,
                "rank": gk.shape[0],
                "det": int(gk.det()),
                "D2": F(detp, int(gk.det())),
                "E_L": left_vacuum(k, leech_frame()),
                "vacuum_ok": (nk * left_vacuum(k, leech_frame())).denominator == 1,
                "momenta_ok": all((nk * d.q(x) / 2).denominator == 1 for x in d.elements),
            }
        )
    g3 = power(ELEMENT_6A, 3)
    diag = (b.dot(_perm_matrix(g3)).dot(b.T) // 8).diagonal()
    return {
        "frame": leech_frame(),
        "leech_det": int(p["leech"].det()),
        "leech_roots": count_short(p["leech"], 2),
        "coinvariant_rank": p["coinvariant"].shape[0],
        "coinvariant_roots": count_short(p["coinvariant"], 2),
        "fixed_rank": p["fixed"].shape[0],
        "fixed_det": int(p["fixed"].det()),
        "lift_order_6": all(int(x) % 2 == 0 for x in diag),
        "perm_is_isometry": bool((perm.T.dot(perm) == np.eye(24, dtype=object)).all()),
        "sectors": rows,
    }


def fixed_disc_length() -> dict[int, int]:
    """p-ranks l_p of the discriminant group of the 6A-fixed lattice: |A[p]| = p^l_p."""
    d = Disc(leech_pieces()["fixed"])
    out = {}
    for p in (2, 3):
        killed = sum(1 for x in d.elements if all((p * a) % 1 == 0 for a in x))
        ell = 0
        while p**ell < killed:
            ell += 1
        out[p] = ell
    return out


def coinvariant_dual_minimal() -> dict:
    """The norm-1 vectors of Lambda_g^* (the only ones that can form mixed roots a + b with
    b^2 = 1 at special CHL points): their number, the g-orbit inner products a.g^k a, and the
    Gram matrix among them (scaled Leech coordinates, norm = x.x / 8)."""
    p = leech_pieces()
    c = sp.Matrix(p["co_basis"].tolist())
    g = p["coinvariant"]
    dual_basis = g.inv() * c
    inv = _fractions(g.inv())
    t, reduced = lll_gram(inv)
    b = sp.Matrix(t) * dual_basis
    perm = sp.Matrix(_perm_matrix(ELEMENT_6A).tolist())
    vecs = [sp.Matrix([v]) * b for v in short_vectors_exact(reduced, 1) if any(v)]
    orbits = {tuple((x * perm**k * x.T)[0] / 8 for k in range(N_ORDER)) for x in vecs}
    gm = sp.Matrix(len(vecs), len(vecs), lambda i, j: (vecs[i] * vecs[j].T)[0] / 8)
    return {"count": len(vecs), "orbits": orbits, "gram": gm}
