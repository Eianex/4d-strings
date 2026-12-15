"""Discrete Wilson lines of the rigid Z6-II models: what they are, and models built from them.

Author: opus-5.5-high (subagent), 2026-12-15. Note: notes/rigid-wilson-lines.md.

A rigid model (notes/d4-rigidity.md section 2) is the asymmetric orbifold of a Narain lattice
Gamma of signature (22, 6) by g = (shift s on the left; Z6-II Weyl twist theta on the right
lattice N(-1), N = A2 + D4). theta has no fixed vector, so

    Gamma ⊇ I + N(-1),   I = Gamma ∩ (R^22 + 0),   I*/I ≅ N*/N ≅ Z3 x Z2^2   (the glue),

and every massless twisted state has its momentum in I* + k s. In a symmetric orbifold a discrete
Wilson line A_tau is a left shift attached to a lattice translation tau of the torus; the twisted
states at the fixed point labelled by tau feel the local shift s + A_tau. Here the analogue is:

- a translation (0, mu) of the right lattice commutes with g modulo the lattice iff
  (1 - theta) mu ∈ N; the inequivalent ones form N*/N, the Wilson-line group. The Smith form of
  1 - theta on N is (1, 1, 1, 1, 2, 6): one order-3 Wilson line (the Phi3 plane, A2) and two of
  order 2 (the -1 plane, inside D4), none on the Phi6 plane: the standard Z6-II rule;
- the Wilson line A_tau of a class tau ∈ N*/N is its glue partner chi^-1(tau) ∈ I*/I. The twisted
  momenta I* + s split into the 12 cosets I + s + A_tau: the 12 "fixed points" of the first twisted
  sector, each with its local shift;
- the Wilson lines are therefore fixed by Gamma. A shift with a right-moving part, or one that
  differs by a lattice vector, is conjugate to a left shift modulo I* (translations by real mu
  move s by (1 - g) mu, and 1 - theta is invertible). Changing the Wilson lines means changing
  Gamma: a new left lattice I in the genus of A2 + D4 + E8 + E8, glued to N(-1).
- Every such I is the orthogonal complement of a plane F ≅ A2(2) (Gram [[4, -2], [-2, 4]]) in a
  Niemeier lattice: A2(2) is the only rank-2 lattice with discriminant form -q(A2 + D4), so I + F
  glues to an even unimodular lattice of rank 24. The glue between I and N(-1) is unique up to
  symmetries commuting with theta (the centraliser of theta realises the whole O(q_N) of order 12).
  So the Wilson-line backgrounds are the classes of pairs (Niemeier lattice, A2(2) plane).

This module builds the rigid model for any such pair (RigidModel, in root coordinates), the roots of
I (the unbroken gauge group: central shifts keep all of it) and the group of central shifts modulo
I*. The spectra use strings4d.niemeier_e6_shift.shift_counts, as for the A8^3 model.
"""

from __future__ import annotations

import itertools
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
from strings4d.leech_plane import GluedModel, find_anti_isometry, right_lattice

# ------------------------------------------------------------------ the Wilson-line group


def smith(m: sp.Matrix) -> list[int]:
    s = smith_normal_form(sp.Matrix(m), domain=sp.ZZ)
    return [abs(int(s[i, i])) for i in range(min(s.shape))]


def wilson_line_group() -> dict[str, list[int]]:
    """Smith invariants of 1 - theta on N (rows = images), whole and per block (A2: Phi3 plane;
    D4: Phi6 plane + the -1 plane). N/(1 - theta)N is the group of translation classes that carry
    Wilson lines."""
    _, th = right_lattice()
    one = sp.eye(6) - th
    return {"N": smith(one), "A2": smith(one[:2, :2]), "D4": smith(one[2:, 2:])}


def one_minus_theta_maps_dual_onto_lattice() -> bool:
    """(1 - theta) N* = N: a translation mu commutes with g modulo N iff mu ∈ N*, and
    N*/N ≅ N/(1 - theta)N via 1 - theta."""
    gn, th = right_lattice()
    one = sp.eye(6) - th
    dual = gn.inv()                                    # rows: dual basis in N coordinates
    img = dual * one                                   # (1 - theta) on the dual basis
    if not all(x.is_integer for x in img):
        return False
    return abs(img.det()) == 1


def _block_automorphisms(gram: sp.Matrix) -> list[np.ndarray]:
    """All automorphisms (rows = images of the basis) of a small positive root lattice, found by
    sending the basis to norm-matching vectors with the same Gram matrix."""
    g = np.array(gram.tolist(), dtype=np.int64)
    n = g.shape[0]
    vs = [np.array(v) for v in short_vectors([[Fraction(int(x)) for x in r] for r in g.tolist()],
                                             float(max(np.diag(g))))]
    out: list = []

    def rec(i, imgs):
        if i == n:
            out.append(np.array(imgs))
            return
        for v in vs:
            if v @ g @ v != g[i, i]:
                continue
            if all(v @ g @ imgs[j] == g[i, j] for j in range(i)):
                rec(i + 1, imgs + [v])

    rec(0, [])
    return [a for a in out if round(abs(np.linalg.det(a))) == 1]


def theta_centraliser_on_discriminant() -> tuple[int, int, int]:
    """(|C|, |image of C in O(N*/N)|, |N*/N|) for the centraliser C of theta in Aut(N). The image
    is the whole O(q_N) = Z2 x S3 (order 12) iff every anti-isometry K*/K -> N*/N gives an
    equivalent gluing."""
    gn, th = right_lattice()
    a2 = _block_automorphisms(gn[:2, :2])
    d4 = _block_automorphisms(gn[2:, 2:])
    t = np.array(th.tolist(), dtype=np.int64)
    cent = []
    for x in a2:
        if not np.array_equal(x @ t[:2, :2], t[:2, :2] @ x):
            continue
        for y in d4:
            if np.array_equal(y @ t[2:, 2:], t[2:, 2:] @ y):
                m = np.zeros((6, 6), dtype=np.int64)
                m[:2, :2], m[2:, 2:] = x, y
                cent.append(m)
    dual = gn.inv()
    reps = list(itertools.product(range(6), repeat=6))
    disc = {}
    for c in reps:
        v = sp.Matrix([c]) * dual
        key = tuple(x % 1 for x in v)
        disc.setdefault(key, v)
        if len(disc) == 12:
            break
    images = set()
    for m in cent:
        mm = sp.Matrix(m.tolist())
        images.add(tuple(sorted((k, tuple(x % 1 for x in v * mm)) for k, v in disc.items())))
    return len(cent), len(images), len(disc)


# ------------------------------------------------------------------ Cartan matrices / lattices


def cartan(kind: str, n: int) -> sp.Matrix:
    c = 2 * sp.eye(n)
    if kind == "A":
        for i in range(n - 1):
            c[i, i + 1] = c[i + 1, i] = -1
    elif kind == "D":
        for i in range(n - 2):
            c[i, i + 1] = c[i + 1, i] = -1
        c[n - 3, n - 1] = c[n - 1, n - 3] = -1
    elif kind == "E":
        # Bourbaki: 1-3-4-5-6(-7-8), 2 attached to 4
        edges = [(0, 2), (2, 3), (3, 4), (1, 3)] + [(i, i + 1) for i in range(4, n - 1)]
        for i, j in edges:
            c[i, j] = c[j, i] = -1
    return c


def e8_cubed() -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows, form) of E8^3 in root coordinates: no glue."""
    return sp.eye(24), sp.diag(*([cartan("E", 8)] * 3))


def lattice(name: str) -> tuple[sp.Matrix, sp.Matrix]:
    """(24 x 24 basis rows in root coordinates, left form) of a Niemeier lattice."""
    if name == "E8^3":
        return e8_cubed()
    if name == "A8^3":
        from strings4d.niemeier_a8_model import LEFT_FORM, niemeier_a8_basis
        return niemeier_a8_basis(), LEFT_FORM
    if name == "E6^4":
        from strings4d.niemeier_e6 import LEFT_FORM, niemeier_e6_basis
        return niemeier_e6_basis(), LEFT_FORM
    if name == "A2^12":
        from strings4d.niemeier_a2 import LEFT_FORM, niemeier_a2_basis
        return niemeier_a2_basis(), LEFT_FORM
    if name == "A5^4D4":
        from strings4d.niemeier_a5d4 import LEFT_FORM, niemeier_basis
        return niemeier_basis(), LEFT_FORM
    raise KeyError(name)


@cache
def roots_of(name: str) -> np.ndarray:
    """All roots (norm 2) of the root lattice, in root coordinates (integer rows): the Cartan
    blocks of the form are enumerated separately."""
    _, form = lattice(name)
    f = np.array(form.tolist(), dtype=np.int64)
    blocks, i = [], 0
    while i < 24:
        j = i + 1
        while j < 24 and np.any(f[i:j, j:]) or j < 24 and np.any(f[j:, i:j]):
            j += 1
        blocks.append((i, j))
        i = j
    out = []
    for a, b in blocks:
        g = [[Fraction(int(x)) for x in row] for row in f[a:b, a:b]]
        for z in short_vectors(g, 2.0):
            if any(z):
                v = np.zeros(24, dtype=np.int64)
                v[a:b] = z
                out.append(v)
    return np.array(out)


def norm4_vectors(name: str) -> np.ndarray:
    """All norm-4 vectors of the Niemeier lattice (root coordinates, float rows)."""
    basis, form = lattice(name)
    g = basis * form * basis.T
    t, _ = lll_gram([[Fraction(int(x)) for x in row] for row in g.tolist()])
    tm = sp.Matrix(t)
    gr = tm * g * tm.T
    zs = short_vectors([[Fraction(int(x)) for x in row] for row in gr.tolist()], 4.0)
    b = np.array((tm * basis).tolist(), dtype=float)
    z = np.array([v for v in zs if any(v)], dtype=float)
    vs = z @ b
    f = np.array(form.tolist(), dtype=float)
    n = np.einsum("ij,jk,ik->i", vs, f, vs)
    return vs[np.abs(n - 4) < 1e-9]


# ------------------------------------------------------------------ the glued rigid model


def _rational_row(v) -> sp.Matrix:
    return sp.Matrix([[sp.nsimplify(Fraction(float(x)).limit_denominator(360)) for x in v]])


@cache
def _anti_isometry(gk: tuple[int, ...]):
    """find_anti_isometry for the plane Gram matrix gk (cached: it only depends on gk)."""
    return find_anti_isometry(sp.Matrix(2, 2, list(gk)), right_lattice()[0])


class RigidModel(GluedModel):
    """Gamma = glue(L ∩ F^perp, (A2 + D4)(-1)) for a Niemeier lattice L (24 x 24 basis rows in root
    coordinates with left form `form`) and a plane F = span(ku, kw) with Gram A2(2); g acts
    trivially on the left and by theta on the right (the rigid frame)."""

    def __init__(self, basis: sp.Matrix, form: sp.Matrix, ku: sp.Matrix, kw: sp.Matrix):
        self.ku, self.kw = ku, kw
        kb = sp.Matrix.vstack(ku, kw)
        self.gk = kb * form * kb.T
        assert self.gk in (sp.Matrix([[4, -2], [-2, 4]]), sp.Matrix([[4, 2], [2, 4]]))
        self.gn, self.theta = right_lattice()
        self.chi = _anti_isometry(tuple(int(x) for x in self.gk))
        assert self.chi is not None
        gki = self.gk.inv()
        gens = []
        for i in range(24):
            lam = basis.row(i)
            c = (lam * form * kb.T) * gki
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
        self.left_form = form
        self.form = sp.diag(form, -self.gn)
        self.gram = self.coords * self.form * self.coords.T

    @property
    def element(self) -> sp.Matrix:
        return sp.eye(24)

    def action(self, k: int = 1) -> sp.Matrix:
        return sp.diag(sp.eye(24), self.theta ** k)

    def is_even_unimodular(self) -> bool:
        return abs(self.gram.det()) == 1 and all(self.gram[i, i] % 2 == 0 for i in range(28))

    def preserved(self) -> bool:
        return all(x.is_integer for x in self.action_in_basis(1))


def model(name: str, u, w) -> RigidModel:
    basis, form = lattice(name)
    return RigidModel(basis, form, _rational_row(u), _rational_row(w))


# ------------------------------------------------------------------ gauge group and shifts


def invariant_data(m: RigidModel) -> tuple[sp.Matrix, sp.Matrix]:
    """(b1, g1): the basis of I = Gamma^g (rows, 30 coordinates) and its Gram matrix."""
    from strings4d.z6ii_chirality import invariant_basis
    return invariant_basis(m, 1)


def perp_roots(name: str, m: RigidModel) -> np.ndarray:
    """Roots of L orthogonal to F (the roots of I), root coordinates."""
    rts = roots_of(name)
    f = np.array(m.left_form.tolist(), dtype=float)
    k = np.array(sp.Matrix.vstack(m.ku, m.kw).tolist(), dtype=float)
    keep = np.all(np.abs(rts @ f @ k.T) < 1e-9, axis=1)
    return rts[keep]


def root_charges(name: str, m: RigidModel) -> sp.Matrix:
    """Pairings of the roots of I with the invariant basis b1 (rows: roots)."""
    b1, _ = invariant_data(m)
    b = b1[:, :24] * m.left_form
    rts = perp_roots(name, m)
    return sp.Matrix(rts.tolist()) * b.T


def dynkin(name: str, m: RigidModel) -> list[str]:
    """Dynkin labels of the root system of I (sorted), from components and their sizes."""
    rts = perp_roots(name, m).astype(float)
    f = np.array(m.left_form.tolist(), dtype=float)
    ip = np.abs(rts @ f @ rts.T) > 1e-9
    n = len(rts)
    comp = [-1] * n
    c = 0
    for i in range(n):
        if comp[i] >= 0:
            continue
        stack = [i]
        comp[i] = c
        while stack:
            x = stack.pop()
            for y in np.nonzero(ip[x])[0]:
                if comp[y] < 0:
                    comp[y] = c
                    stack.append(int(y))
        c += 1
    out = []
    for j in range(c):
        idx = [i for i in range(n) if comp[i] == j]
        r = int(np.linalg.matrix_rank(rts[idx]))
        k = len(idx)
        if k == r * (r + 1):
            out.append(f"A{r}")
        elif k == 2 * r * (r - 1):
            out.append(f"D{r}")
        else:
            out.append({72: "E6", 126: "E7", 240: "E8"}[k])
    return sorted(out, key=lambda s: (-int(s[1:]), s))


def central_shift_classes(rq: sp.Matrix, g1: sp.Matrix) -> list[tuple[int, ...]]:
    """Representatives a (mod 6) of the central shifts s = a.b1/6 (S.alpha ∈ Z on every root)
    modulo I* (a ~ a + d whenever d.g1 = 0 mod 6), one per class."""
    from strings4d.lattice_lift import integer_kernel

    r = g1.rows
    ker = integer_kernel(sp.Matrix.vstack(rq.T, 6 * sp.eye(rq.rows)))
    gens = [tuple(int(x) % 6 for x in row[:r]) for row in ker.tolist()]
    dk = integer_kernel(sp.Matrix.vstack(g1, 6 * sp.eye(r)))
    dgens = [tuple(int(x) % 6 for x in row[:r]) for row in dk.tolist()]

    def close(gs):
        grp, front = {(0,) * r}, [(0,) * r]
        while front:
            nxt = []
            for x in front:
                for gg in gs:
                    y = tuple((p + q) % 6 for p, q in zip(x, gg, strict=True))
                    if y not in grp:
                        grp.add(y)
                        nxt.append(y)
            front = nxt
        return grp

    dual = close(dgens)
    central = close(gens)
    assert dual <= central
    reps, seen = [], set()
    for a in sorted(central):
        if a in seen:
            continue
        reps.append(a)
        seen.update(tuple((p + q) % 6 for p, q in zip(a, d, strict=True)) for d in dual)
    return reps


def in_dual(d, g1: sp.Matrix) -> bool:
    """d/6 . b1 lies in I* iff d.g1 = 0 mod 6."""
    return all(x % 6 == 0 for x in sp.Matrix([list(d)]) * g1)


def order(a, g1: sp.Matrix | None = None) -> int:
    """Order of a/6 as a shift; with g1, the order of its class modulo I*."""
    for n in (1, 2, 3, 6):
        na = [n * x for x in a]
        if all(x % 6 == 0 for x in na) or g1 is not None and in_dual(na, g1):
            return n
    raise AssertionError(a)


def level_matched(a, g1: sp.Matrix) -> bool:
    v = sp.Matrix(a)
    return (v.T * g1 * v)[0] % 12 == 0


def classes_up_to_sign(reps: list[tuple[int, ...]], g1: sp.Matrix) -> list[tuple[int, ...]]:
    """Drop a class if -a lies in an earlier class (M(-a) is the conjugate of M(a))."""
    out: list = []
    for a in reps:
        if not any(in_dual([x + y for x, y in zip(a, b, strict=True)], g1) for b in out):
            out.append(a)
    return out


def chiral_weights(fields) -> int:
    """Number of left-handed fields whose conjugate charge is not matched (net chirality)."""
    from collections import Counter
    qs = Counter(tuple(q) for q, _, _ in fields)
    return sum(max(0, n - qs.get(tuple(-x for x in q), 0)) for q, n in qs.items())


def fields(m: RigidModel, a) -> list:
    """Left-handed massless twisted fields (q, t, r) for the central shift a/6, all sectors."""
    from strings4d.niemeier_e6_shift import shift_counts
    from strings4d.z6ii_flat import left_handed_with_r
    return left_handed_with_r({k: shift_counts(m, a, k) for k in (1, 2, 3)})


def green_schwarz_ok(fields_, g1: sp.Matrix, trials: int = 6, seed: int = 1) -> bool:
    """Check T(x) = L(x) |x|^2 / 4 with |x|^2 = x.g1.x on random integer x (the convention of
    strings4d.z6ii_anomaly: q.x is the charge of the current sum x_i b_i.dX). Exact."""
    rng = np.random.default_rng(seed)
    qs = [np.array([Fraction(str(sp.Rational(c))) for c in q], dtype=object)
          for q, _, _ in fields_]
    gif = [[Fraction(str(x)) for x in row] for row in g1.tolist()]
    r = g1.rows
    for _ in range(trials):
        x = [Fraction(int(v)) for v in rng.integers(-3, 4, size=r)]
        dots = [sum(qi * xi for qi, xi in zip(q, x, strict=True)) for q in qs]
        t = sum(d ** 3 for d in dots)
        lval = sum(dots)
        n2 = sum(x[i] * gif[i][j] * x[j] for i in range(r) for j in range(r))
        if t != lval * n2 / 4:
            return False
    return True


def plane_pairs(name: str, n4: np.ndarray, u_index: int) -> list[int]:
    """Indices j with n4[u].n4[j] = -2 (candidate partners of u for an A2(2) plane)."""
    _, form = lattice(name)
    f = np.array(form.tolist(), dtype=float)
    ip = n4 @ f @ n4[u_index]
    return [int(j) for j in np.nonzero(np.abs(ip + 2) < 1e-9)[0]]


__all__ = [
    "RigidModel", "central_shift_classes", "chiral_weights", "classes_up_to_sign", "dynkin",
    "fields", "green_schwarz_ok", "lattice", "level_matched", "model", "norm4_vectors",
    "one_minus_theta_maps_dual_onto_lattice", "order", "perp_roots", "plane_pairs",
    "root_charges", "roots_of", "wilson_line_group",
]
