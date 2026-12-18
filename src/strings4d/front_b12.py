"""Front B-12: the family Z3 of the Leech model (6A | Z6-II) is the translation of the 1/3-plane
fixed points, and what it does to the Yukawa couplings (notes/front-b-12.md, R1310-R1316).

Setting (notes/z6ii-chirality.md, notes/front-b-7.md): Gamma = glue(Lambda ∩ F^perp, (A2 + D4)(-1)),
signature (22, 6), theta = g (6A on the 24 Leech coordinates) + theta_R (Z6-II on A2 + D4); the
chiral plane class has det 1728 and an order-3 shift h in the theta-fixed left space.

Translation symmetries. For delta in Gamma ⊗ R, T_delta acts on the untwisted states as
exp(2 pi i <delta, p>). It commutes with every lift of theta (the lift's cocycle phases cancel,
because T_delta is diagonal in the momentum basis) iff (1 - theta) delta ∈ Gamma. The family
candidate is delta_w = (0; w), w ∈ A2* \\ A2: a pure right-moving translation of the A2 torus by
a fixed-point vector of its 1/3 rotation.

Twisted sectors (Lepowsky's twisted modules, Narain-Sarmadi-Vafa degeneracies). On the
theta^k-twisted ground states, Gamma_k = Gamma ∩ (Gamma^{theta^k})^perp acts through a finite
Heisenberg group with commutator

    c_k(q, q') = - < (1 - theta^k)^{-1} q, q' >  mod 1,

and T_delta acts (up to a scalar) as the element q = -(1 - theta^k) delta. Hence

    trace of T_delta on the whole theta^k sector = 0   iff   <delta, q'> ∉ Z for some q' in Gamma_k.

This module checks the pieces exactly (sympy rationals): |Gamma_k / rad c_k| = D_k^2, theta acts
trivially on A_k (k = 1, 2), translations generate all of A_k (k = 1, 2), and the freeness of
T_w; then it counts the Yukawa channels of the chiral Leech model with left charge conservation,
twist selection and the right-moving H-momentum rule.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from functools import cache

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d import z6ii_chirality as zc
from strings4d.front_b7 import _left_kernel
from strings4d.leech import _int_row_reduce

CHIRAL, NON_CHIRAL = 1728, 15552
# A2 dual vector (2/3, 1/3) in the basis of the simple roots: the 1/3-plane fixed-point translation.
W_A2 = (sp.Rational(2, 3), sp.Rational(1, 3))


@cache
def leech_model(det_class: int = CHIRAL):
    return zc.model(det_class)


def delta_w(w=W_A2) -> sp.Matrix:
    """The ambient (30-coordinate) vector (0; w), w in A2* (N_R coordinates: A2 first)."""
    return sp.Matrix([[0] * 24 + list(w) + [0] * 4])


def gamma_coeffs(m, v: sp.Matrix) -> sp.Matrix:
    """Coefficients of ambient rows v in the basis of Gamma (rational; integral iff v ∈ Gamma)."""
    return v * m.form * m.coords.T * m.gram.inv()


def in_gamma(m, v: sp.Matrix) -> bool:
    return all(x.is_integer for x in gamma_coeffs(m, v))


def _saturated(m, rows: sp.Matrix) -> sp.Matrix:
    """Z-basis (ambient rows) of the lattice spanned by the given ambient rows of Gamma."""
    c = gamma_coeffs(m, rows)
    den = int(sp.ilcm(*[sp.Rational(x).q for x in c]))
    arr = np.array([[int(x * den) for x in r] for r in c.tolist()], dtype=object)
    h, _, r = _int_row_reduce(arr)
    return sp.Matrix(h[:r]) / den * m.coords


@cache
def moving_lattice(det_class: int, k: int) -> sp.Matrix:
    """Gamma_k = Gamma ∩ (Gamma^{theta^k})^perp, as ambient basis rows."""
    m = leech_model(det_class)
    a = m.action_in_basis(k)
    ai = sp.Matrix([[int(x) for x in r] for r in a.tolist()])
    inv = _left_kernel(ai - sp.eye(28))
    return _left_kernel(m.gram * inv.T) * m.coords


def is_theta_commuting_translation(m, delta: sp.Matrix) -> bool:
    """(1 - theta) delta ∈ Gamma: T_delta commutes with theta for every lift (cocycles cancel)."""
    return in_gamma(m, delta - delta * m.action(1))


def heisenberg_pairing(det_class: int, k: int) -> sp.Matrix:
    """c_k(q_i, q_j) = -<(1 - theta^k)^{-1} q_i, q_j> on the basis of Gamma_k (rational matrix)."""
    m = leech_model(det_class)
    q = moving_lattice(det_class, k)
    one_minus = q - q * m.action(k)
    x = q * m.form * one_minus.T * (one_minus * m.form * one_minus.T).inv()
    assert x * one_minus == q
    return -((x * q) * m.form * q.T)


def quotient_by_radical(c: sp.Matrix) -> int:
    """|Z^n / rad|, rad = {x : x c ∈ Z^n} for a rational matrix c (Smith form)."""
    den = int(sp.ilcm(*[sp.Rational(x).q for x in c]))
    ci = sp.Matrix([[int(x * den) for x in r] for r in c.tolist()])
    s = smith_normal_form(ci, domain=sp.ZZ)
    out = 1
    for i in range(ci.rows):
        out *= den // math.gcd(int(s[i, i]), den)
    return out


def is_antisymmetric_mod1(c: sp.Matrix) -> bool:
    return all(((c[i, j] + c[j, i]) % 1) == 0 for i in range(c.rows) for j in range(c.rows))


def _hnf_coeffs(m, rows: sp.Matrix) -> sp.Matrix:
    return gamma_coeffs(m, _saturated(m, rows))


def _index(m, sub: sp.Matrix, full: sp.Matrix) -> sp.Expr:
    gs, gf = sub * m.gram * sub.T, full * m.gram * full.T
    return sp.sqrt(gs.det() / gf.det())


def theta_trivial_on_ground_group(det_class: int, k: int) -> bool:
    """theta q - q ∈ (1 - theta^k) Gamma for every q in Gamma_k (theta acts trivially on A_k)."""
    m = leech_model(det_class)
    q = moving_lattice(det_class, k)
    base = _saturated(m, m.coords - m.coords * m.action(k))
    both = _saturated(m, sp.Matrix.vstack(base, q * m.action(1) - q))
    return _index(m, gamma_coeffs(m, base), gamma_coeffs(m, both)) == 1


def translation_image_index(det_class: int, k: int) -> sp.Expr:
    """[A_k : image of the theta-commuting translations]. The image of delta is
    -(1 - theta^k) delta = -(1 + theta + ... + theta^{k-1}) lambda with lambda = (1 - theta) delta
    running over Gamma_1, so the index compares that span (+ (1 - theta^k) Gamma) with Gamma_k."""
    m = leech_model(det_class)
    base = m.coords - m.coords * m.action(k)
    nk = sum((m.action(j) for j in range(k)), sp.zeros(30, 30))
    img = _saturated(m, sp.Matrix.vstack(moving_lattice(det_class, 1) * nk, base))
    full = _saturated(m, sp.Matrix.vstack(moving_lattice(det_class, k), base))
    return _index(m, gamma_coeffs(m, img), gamma_coeffs(m, full))


def translation_free(det_class: int, delta: sp.Matrix, k: int) -> bool:
    """T_delta has zero trace on the whole theta^k sector iff <delta, q> ∉ Z for some q in Gamma_k
    (delta in the theta^k-moving space; R1311)."""
    m = leech_model(det_class)
    q = moving_lattice(det_class, k)
    vals = delta * m.form * q.T
    return any(not sp.Rational(x).is_integer for x in vals)


def a2_component_of_moving_lattice(det_class: int, k: int) -> int:
    """Size of the image of Gamma_k in A2*/A2 (right A2 coordinates mod 1): the 1/3-plane
    fixed points that survive the glue in sector k (front-b-7's 'a2_image')."""
    q = moving_lattice(det_class, k)
    pts = {tuple(x % 1 for x in q[i, 24:26]) for i in range(q.rows)}
    gens = [sp.Matrix([p]) for p in pts]
    span = {(sp.Integer(0), sp.Integer(0))}
    for _ in range(3):
        span |= {tuple((sp.Matrix([s]) + g)[i] % 1 for i in range(2)) for s in span for g in gens}
    return len(span)


def geometric_fixed_point_permutation(k: int) -> tuple[int, ...] | None:
    """Symmetric (geometric) A2 torus R^2/A2 with the 1/3 rotation R (simple-root coordinates,
    rows). For k = 1, 2 the fixed points of R^k are the three classes j W_A2 of A2*/A2, and the
    translation by W_A2 sends class j to class j + 1 (a 3-cycle: no fixed point). For k = 3,
    R^k = 1 fixes the whole plane: returns None."""
    from strings4d.leech_plane import right_lattice
    r = right_lattice()[1][:2, :2] ** k
    if r == sp.eye(2):
        return None
    w = sp.Matrix([W_A2])
    reps = [j * w for j in range(3)]
    assert all(all(x.is_integer for x in (v * r - v)) for v in reps)

    def cls(v):
        return next(j for j in range(3) if all(x.is_integer for x in (v - reps[j])))
    return tuple(cls(v + w) for v in reps)


# ------------------------------------------------------------------ Yukawa channels (R1313)

@cache
def chiral_shift() -> tuple[int, ...]:
    m = leech_model(CHIRAL)
    return next(a for key, a in zc.shift_cosets(m).items() if any(key))


@cache
def sector_states(k: int) -> tuple:
    """Massless left momenta of sector k (k = 2, 3) of the chiral model: vectors of
    P_k + k h with p^2/2 <= -E_L(k), P_k = dual of the left projection of Gamma^{theta^k}
    (massless states need p_R = 0). Returns (I-charge, p^2, theta-fixed) triples; I-charges are
    in the coordinates p.b_i of g_sector_charges."""
    m = leech_model(CHIRAL)
    f = m.form
    b1, _ = zc.invariant_basis(m, 1)
    h = sp.Matrix([chiral_shift()]) * b1 / 6
    b, _ = zc.invariant_basis(m, k)
    lb = b.copy()
    lb[:, 24:] = sp.zeros(b.rows, 6)
    den = sp.ilcm(*[sp.Rational(x).q for x in lb])
    arr = np.array([[int(x * den) for x in r] for r in lb.tolist()], dtype=object)
    hh, _, r = _int_row_reduce(arr)
    lb = sp.Matrix(hh[:r]) / den
    dual = (lb * f * lb.T).inv() * lb
    cen = (k * h) * f * lb.T
    out = []
    for c, nn in zc.shifted_vectors(dual * f * dual.T, cen, -2 * zc.LEFT_VACUUM[k]):
        x = c * dual
        out.append((tuple(x * f * b1.T), nn, x * m.action(1) == x))
    return tuple(out)


@cache
def family_charges() -> tuple:
    return tuple(tuple(c) for c in zc.g_sector_charges(leech_model(CHIRAL), chiral_shift()))


def _add(*vs):
    return tuple(sum(x) for x in zip(*vs, strict=True))


def family_family_channels() -> list[tuple]:
    """(1/6, 1/6, 2/3) channels psi_1(p1) psi_1(p2) phi_4: ordered pairs of family charges whose
    sum is the I-charge of a massless 1/3-sector state (the 2/3 sector is its CPT conjugate)."""
    ch2 = {c for c, _, _ in sector_states(2)}
    s1 = family_charges()
    return [(p1, p2) for p1, p2 in itertools.product(s1, s1) if _add(p1, p2) in ch2]


def one_two_three_channels() -> Counter:
    """(1/6, 1/3, 1/2) channels: family charge p1, 1/3-sector charge c2, 1/2-sector charge c3 with
    p1 + c2 + c3 = 0; classified by whether the 1/2-sector partner is theta-fixed."""
    ch2 = {c for c, _, _ in sector_states(2)}
    s3 = {}
    for c, _, fx in sector_states(3):
        s3[c] = s3.get(c, False) or fx
    out = Counter()
    for p1 in family_charges():
        for c2 in ch2:
            c3 = tuple(-x for x in _add(p1, c2))
            if c3 in s3:
                out["fixed" if s3[c3] else "orbit"] += 1
    return out


def h_momentum_channels() -> dict:
    """Right-moving rule for psi psi phi: two Ramond weights of the same light-cone helicity
    (-1/2 picture) and one NS weight (-1 picture) whose three internal components sum to zero.
    Returns {sector triple: sorted list of (fermion sectors, boson sector)} for the trilinears
    with sum of k = 0 mod 6 that involve a twisted sector."""
    w = {}
    for k in range(6):
        st = zc.right_massless_states(k)
        w[k] = ([s for s in st if not s[0].is_integer], [s for s in st if s[0].is_integer])
    out: dict = {}
    for ks in [(1, 1, 4), (1, 2, 3), (2, 2, 2), (1, 5, 0), (2, 4, 0), (3, 3, 0)]:
        found = set()
        for i, j, n in set(itertools.permutations(range(3))):
            kf1, kf2, kb = ks[i], ks[j], ks[n]
            for f1 in w[kf1][0]:
                for f2 in w[kf2][0]:
                    if f1[0] != f2[0]:
                        continue
                    if any(all(f1[t] + f2[t] + b[t] == 0 for t in (1, 2, 3)) for b in w[kb][1]):
                        found.add((tuple(sorted((kf1, kf2))), kb))
        out[ks] = sorted(found)
    return out


# ------------------------------------------------------------------ Heisenberg invariant count

def heisenberg_invariants(centrals: tuple[int, ...]) -> int:
    """Dimension of the invariants of the order-27 Heisenberg group H(3) in a tensor product of
    irreducible modules: centrals[i] = 1, 2 is the 3-dimensional irreducible with that central
    character, 0 a one-dimensional character (taken trivial; a non-trivial one only relabels the
    rule). Character sum over the 27 elements (x, y, z): the 3-dim irreducible has trace
    3 w^{c z} on the centre (x = y = 0) and 0 elsewhere."""
    omega = complex(math.cos(2 * math.pi / 3), math.sin(2 * math.pi / 3))
    tot = 0
    for x, y, z in itertools.product(range(3), repeat=3):
        val = 1 + 0j
        for c in centrals:
            if c == 0:
                continue
            val *= 3 * omega ** (c * z) if x == y == 0 else 0
        tot += val
    return round((tot / 27).real)


def localized_higgs_mass_matrix(y: tuple, s: int = 0) -> sp.Matrix:
    """Family mass matrix M[f1, f2] = Y[f1, f2, 0] for the Higgs vev at fixed point 0, with the
    X-covariant (T_w) and Z-graded (f1 + f2 + f3 = s mod 3) coupling built from the three
    invariants y = (y_0, y_1, y_2): y_j is the coefficient of the X-orbit through (0, j, s - j)."""
    mm = sp.zeros(3, 3)
    for f1, f2 in itertools.product(range(3), repeat=2):
        if (f1 + f2) % 3 == s % 3:
            # the X-orbit of (f1, f2, 0) contains (0, f2 - f1, -f1); label it by f2 - f1
            mm[f1, f2] = y[(f2 - f1) % 3]
    return mm


def symmetric_higgs_mass_matrix(y: tuple, s: int = 0) -> sp.Matrix:
    """Same couplings with equal Higgs vevs at the three fixed points (a T_w-invariant vev):
    summing over f3 leaves M[f1, f2] = y[f2 - f1], a circulant for every s."""
    del s
    return sp.Matrix(3, 3, lambda f1, f2: y[(f2 - f1) % 3])
