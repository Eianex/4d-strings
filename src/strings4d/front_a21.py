"""Front A-21: discrete Wilson lines on the SU(6) of N(E8^3)(a) -- a second generator g that breaks
SU(6) without an adjoint.

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-21.md (R1920-...). Issue #605.

Setting: the shift-frame model of front_a16/front_a18, theta = (exp(2 pi i V.p_L) | Z6-II_R) on a
Narain lattice Gamma (22, 6). The second generator is a pure left phase g = exp(2 pi i A.p_L) of
order n (n = 2 or 3) with nA in Gamma (A left-only). It commutes with theta (theta is the identity
on the left in this frame), adds no right-moving action (N = 1 is untouched) and

    the Z6 x Zn orbifold by <theta, g> = the Z6 orbifold of Gamma_A,
    Gamma_A = { x = lam + m A : lam in Gamma, A.lam + m A^2/2 in Z }      (the g-orbifold of Gamma),

an even self-dual lattice as soon as n A^2 is even (x^2 = lam^2 + 2 m j with j integer; the
condition is independent of the representative of A mod Gamma). theta preserves Gamma_A because A
is left-only. So the mixed sectors (theta^k g^m), which a cyclic engine cannot reach directly
(front-b-33, R1734), are the theta^k sectors of Gamma_A, and the exact SL(2, Z) engine
(front_a3.Orbifold) computes them, with its own closure and integrality checks. Discrete torsion
between theta and g is the choice V -> V + lam with lam in Gamma and A.lam = 1/n mod 1 (same
theta on Gamma, different phase on the g-twisted states).

Wilson lines are written in the SU(6) frame of front_a18 (weights e_1..e_6 of the 6, colour on
1 2 3, SU(2)_L on 4 5): A = sum_i a_i e_i with sum a_i = 0.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a9 as a9
from strings4d import front_a16 as a16
from strings4d import front_b11 as b11

SCALE = a9.SCALE
HALF = Fr(1, 2)


# ============================================================ R1920: what Z2 / Z3 can do to SU(6)


def block_pattern(diag) -> tuple[int, ...]:
    """Sizes of the blocks of equal phases exp(2 pi i a_i) of a diagonal element (a_1..a_6) of
    U(6): the unbroken subgroup of SU(6) is S(prod U(size))."""
    c = Counter(Fr(x) % 1 for x in diag)
    return tuple(sorted(c.values(), reverse=True))


def su6_breakings(n: int) -> dict:
    """All breakings of SU(6) by an element g of adjoint order dividing n that commutes with
    SU(3)_C x SU(2)_L x U(1)_Y5 (phases constant on {1,2,3}, {4,5}, {6}): {pattern: [phases]}.
    Phases (0, b, c) mod 1 for the three blocks up to an overall phase; g^n central means
    n b, n c integral."""
    out: dict = {}
    for b, c in itertools.product(range(n), repeat=2):
        ph = (Fr(0),) * 3 + (Fr(b, n),) * 2 + (Fr(c, n),)
        cls = Counter(ph)
        if cls[Fr(0)] == 6:
            continue
        name = _pattern_name(ph)
        out.setdefault(name, []).append(ph)
    return out


def _pattern_name(ph) -> str:
    a, b, c = ph[0], ph[3], ph[5]
    if a == b == c:
        return "SU(6)"
    if a == b:
        return "SU(5)xU(1)"
    if a == c:
        return "SU(4)xSU(2)xU(1)"
    if b == c:
        return "SU(3)xSU(3)xU(1)"
    return "SU(3)xSU(2)xU(1)^2"


def root_lattice_wilson_lines(n: int, box: int = 3) -> dict:
    """Wilson lines A = (x,x,x,y,y,z)/n inside the A5 root lattice / n (x, y, z integers,
    3x + 2y + z = 0) by pattern, with A^2 and the level-matching test n A^2 even. The A5 root
    lattice is what an SU(6)-only Wilson line can use when the A5 weight classes carry other
    factors along (E8 > SU(6) x SU(3) x SU(2))."""
    out: dict = {}
    for x, y in itertools.product(range(-box, box + 1), repeat=2):
        z = -3 * x - 2 * y
        ph = tuple(Fr(t, n) for t in (x, x, x, y, y, z))
        name = _pattern_name(tuple(p % 1 for p in ph))
        if name == "SU(6)":
            continue
        a2 = sum(p * p for p in ph)
        out.setdefault(name, []).append((ph, a2, (n * a2) % 2 == 0))
    return out


# ================================================================ the lattice Gamma_A


def wilson_basis(gram: sp.Matrix, a_gamma: sp.Matrix, n: int) -> sp.Matrix:
    """Rows (Gamma (x) Q coordinates) of a basis of Gamma_A = {lam + m A : A.lam + m A^2/2 in Z}
    for Gamma = Z^d with the (indefinite) Gram `gram`; A a row vector, n A in Gamma."""
    d = gram.rows
    a = sp.Matrix(a_gamma).reshape(1, d)
    assert all(sp.Rational(t).q == 1 for t in n * a), "n A must lie in Gamma"
    a2 = (a * gram * a.T)[0]
    assert (n * a2) % 2 == 0, "level matching: n A^2 must be even"
    f = list(a * gram) + [a2 / 2]                    # f(c, m) = sum c_i A.b_i + m A^2/2
    gens = sp.eye(d).col_join(a)                     # (d+1) x d
    den = sp.ilcm(*[sp.Rational(t).q for t in f])
    fi = [int(t * den) for t in f]
    # kernel of c -> sum fi c_i mod den in Z^(d+1): Z^(d+1) rows c with sum fi c_i = 0 mod den
    m = sp.Matrix([fi + [den]]).T                      # (d+2) x 1; c (d+1) plus a slack
    _, u, r = b11._int_row_reduce(m.tolist())
    ker = sp.Matrix(u[r:])[:, : d + 1]                 # integer combos with f in Z
    rows = ker * gens * n                              # integral rows (scaled by n)
    rows = sp.Matrix([[int(t) for t in row] for row in rows.tolist()])
    h = _hnf_rows(rows)
    basis = h / n
    assert basis.rows == d
    g2 = basis * gram * basis.T
    assert abs(g2.det()) == 1 and all(g2[i, i] % 2 == 0 for i in range(d))
    return basis


def _hnf_rows(m: sp.Matrix) -> sp.Matrix:
    from sympy.matrices.normalforms import hermite_normal_form
    h = hermite_normal_form(m.T).T               # column-style HNF of the transpose
    h = sp.Matrix([row for row in h.tolist() if any(row)])
    return h


def ortho_to_gamma(e: a9.ShiftEngine, x_ortho) -> sp.Matrix:
    """Left vector in ortho coordinates -> Gamma (x) Q coordinates (as e.h_map for V)."""
    r2o = e.root_to_ortho
    xr = sp.Matrix([[sp.nsimplify(t, rational=True, tolerance=1e-12) for t in x_ortho]]) * r2o.inv()
    from strings4d.niemeier_completion import GluedModelNiemeier
    base = GluedModelNiemeier(e.name, e.ku, e.kw, sp.eye(24))
    co, form = base.coords, base.form
    v = xr.row_join(sp.zeros(1, 6))
    h = v * form * co.T * base.gram.inv()
    assert (h * co - v).is_zero_matrix, "A not in the left span of Gamma"
    return h


def wilson_shift_model(e: a9.ShiftEngine, a, a_ortho, n: int, torsion=None):
    """front_b11.ShiftModel of the theta-orbifold of Gamma_A (the Z6 x Zn model), plus the basis
    change. torsion: optional Gamma vector (ortho coordinates) added to V (discrete torsion)."""
    from strings4d.niemeier_completion import GluedModelNiemeier
    base = GluedModelNiemeier(e.name, e.ku, e.kw, sp.eye(24))
    sm = b11.from_glued(base, list(e.v_root(tuple(a))))
    gram = sm.gram_l - sm.gram_r
    ag = ortho_to_gamma(e, a_ortho)
    assert (ag * sm.gram_r).is_zero_matrix
    p = wilson_basis(gram, ag, n)
    pinv = p.inv()
    h = sp.Matrix([sm.h])
    if torsion is not None:
        t = ortho_to_gamma(e, torsion)
        assert all(sp.Rational(x).q == 1 for x in t), "torsion vector must lie in Gamma"
        h = h + t
    act = p * sm.action * pinv
    assert all(sp.Rational(x).q == 1 for x in act)
    new = b11.ShiftModel(p * sm.gram_l * p.T, p * sm.gram_r * p.T, act, list(h * pinv),
                         p * sm.ambient)
    return new, p


def exact_wilson_model(e: a9.ShiftEngine, a, a_ortho, n: int, torsion=None) -> a16.ExactModel:
    """Exact SL(2, Z) model of the Z6 x Zn orbifold (all sectors, mixed ones included)."""
    sm, _ = wilson_shift_model(e, a, a_ortho, n, torsion)
    orb = fa.Orbifold(6, sm.gram_l, sm.gram_r, sm.action, sm.h, (), fa.Z6II_ANGLES, fa.Z6II_V)
    spec = fa.spectrum(orb)
    inv = orb.I
    gi = (inv.basis * (orb.gram_l - orb.gram_r) * inv.basis.T).inv()
    conv = a9._f(gi * inv.basis * sm.ambient * e.root_to_ortho)
    return a16.ExactModel(e, tuple(int(t) for t in a), orb, spec, conv)


def gauge_roots(m: a16.ExactModel) -> np.ndarray:
    """Unbroken roots (ortho coordinates) from the massless vectors of the exact model."""
    out = [np.array(lab, dtype=float) / SCALE for lab, _ in a16.exact_vectors(m).items()
           if any(lab)]
    return np.array(out)


# ================================================================ R1921: the block-1 census


def e8_block_basis(e: a9.ShiftEngine, blk: int = 1) -> np.ndarray:
    """Simple roots (rows, ortho coordinates of the full 24-space) of the E8 component blk."""
    lo, hi = e.blocks[blk]
    r2o = a9._f(e.root_to_ortho)
    return r2o[lo:hi, :]


def coset_norm2(basis: np.ndarray, shift: np.ndarray) -> np.ndarray:
    """Norm-2 vectors of (lattice spanned by basis rows) + shift (ortho coordinates)."""
    g = basis @ basis.T
    y = np.linalg.solve(g, basis @ shift)          # shift in basis coordinates
    out = []
    for c in fa._short_shifted(g, y, 2.0 + 1e-6):
        z = np.array(c, dtype=float) + y
        if abs(z @ g @ z - 2) < 1e-7:
            out.append(z @ basis)
    return np.array(out).reshape(-1, basis.shape[1])


def block_roots(basis: np.ndarray, v: np.ndarray, a_vec: np.ndarray, n: int) -> np.ndarray:
    """Roots of the block-1 gauge group of the Z6 x Zn model: x in E8_A (x = lam + m A with
    A.lam + m A^2/2 integral) of norm 2 with V.x integral."""
    a2 = a_vec @ a_vec
    out = []
    for m in range(n):
        for x in coset_norm2(basis, m * a_vec):
            lam = x - m * a_vec
            f = a_vec @ lam + m * a2 / 2
            if abs(f - round(f)) > 1e-9:
                continue
            t = v @ x
            if abs(t - round(t)) < 1e-9:
                out.append(x)
    return np.array(out)


def classes_mod(basis: np.ndarray, n: int) -> list[np.ndarray]:
    """Representatives (ortho coordinates) of E8/n mod E8, one per class, of minimal norm among
    the obvious lifts (c in {-n//2, ..} per simple root, then reduced by a short search)."""
    out = []
    rng = range(-(n // 2), n - n // 2)
    for c in itertools.product(rng, repeat=basis.shape[0]):
        if not any(c):
            continue
        out.append(np.array(c, dtype=float) @ basis / n)
    return out


def contains(roots: np.ndarray, r: np.ndarray) -> bool:
    return bool(len(roots)) and bool(np.any(np.all(np.abs(roots - r) < 1e-9, axis=1)))


def census_row(e, s, fr, a_vec, n, tau):
    """(dynkin type of the block-1 group, sm_ok, family_su3_kept) for one Wilson line and torsion
    (tau in E8_1, added to V)."""
    basis = e8_block_basis(e)
    v = s.v + tau
    rts = block_roots(basis, v, a_vec, n)
    typ = a9.gauge_group(rts) if len(rts) else Counter()
    sm = all(contains(rts, r) for r in (fr.colour[0], fr.colour[1], fr.b))
    commute = bool(np.all(np.abs(rts @ fr.y5) < 1e-9)) if len(rts) else True
    return typ, sm, commute, rts


def left_lattice(e: a9.ShiftEngine) -> np.ndarray:
    """Basis (rows, ortho coordinates) of K = Gamma ∩ left (the lattice L of the shift frame)."""
    from strings4d import front_a14 as a14
    return a14.lattice_basis(e, 0)


def full_roots(kb: np.ndarray, v: np.ndarray, a_vec: np.ndarray, n: int) -> np.ndarray:
    """All unbroken roots of the Z6 x Zn model (every block): x = lam + m A, lam in K, x^2 = 2,
    A.lam + m A^2/2 and V.x integral. (Gamma_A ∩ left = {lam + m A : lam in K}.)"""
    return block_roots(kb, v, a_vec, n)


def sm_clean(rts: np.ndarray, fr) -> tuple[bool, bool]:
    """(colour and SU(2)_L unbroken, Y5 commutes with every unbroken root)."""
    sm = all(contains(rts, r) for r in (fr.colour[0], fr.colour[1], fr.b))
    com = bool(np.all(np.abs(rts @ fr.y5) < 1e-9)) if len(rts) else True
    return sm, com


def factor_of(rts: np.ndarray, r: np.ndarray) -> str:
    """Type of the simple factor of the root system rts that contains the root r."""
    for c in a9.components(rts):
        if contains(c, r):
            return a9.component_type(c)
    return "-"


def sm_exact(rts: np.ndarray, fr) -> bool:
    """Colour is a whole A2 factor, SU(2)_L a whole A1 factor and Y5 commutes with every root:
    the visible group is exactly SU(3) x SU(2) x U(1)_Y5 (times other factors)."""
    sm, com = sm_clean(rts, fr)
    return (sm and com and factor_of(rts, fr.colour[0]) == "A2"
            and factor_of(rts, fr.b) == "A1")


# ================================================================ R1924: charge quantisation


def charge_vector(fr) -> np.ndarray:
    """phi = y5 + b/2 + (a1 + 2 a2)/3: phi.x = Q_max + t/3 on a weight x (Q of the top member of
    an SU(2) doublet, t the colour triality, quark triality 1). Q + t/3 integral is the
    Standard-Model charge quantisation (u: 2/3 + 1/3, d: -1/3 + 1/3, e: -1)."""
    a1, a2 = fr.colour
    return fr.y5 + fr.b / 2 + (a1 + 2 * a2) / 3


def leptoquark_root(fr) -> np.ndarray:
    """r_X = e_1 - e_4: the (3, 2, -5/6) gauge boson of SU(5) > SU(3) x SU(2) x U(1)."""
    return fr.E[0] - fr.E[3]


def commutes_with_sm(fr, a_vec: np.ndarray) -> bool:
    ip = [a_vec @ r for r in (fr.colour[0], fr.colour[1], fr.b)]
    return all(abs(t - round(t)) < 1e-9 for t in ip)


def quantisation_identity(fr, a_vec: np.ndarray) -> float:
    """(phi + r_X).A mod 1, which R1924 says is 0 for every A commuting with SU(3) x SU(2)."""
    t = (charge_vector(fr) + leptoquark_root(fr)) @ a_vec
    return float(t - round(t))


def integral_states(states: Counter, fr) -> Counter:
    """The states {label: n} with Q + t/3 integral."""
    phi = charge_vector(fr)
    out: Counter = Counter()
    for lab, n in states.items():
        t = (np.array(lab, dtype=float) / SCALE) @ phi
        if abs(t - round(t)) < 1e-6:
            out[lab] = n
    return out


# ================================================================ census helpers and the model


def projection_census(e: a9.ShiftEngine, s, fr, n: int) -> Counter:
    """{(block-1 group of {r in E8_1 : A.r, V.r integral}, SM present, Y5 commutes): classes} over
    every class A of E8_1/n: the breaking by projection alone (no new roots from the A-coset),
    which is what a Wilson line with a long enough hidden part gives."""
    lo, hi = e.blocks[1]
    rts = np.array([r for r in e.roots if np.all(np.abs(np.delete(r, range(lo, hi))) < 1e-9)])
    keep_v = np.abs(rts @ s.v - np.rint(rts @ s.v)) < 1e-9
    out: Counter = Counter()
    for a_vec in classes_mod(e8_block_basis(e), n):
        x = rts @ a_vec
        keep = rts[keep_v & (np.abs(x - np.rint(x)) < 1e-9)]
        typ = tuple(sorted(a9.gauge_group(keep).items())) if len(keep) else ()
        sm, com = sm_clean(keep, fr)
        out[(typ, sm, com)] += 1
    return out


def consistent(a_vec: np.ndarray, v: np.ndarray, n: int) -> bool:
    """R1921 consistency of g = exp(2 pi i A.p) next to theta: n A^2 even and 6 A.V integral
    (both independent of the representative of A mod Gamma)."""
    a2, av = n * (a_vec @ a_vec), 6 * (a_vec @ v)
    return abs(a2 / 2 - round(a2 / 2)) < 1e-9 and abs(av - round(av)) < 1e-9


def block_census(e: a9.ShiftEngine, s, fr, n: int) -> Counter:
    """{(consistent, block-1 group, SM present, Y5 commutes): (A, torsion) classes} for Wilson lines
    confined to E8_1 (n A^2 even), with every discrete torsion j = A.tau mod 1/n."""
    basis = e8_block_basis(e)
    out: Counter = Counter()
    for a_vec in classes_mod(basis, n):
        a2 = n * (a_vec @ a_vec)
        if abs(a2 / 2 - round(a2 / 2)) > 1e-9:
            continue
        ok = consistent(a_vec, s.v, n)
        seen = set()
        for tau in [np.zeros(len(a_vec))] + list(basis):
            j = round(float(a_vec @ tau) * n) % n
            if j in seen:
                continue
            seen.add(j)
            typ, sm, com, _ = census_row(e, s, fr, a_vec, n, tau)
            out[(ok, tuple(sorted(typ.items())), sm, com)] += 1
    return out


# The showcase Z3 line (ortho coordinates of front_a18.model(0)): visible part A1 with SU(6)
# coefficients (1, 1, 1, 4, -5, -2)/9 (phases 0, 1/3, 2/3 on colour, weak, sixth) and
# |A1|^2 = 8/9; hidden part |A_r|^2 = 16/9 (a deep class of K_rest/3); |A|^2 = 8/3, no torsion.
MODEL_A = tuple(Fr(x) for x in (
    "2/3", "-1/3", "0", "-1/3", "0", "-1/3", "1/3", "0",
    "1/6", "1/6", "-1/6", "-1/6", "1/6", "-1/6", "5/6", "-1/6",
    "0", "1/3", "0", "-1/3", "0", "-1/3", "1/3", "2/3"))

# An SM-breaking Z3 line confined to E8_1 (SU(6) coefficients (1, 1, 1, 4, -5, -2)/9): 6 A.V is
# not integral, and the exact engine finds non-integral projections (inconsistent).
CONFINED_A = tuple(Fr(x) for x in (
    "0", "0", "0", "0", "0", "0", "0", "0",
    "1/6", "1/6", "-1/6", "-1/6", "5/6", "1/6", "-1/6", "-1/6",
    "0", "0", "0", "0", "0", "0", "0", "0"))
