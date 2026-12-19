"""Front A-25: higher Kac-Moody level from permuting E8 blocks (permutation orbifolds of N(E8^3)).

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-25.md (R2140-...). Issue #605.

Setting as in front_a12/front_a16: Gamma_{22,6} glues N ∩ F^perp (left) to the right-moving
A2 + D4 lattice through the spacetime plane F = A2(2) (strings4d.niemeier_completion). The left
twist g must preserve N and fix F pointwise; the right twist is Z6-II.

New here: g may permute the E8 blocks of N(E8^3). Then the gauge currents of a block orbit of
length k combine into the diagonal subgroup at level k (front-b-37, R1840).

* ``cyclic_block_obstruction``: a 3-cycle of the three E8 blocks fixes only vectors of norm
  3|x|^2 in 6Z, so it can never fix the norm-4 plane F (R2140).
* ``swap_element``: g = (x1, x2, x3) -> (x2, x1 c, x3 w3) with c, w3 Coxeter elements of an
  A2 + A2 subsystem of E8 (shape 1^2 3^2). Then g has exactly the eigenvalues of 6A on the
  22 left directions (char. poly. P_c(x^2) P_w3(x) = (x-1)^2 (x^2-1)^2 (x^3-1)^2 (x^6-1)^2), and
  F = the diagonal of the two remaining A2's of block 3 (A2^4 in E8).
* ``exact_swap_model``: the model in the exact modular engine of front_a3 (rotation on the left,
  shift h), with closure, integrality, N and tachyons checked there.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d.leech import _int_row_reduce
from strings4d.niemeier_completion import GluedModelNiemeier, component_roots
from strings4d.rigid_wilson_lines import cartan

E8 = cartan("E", 8)
HALF = Fr(1, 2)


def e8_roots() -> list[tuple[int, ...]]:
    return component_roots("E", 8)


def dot(x, y, c=E8) -> int:
    return (sp.Matrix([list(x)]) * c * sp.Matrix(list(y)))[0]


def a2_quadruple() -> list[tuple[tuple, tuple]]:
    """Four mutually orthogonal A2 subsystems of E8 (simple roots (a, b), a.b = -1), greedy."""
    roots = e8_roots()
    rootset = set(roots)
    chosen: list = []
    for a in roots:
        if any(dot(a, x) for pair in chosen for x in pair):
            continue
        for b in roots:
            if dot(a, b) != -1 or any(dot(b, x) for pair in chosen for x in pair):
                continue
            assert tuple(p + q for p, q in zip(a, b, strict=True)) in rootset
            chosen.append((a, b))
            break
        if len(chosen) == 4:
            return chosen
    raise RuntimeError("no A2^4")


def reflection(a) -> sp.Matrix:
    """Root-coordinate matrix (rows = images, x -> x M) of the reflection in the root a."""
    am = sp.Matrix([list(a)])
    return sp.eye(8) - E8 * am.T * am


def coxeter_a2a2(pairs) -> sp.Matrix:
    m = sp.eye(8)
    for a, b in pairs:
        m = m * reflection(a) * reflection(b)
    return m


def cyclic_block_obstruction() -> dict:
    """R2140. For g = (x1, x2, x3) -> (x3 u3, x1 u1, x2 u2) (any u_i in O(E8)) the fixed vectors are
    (x, x u1, x u1 u2) with x u1 u2 u3 = x: norm 3|x|^2 in 6Z. A g-fixed A2(2) plane needs norm 4.
    Returns the minimal norm of the fixed sublattice for u = 1 (6) as a check."""
    b = sp.Matrix([[1 if j % 8 == i % 8 else 0 for j in range(24)] for i in range(8)])  # (e_i x3)
    g = sp.diag(E8, E8, E8)
    gram = b * g * b.T
    return {"fixed_gram_over_3": gram / 3, "min_norm": min(gram[i, i] for i in range(8))}


def swap_element(c_pairs=None, w_pairs=None) -> tuple[sp.Matrix, sp.Matrix, sp.Matrix]:
    """(element 24 x 24, ku, kw) for g = (x1, x2, x3) -> (x2, x1 c, x3 w3); F = diag of the two
    A2's of block 3 that w3 does not touch. c_pairs / w_pairs: lists of A2 simple-root pairs whose
    Coxeter elements make c / w3 (default: the first two A2's of a2_quadruple(); [] = identity)."""
    quad = a2_quadruple()
    c_pairs = quad[:2] if c_pairs is None else c_pairs
    w_pairs = quad[:2] if w_pairs is None else w_pairs
    c = coxeter_a2a2(c_pairs)
    w3 = coxeter_a2a2(w_pairs)
    z = sp.zeros(8, 8)
    elem = sp.Matrix(sp.BlockMatrix([[z, sp.eye(8), z], [c, z, z], [z, z, w3]]))
    rest = [p for p in quad if p not in w_pairs][-2:]
    (b1, b2), (g1, g2) = rest
    ku = sp.Matrix([[0] * 16 + [p + q for p, q in zip(b1, g1, strict=True)]])
    kw = sp.Matrix([[0] * 16 + [p + q for p, q in zip(b2, g2, strict=True)]])
    return elem, ku, kw


def char_poly_ok(elem: sp.Matrix) -> bool:
    x = sp.symbols("x")
    p = sp.factor((elem.T).charpoly(x).as_expr())
    want = sp.expand((x - 1) ** 2 * (x ** 2 - 1) ** 2 * (x ** 3 - 1) ** 2 * (x ** 6 - 1) ** 2)
    return sp.expand(p - want) == 0


def glued_swap_model(c_pairs=None, w_pairs=None) -> GluedModelNiemeier:
    elem, ku, kw = swap_element(c_pairs, w_pairs)
    return GluedModelNiemeier("E8^3", ku, kw, elem)


def left_angles(elem: sp.Matrix) -> tuple:
    """Complex eigen-angles in (0, 1/2] of the element on its moving directions (one per
    conjugate pair; -1 eigenvalues paired), from its characteristic polynomial."""
    x = sp.symbols("x")
    out = []
    for fac, mult in sp.factor_list(elem.T.charpoly(x).as_expr())[1]:
        n = next(d for d in range(1, 13) if sp.rem(x ** d - 1, fac, x) == 0)
        if n == 1:
            continue
        ks = [k for k in range(1, n) if sp.gcd(k, n) == 1 and 2 * k <= n]
        assert sp.degree(fac, x) == (1 if n == 2 else 2 * len(ks))
        for k in ks:
            out += [Fr(k, n)] * (mult if n > 2 else 0)
        if n == 2:
            assert mult % 2 == 0
            out += [HALF] * (mult // 2)
    return tuple(sorted(out))


def exact_swap_model(h_root=None, c_pairs=None, w_pairs=None) -> fa.Orbifold:
    """The (g | Z6-II) model in the exact engine. h_root: the left shift in root coordinates of
    the 24 left directions (must be g-fixed and orthogonal to F); None = no shift."""
    m = glued_swap_model(c_pairs, w_pairs)
    co, form = m.coords, m.form
    fl = sp.diag(form[:24, :24], sp.zeros(6, 6))
    fr = sp.diag(sp.zeros(24, 24), -form[24:, 24:])
    gl, gr = co * fl * co.T, co * fr * co.T
    act = co * m.action(1) * form * co.T * m.gram.inv()
    assert all(x.is_integer for x in act), "g does not preserve Gamma"
    if h_root is None:
        h = [Fr(0)] * 28
    else:
        v = sp.Matrix([list(h_root)]).row_join(sp.zeros(1, 6))
        hm = v * form * co.T * m.gram.inv()
        assert (hm * co - v).is_zero_matrix
        h = [Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in hm]
    orb = fa.Orbifold(6, gl, gr, act, h, left_angles(m.element), fa.Z6II_ANGLES, fa.Z6II_V,
                      name="E8^3 swap(1,2)c x w3")
    orb.glued = m
    orb.ambient_left = co[:, :24]
    return orb


# ================================================================ R2141: the 6A shape forces c


def six_a_shapes_for_block_orbit(k: int, rank: int = 8) -> list[tuple[int, int, int]]:
    """R2141. A k-cycle of identical blocks with return map c contributes char. poly. P_c(x^k).
    With 6A = Phi1^8 Phi2^4 Phi3^4 Phi6^2 on 24 dimensions: for k = 2, Phi1(y) -> Phi1 Phi2,
    Phi3(y) -> Phi3 Phi6 (the others give Phi4, Phi12); for k = 3, Phi1(y) -> Phi1 Phi3,
    Phi2(y) -> Phi2 Phi6 (the others give Phi9, Phi18). Returns the admissible (a, b) with
    P_c = Phi1^a Phi3^b (k = 2) or Phi1^a Phi2^b (k = 3) of degree `rank` (8 for E8 blocks, 6 for
    E6), leaving a complement with non-negative exponents: (a, b, degree of the complement).
    For E8 blocks: k = 2 only (4, 2) (c of shape 1^2 3^2); k = 3 none (a <= 4, b <= 2 give
    degree <= 6 < 8). For E6 blocks and k = 3: (4, 2) (c of shape 1^4 2^2)."""
    x, y = sp.symbols("x y")
    six_a = sp.expand((x - 1) ** 2 * (x ** 2 - 1) ** 2 * (x ** 3 - 1) ** 2 * (x ** 6 - 1) ** 2)
    out = []
    second = sp.cyclotomic_poly(3, y) if k == 2 else sp.cyclotomic_poly(2, y)
    deg2 = 2 if k == 2 else 1
    for b in range(9):
        a = rank - deg2 * b
        if a < 0:
            continue
        pc = sp.expand(((y - 1) ** a * second ** b).subs(y, x ** k))
        q, r = sp.div(six_a, pc, x)
        if r != 0:
            continue
        # the complement must be a product of cyclotomics with non-negative exponents
        if all(e > 0 for _, e in sp.factor_list(q)[1]) and sp.Poly(q, x).LC() == 1:
            out.append((a, b, int(sp.degree(q, x))))
    return out


# ======================================================== R2143 / R2144: hypercharge at level k


def ky_ratio(k: int, x2: int, z2: int) -> Fr:
    """R2143. k_Y / k_2 = 2|x|^2 - 7/3 + 2|z|^2 / k for phi_Y = (x, ..., x) + z (x in the block,
    z hidden); |x|^2, |z|^2 even."""
    return Fr(2 * x2) - Fr(7, 3) + Fr(2 * z2, k)


def ky_ratio_ladder(k: int, top: Fr = Fr(12)) -> list[Fr]:
    vals = {ky_ratio(k, x2, z2) for x2 in range(2, 14, 2) for z2 in range(0, 40, 2)}
    return sorted(v for v in vals if v <= top)


def level1_x_vectors(roots=None) -> dict:
    """In E8 with colour (a1, a2) and SU(2) b (orthogonal A2 + A1 inside E8), the norm-2 and norm-4
    vectors x with x.a1 = 0, x.a2 = 1, x.b = 1 (the block part of phi_Y): every norm-2 one gives
    xi = a1 + a2 - x, a root (the X boson); returns counts."""
    roots = roots or e8_roots()
    a1 = roots[0]
    a2 = next(r for r in roots if dot(a1, r) == -1)
    b = next(r for r in roots if dot(a1, r) == 0 and dot(a2, r) == 0)
    rootset = set(roots)
    n2 = [r for r in roots if (dot(r, a1), dot(r, a2), dot(r, b)) == (0, 1, 1)]
    xi_ok = all(tuple(p + q - s for p, q, s in zip(a1, a2, x, strict=True)) in rootset
                for x in n2)
    return {"norm2": len(n2), "xi_roots": xi_ok}


def to_gamma(orb: fa.Orbifold, v24) -> list[Fr]:
    """Gamma coordinates of a left vector given in root coordinates of N (24 entries)."""
    m = orb.glued
    v = sp.Matrix([list(v24)]).row_join(sp.zeros(1, 6))
    hm = v * m.form * m.coords.T * m.gram.inv()
    assert (hm * m.coords - v).is_zero_matrix
    return [Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in hm]


def colour_glue_test(orb: fa.Orbifold, a1, a2) -> dict:
    """R2144. Colour = the diagonal of the A2 (a1, a2) of blocks 1, 2 (level 2). Projects the
    invariant lattice I onto the colour plane and checks whether the projection is the colour
    lattice itself (orthogonal summand: no glue) and whether c3 = (A1 + 2 A2)/3 (A_i = (a_i, a_i))
    lies in the projection (needed for an integral phi_Y)."""
    A1 = to_gamma(orb, list(a1) * 2 + [0] * 8)
    A2_ = to_gamma(orb, list(a2) * 2 + [0] * 8)
    G = orb.gram_l - orb.gram_r
    P = sp.Matrix([A1, A2_])
    gp = P * G * P.T
    basis = orb.I.basis
    proj = basis * G * P.T * gp.inv()          # coefficients of each I basis vector on (A1, A2)
    summand = all(x.is_integer for x in proj)
    c3 = sp.Matrix([[sp.Rational(1, 3), sp.Rational(2, 3)]])
    # c3 in the Z-span of the projected rows (Hermite form of the 2-column matrix)
    den = sp.ilcm(*[sp.Rational(x).q for x in proj])
    h, _, r = _int_row_reduce([[int(x * den) for x in row] for row in proj.tolist()])
    hb = sp.Matrix(h[:r]) / den
    sol = hb.T.solve(c3.T) if r == 2 else None
    sol_ok = sol is not None and all(x.is_integer for x in sol)
    return {"colour_gram": gp, "orthogonal_summand": summand, "c3_in_projection": sol_ok}


# ======================================================== R2146: what a ratio above 5/3 costs

MZ = 91.1876
ALPHA_INV_MZ = (59.02, 29.58, 8.47)      # alpha_1 (GUT normalised), alpha_2, alpha_3 (as R2024)
BETAS = {"SM": (41 / 10, -19 / 6, -7.0), "MSSM": (33 / 5, 1.0, -3.0)}


def y2_meeting_scale(ratio: float, content: str = "MSSM") -> float | None:
    """One loop: the scale M where alpha_Y^-1 = ratio * alpha_2^-1 (k_Y g_Y^2 = k_2 g_2^2), with
    alpha_Y^-1 = (5/3) alpha_1^-1. None if it would lie below M_Z."""
    import math
    b1, b2, _ = BETAS[content]
    ay, a2 = 5 / 3 * ALPHA_INV_MZ[0], ALPHA_INV_MZ[1]
    by = 5 / 3 * b1
    t = (ay - ratio * a2) / (by - ratio * b2)      # alpha^-1(mu) = alpha^-1(MZ) - b t
    if t <= 0:
        return None
    return MZ * math.exp(2 * math.pi * t)


def string_coupling(level: int, alpha_u_inv: float = 24.3) -> tuple[float, float]:
    """(g_string, Kaplunovsky M_string in GeV) for alpha_string = level * alpha_U (R2024)."""
    import math
    g = math.sqrt(4 * math.pi * level / alpha_u_inv)
    return g, g * 5.27e17


# ======================================================== R2145: the swap without the 6A shape


def vacuum_energy(angles) -> Fr:
    """Twist energy sum_i phi_i (1 - phi_i) / 2 of the complex left bosons rotated by phi_i."""
    return sum((Fr(p) * (1 - Fr(p)) / 2 for p in angles), Fr(0))


def c1_shift(kind: str) -> list[Fr]:
    """The two minimal shifts of the c = 1 swap (w3 = Coxeter of A2 + A2), h = lambda/6 with
    lambda in I, lambda^2 = 8 (= 8 mod 12, R2145): 'A' = diag(x) with x a norm-4 vector of E8
    (one Weyl orbit); 'B' = diag(alpha) + z, alpha a root, z a norm-4 vector of the block-3 part of
    I (antidiagonal of the two A2's that carry F)."""
    q = a2_quadruple()
    roots = e8_roots()
    a = roots[0]
    b = next(r for r in roots if dot(a, r) == 0)
    if kind == "A":
        x = [p + s for p, s in zip(a, b, strict=True)]
        return [Fr(t, 6) for t in x] * 2 + [Fr(0)] * 8
    (b1, _), (g1, _) = q[2], q[3]
    z = [s - t for s, t in zip(b1, g1, strict=True)]
    return [Fr(t, 6) for t in a] * 2 + [Fr(t, 6) for t in z]


def c1_model(kind: str) -> fa.Orbifold:
    return exact_swap_model(c1_shift(kind), [], a2_quadruple()[:2])


def gauge_and_chiral_summary(orb: fa.Orbifold, spec: dict) -> dict:
    """Read-out used in the note: norms of the gauge-boson charges (level-2 roots have norm 1),
    rank of the level-2 roots, untwisted fermions charged like level-2 roots per right label, and
    per sector the net chiral states grouped by 2 x (norm of the level-2 component) -- 1 for the
    vector of SO(2n), 7/4 for the 64 of SO(14), 3/2 for the 56 of E7, 0 for singlets."""
    gi = np.array(orb.I.Ginv.tolist(), dtype=float)
    chol = np.linalg.cholesky(gi)

    def euc(ch):
        return np.array([float(t) for t in ch]) @ chol

    gb = fa.gauge_bosons(spec)[0]
    norms = Counter()
    lvl2 = []
    for (ch, _), n in gb.items():
        v = euc(ch)
        nv = round(float(v @ v), 6)
        norms[nv] += n
        if abs(nv - 1) < 1e-9:
            lvl2.append(v)
    roots2 = np.array(lvl2)
    proj = roots2.T @ np.linalg.pinv(roots2.T)
    rootset = {ch for (ch, _), _n in gb.items() if any(ch)}
    adj = Counter()
    for (ch, r, _), n in spec[0].items():
        if r[0] == HALF and ch in rootset and abs(float(euc(ch) @ euc(ch)) - 1) < 1e-9:
            adj[r] += n
    sectors = {}
    for k in range(1, 6):
        fer = Counter()
        for (ch, r, _), n in spec[k].items():
            if r[0] == HALF:
                fer[ch] += n
        tab = Counter()
        for ch, n in fa.net_chiral(fer).items():
            d = proj @ euc(ch)
            tab[round(2 * float(d @ d), 4)] += n
        sectors[k] = dict(tab)
    return {"gauge_norms": dict(norms), "level2_rank": int(np.linalg.matrix_rank(roots2)),
            "level2_roots": len(lvl2), "adjoint_like_fermions": dict(adj), "net": sectors}
