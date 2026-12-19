"""Front A-29: level 3 by a 3-cycle of E6 blocks in N(E6^4) (the 6A shape with c of shape 1^4 2^2).

Author: opus-5.5-high (2026-12-18). Note: notes/front-a-29.md (R2240-...). Issue #605.

Setting as in front_a25 (Gamma_{22,6} glues N ∩ F^perp to the right-moving A2 + D4 lattice through
the spacetime plane F = A2(2); right twist Z6-II), now on N(E6^4) = E6^4 glued by the tetracode.
The left twist is

    g : (x1, x2, x3, x4) -> (x3 u3, x1 u1, x2 u2, x4 w4),

a 3-cycle of the first three E6 blocks with return map c = u1 u2 u3 and w4 on the fourth block,
which carries F. R2141 (front_a25.six_a_shapes_for_block_orbit(3, 6)) forces c of shape 1^4 2^2;
then P_c(x^3) = Phi1^4 Phi3^4 Phi2^2 Phi6^2 and w4 must have shape 1^4 2^2 too.

The tetracode fixes the signs: u_i = eps_i * (Weyl element), with the eps of ``glue_signs``. Two
cases exist (R2240):

* "inner": eps = (1, -1, -1, 1), c in W(E6) of class 2A1 (fixed roots A3), w4 in W(E6);
* "outer": eps = (-1, 1, 1, -1), c = -w with w of class 4A1 (fixed roots D4), w4 = -w'.
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d.front_a25 import left_angles
from strings4d.leech import _int_row_reduce
from strings4d.niemeier_completion import GluedModelNiemeier
from strings4d.niemeier_e6 import E6_CARTAN, simple_reflection
from strings4d.niemeier_glue import GLUE

C6 = np.array(E6_CARTAN.tolist(), dtype=np.int64)
CASES = {"inner": (1, -1, -1, 1), "outer": (-1, 1, 1, -1)}


# ================================================================ R2240: signs and the element


def tetracode() -> set[tuple[int, ...]]:
    rows = [np.array(r) for r in GLUE["E6^4"][1]]
    return {tuple(int(t) for t in (a * rows[0] + b * rows[1]) % 3)
            for a in range(3) for b in range(3)}


def glue_signs() -> list[tuple[int, int, int, int]]:
    """R2240. Signs (eps_1..eps_4) (eps_i = action of u_i on E6*/E6 = Z3) for which the 3-cycle
    1 -> 2 -> 3 -> 1 of the blocks preserves the tetracode."""
    code = tetracode()
    out = []
    for e in itertools.product((1, -1), repeat=4):
        if all(tuple(x % 3 for x in (e[2] * w[2], e[0] * w[0], e[1] * w[1], e[3] * w[3])) in code
               for w in code):
            out.append(e)
    return out


@cache
def weyl_e6() -> np.ndarray:
    """All 51840 elements of W(E6) (root coordinates, rows = images), by breadth-first search."""
    gens = [np.array(simple_reflection(i).tolist(), dtype=np.int64) for i in range(6)]
    seen = {tuple(np.eye(6, dtype=np.int64).ravel())}
    frontier = [np.eye(6, dtype=np.int64)]
    while frontier:
        nxt = []
        for m in frontier:
            for g in gens:
                x = m @ g
                k = tuple(x.ravel())
                if k not in seen:
                    seen.add(k)
                    nxt.append(x)
        frontier = nxt
    return np.array(sorted(seen), dtype=np.int64).reshape(-1, 6, 6)


@cache
def e6_roots() -> tuple[tuple[int, ...], ...]:
    out = []
    for v in itertools.product(range(-3, 4), repeat=6):
        a = np.array(v)
        if a @ C6 @ a == 2:
            out.append(v)
    assert len(out) == 72
    return tuple(out)


def _charpoly_1422(m: np.ndarray) -> bool:
    want = np.poly([1, 1, 1, 1, -1, -1])
    return np.allclose(np.poly(m.astype(float)), want, atol=1e-6)


def shape_1422(sign: int) -> list[np.ndarray]:
    """Elements sign * w (w in W(E6)) with characteristic polynomial (x - 1)^4 (x + 1)^2:
    270 (class 2A1) for sign +1, 45 (-4A1) for sign -1."""
    return [sign * w for w in weyl_e6() if _charpoly_1422(sign * w)]


def fixed_roots(m: np.ndarray) -> list[tuple[int, ...]]:
    return [r for r in e6_roots() if (np.array(r) @ m == np.array(r)).all()]


def fixed_lattice(m: np.ndarray) -> sp.Matrix:
    """Basis (rows, root coordinates) of the saturated sublattice {x in E6 : x m = x}."""
    from sympy.matrices.normalforms import smith_normal_decomp
    ns = (sp.Matrix(m.tolist()) - sp.eye(6)).T.nullspace()
    b = sp.Matrix.hstack(*ns).T
    b = b * sp.ilcm(*[sp.Rational(x).q for x in b])
    _, _, v = smith_normal_decomp(b, domain=sp.ZZ)
    return v.inv()[:b.rows, :]


def a2_2_in(m: np.ndarray) -> tuple[sp.Matrix, sp.Matrix] | None:
    """An A2(2) pair (norm 4, product -2) in the fixed lattice of m, or None."""
    fb = fixed_lattice(m)
    r = fb.rows
    vecs = []
    for co in itertools.product(range(-2, 3), repeat=r):
        if any(co):
            x = sp.Matrix([list(co)]) * fb
            if (x * E6_CARTAN * x.T)[0] == 4:
                vecs.append(x)
    for i, x in enumerate(vecs):
        for y in vecs[i + 1:]:
            if (x * E6_CARTAN * y.T)[0] == -2:
                return x, y
    return None


def cycle_element(case: str, c_index: int = 0, w_index: int = 0):
    """(element 24 x 24, ku, kw, c) for the 3-cycle of `case`: u1 = eps1, u2 = eps2,
    u3 = eps1 eps2 c (so u1 u2 u3 = c); w4 = the w_index-th element of shape 1^4 2^2 with sign
    eps4 whose fixed lattice contains an A2(2) = F."""
    e1, e2, e3, e4 = CASES[case]
    cs = shape_1422(e1 * e2 * e3)
    c = cs[c_index]
    found = []
    for w in shape_1422(e4):
        f = a2_2_in(w)
        if f is not None:
            found.append((w, f))
            if len(found) > w_index:
                break
    w4, (fu, fw) = found[w_index]
    u = [sp.Matrix((e1 * np.eye(6, dtype=np.int64)).tolist()),
         sp.Matrix((e2 * np.eye(6, dtype=np.int64)).tolist()),
         sp.Matrix((e1 * e2 * c).tolist())]
    z = sp.zeros(6, 6)
    elem = sp.Matrix(sp.BlockMatrix([[z, u[0], z, z], [z, z, u[1], z], [u[2], z, z, z],
                                     [z, z, z, sp.Matrix(w4.tolist())]]))
    ku = sp.zeros(1, 18).row_join(fu)
    kw = sp.zeros(1, 18).row_join(fw)
    return elem, ku, kw, c


def char_poly_6a(elem: sp.Matrix) -> bool:
    x = sp.symbols("x")
    want = sp.expand((x - 1) ** 2 * (x ** 2 - 1) ** 2 * (x ** 3 - 1) ** 2 * (x ** 6 - 1) ** 2)
    return sp.expand(elem.T.charpoly(x).as_expr() - want) == 0


def exact_cycle_model(case: str, h_root=None, c_index: int = 0, w_index: int = 0) -> fa.Orbifold:
    """The (g | Z6-II) model in the exact engine of front_a3. h_root: left shift in root
    coordinates of the 24 left directions (g-fixed, orthogonal to F); None = no shift."""
    elem, ku, kw, _ = cycle_element(case, c_index, w_index)
    m = GluedModelNiemeier("E6^4", ku, kw, elem)
    co, form = m.coords, m.form
    fl = sp.diag(form[:24, :24], sp.zeros(6, 6))
    fr = sp.diag(sp.zeros(24, 24), -form[24:, 24:])
    gl, gr = co * fl * co.T, co * fr * co.T
    act = co * m.action(1) * form * co.T * m.gram.inv()
    assert all(x.is_integer for x in act), "g does not preserve Gamma"
    orb_h = [Fr(0)] * 28
    if h_root is not None:
        orb_h = to_gamma_m(m, h_root)
    orb = fa.Orbifold(6, gl, gr, act, orb_h, left_angles(elem), fa.Z6II_ANGLES, fa.Z6II_V,
                      name=f"E6^4 3-cycle ({case})")
    orb.glued = m
    return orb


def lift_obstruction(orb: fa.Orbifold) -> tuple[list[int], list[Fr]]:
    """R2242. f(p) = p . g^3 p mod 2 on Gamma (linear mod 2, g-invariant). Returns (m, lam):
    the I coordinates m in {0, 1} and the Gamma coordinates of lam' = sum m_j b_j in I with
    lam' . p = f(p) mod 2 for every p. lam' = 0 iff the standard lift has order 6."""
    G = orb.gram_l - orb.gram_r
    g3 = orb.A ** 3
    f = np.array([int((g3 * G)[i, i]) % 2 for i in range(G.rows)])
    B = orb.I.basis
    M = np.array((G * B.T).tolist(), dtype=np.int64) % 2
    sols = [m for m in itertools.product((0, 1), repeat=B.rows)
            if ((M @ np.array(m)) % 2 == f).all()]
    assert len(sols) == 1
    m = list(sols[0])
    lam = sp.Matrix([m]) * B
    return m, [Fr(int(x)) for x in lam]


def lift_characters(orb: fa.Orbifold) -> dict[int, list[int]]:
    """R2242. The standard lift of g on the lattice states, from an explicit cocycle.
    eps(a, b) = (-1)^(a E b) with E the upper triangle of the Gram G (diagonal G_ii / 2); the lift
    g-hat e^a = eta(a) e^(g a) needs q(a + b) - q(a) - q(b) = a D b mod 2 with D = A E A^T + E
    (A = rotation, rows = images); q(a) = sum_(i<j) D_ij a_i a_j + c . a, with c fixed by
    q = 0 on I (standard lift). Then g-hat^d e^p = (-1)^(s_d(p)) e^p on the g^d-invariant lattice,
    s_d(p) = sum_(j<d) q(p A^j). Returns {d: [s_d(b_k)]} on each lattice basis (checked linear)."""
    G = np.array((orb.gram_l - orb.gram_r).tolist(), dtype=np.int64)
    A = np.array(orb.A.tolist(), dtype=np.int64)
    n = G.shape[0]
    E = np.triu(G, 1) + np.diag(np.diag(G) // 2)
    D = (A @ E @ A.T + E) % 2
    assert (D == D.T).all() and not np.diag(D).any()
    U = np.triu(D, 1)

    def q0(a):
        return int(a @ U @ a) % 2

    B1 = np.array(orb.I.basis.tolist(), dtype=np.int64)
    rhs = np.array([q0(b) for b in B1]) % 2
    # solve c . b_k = q0(b_k) mod 2 (B1 has rank r; brute force over a GF(2) row reduction)
    M = np.concatenate([B1 % 2, rhs[:, None]], axis=1)
    rows, piv = [], []
    for r_ in M:
        r_ = r_.copy()
        for pr, pc in zip(rows, piv, strict=True):
            if r_[pc]:
                r_ = (r_ + pr) % 2
        nz = np.nonzero(r_[:n])[0]
        if len(nz) == 0:
            assert r_[n] == 0
            continue
        pc = nz[0]
        for k, pr in enumerate(rows):
            if pr[pc]:
                rows[k] = (pr + r_) % 2
        rows.append(r_)
        piv.append(pc)
    c = np.zeros(n, dtype=np.int64)
    for pr, pc in zip(rows, piv, strict=True):
        c[pc] = pr[n]

    def q(a):
        return (q0(a) + int(c @ a)) % 2

    assert all(q(b) == 0 for b in B1)
    out = {}
    rng = np.random.default_rng(1)
    for d, lat in orb.lats.items():
        Bd = np.array(lat.basis.tolist(), dtype=np.int64)
        Ap = [np.linalg.matrix_power(A, j) for j in range(d)]

        def s(a, Ap=Ap):
            return sum(q(a @ m) for m in Ap) % 2

        vals = [s(b) for b in Bd]
        for _ in range(40):                      # linearity check on random combinations
            co = rng.integers(-2, 3, size=len(Bd))
            assert s(co @ Bd) == int(co @ np.array(vals)) % 2
        out[d] = vals
    return out


def shifted(orb: fa.Orbifold, mu_i, name: str = "") -> fa.Orbifold:
    """The model with the lift characters of R2242 and the shift h = lam/12 + mu/6 (mu in I, in I
    coordinates mu_i; lam from lift_obstruction), so that the lifted g has order 6."""
    _, lam = lift_obstruction(orb)
    mu = sp.Matrix([list(mu_i)]) * orb.I.basis
    h = [Fr(lam[i], 12) + Fr(int(mu[i]), 6) for i in range(len(lam))]
    out = fa.Orbifold(6, orb.gram_l, orb.gram_r, orb.A, h, orb.phiL, orb.phiR, orb.v,
                      name=name or f"{orb.name} mu={tuple(mu_i)}")
    chars = lift_characters(out)
    out.lift_z = {d: [Fr(v, 2) for v in vals] for d, vals in chars.items() if any(vals)}
    out.glued = orb.glued
    return out


def level_matching_scan(orb: fa.Orbifold) -> dict:
    """R2243. For every mu in I/6I (46656 classes) and d = 1, 2, 3: the g^d-sector momenta lie in
    Lambda_d* + nu_d with nu_d = d h + kappa_d (kappa_d the lift character, dual coordinates
    s_d / 2). T^(6/d) invariance of Z(d, 0) needs (6/d)(gamma^2/2 + gamma . nu_d) in Z for all
    gamma in Lambda_d* (linear part) and (6/d) nu_d^2 / 2 in Z (vacuum part; the unshifted
    oscillator vacua already match, as for 6A). Returns the number of classes passing each."""
    _, lam = lift_obstruction(orb)
    chars = lift_characters(orb)
    h0 = [Fr(x, 12) for x in lam]
    mus = np.array(list(itertools.product(range(6), repeat=orb.I.r)), dtype=float)
    lin_ok = np.ones(len(mus), bool)
    vac_ok = np.ones(len(mus), bool)
    for d in (1, 2, 3):
        lat = orb.lats[d]
        gi = np.array([[float(x) for x in row] for row in lat.Ginv_fr])

        def dual(hv, lat=lat, d=d):
            y = lat.coords([d * x for x in hv])
            return [sum(y[i] * int(lat.G[i, j]) for i in range(lat.r)) for j in range(lat.r)]

        z0 = np.array([float(x) for x in dual(h0)]) + np.array(chars[d], float) / 2
        cols = np.array([[float(x) for x in dual([Fr(int(t), 6) for t in orb.I.basis.row(j)])]
                         for j in range(orb.I.r)])
        Z = z0[None, :] + mus @ cols
        Y = Z @ gi
        K = lat.reps.astype(float)
        g2 = np.einsum("ki,ij,kj->k", K, gi, K)
        vals = (6 / d) * (g2[None, :] / 2 + Y @ K.T)
        lin_ok &= np.abs(vals - np.round(vals)).max(1) < 1e-7
        vac = (6 / d) * (Z * Y).sum(1) / 2
        vac_ok &= np.abs(vac - np.round(vac)) < 1e-7
    return {"classes": len(mus), "linear": int(lin_ok.sum()), "both": int((lin_ok & vac_ok).sum()),
            "good": [tuple(int(x) for x in m) for m in mus[lin_ok & vac_ok][:5]]}


def to_gamma_m(m: GluedModelNiemeier, v24) -> list[Fr]:
    v = sp.Matrix([list(v24)]).row_join(sp.zeros(1, 6))
    hm = v * m.form * m.coords.T * m.gram.inv()
    assert (hm * m.coords - v).is_zero_matrix
    return [Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in hm]


# ================================================================ R2241: the colour glue test


def diagonal(case: str, a, c_index: int = 0) -> list[int]:
    """The g-invariant diagonal vector (a, a u1, a u1 u2, 0) of a c-fixed vector a."""
    e1, e2, _, _ = CASES[case]
    a = list(a)
    return a + [e1 * t for t in a] + [e1 * e2 * t for t in a] + [0] * 6


def colour_pairs(c: np.ndarray) -> list[tuple[tuple, tuple]]:
    """All A2 simple-root pairs (a1, a2), a1 . a2 = -1, among the c-fixed roots."""
    fr = fixed_roots(c)
    return [(a, b) for a in fr for b in fr if np.array(a) @ C6 @ np.array(b) == -1]


def colour_glue_test(orb: fa.Orbifold, case: str, a1, a2) -> dict:
    """As front_a25.colour_glue_test, for the level-3 diagonal colour (A1, A2): projects the
    invariant lattice I onto the colour plane; orthogonal summand? and is c3 = (A1 + 2 A2)/3 in
    the projection (needed for integral colourless charges, R2144)?"""
    m = orb.glued
    A1 = to_gamma_m(m, diagonal(case, a1))
    A2_ = to_gamma_m(m, diagonal(case, a2))
    G = orb.gram_l - orb.gram_r
    P = sp.Matrix([A1, A2_])
    gp = P * G * P.T
    proj = orb.I.basis * G * P.T * gp.inv()
    summand = all(x.is_integer for x in proj)
    den = sp.ilcm(*[sp.Rational(x).q for x in proj])
    h, _, r = _int_row_reduce([[int(x * den) for x in row] for row in proj.tolist()])
    hb = sp.Matrix(h[:r]) / den
    ok = False
    if r == 2:
        sol = hb.T.solve(sp.Matrix([sp.Rational(1, 3), sp.Rational(2, 3)]))
        ok = all(x.is_integer for x in sol)
    return {"colour_gram": gp, "orthogonal_summand": summand, "c3_in_projection": ok,
            "projection_index": sp.Abs((hb * hb.T).det()) if r == 2 else None}


def summary_counts(orb: fa.Orbifold) -> dict:
    return {d: (lat.r, lat.signature, lat.det) for d, lat in orb.lats.items()}


# ================================================================ R2243-R2246: the inner model

GOOD_MU = (0, 1, 0, 0, 1, 0)          # a level-matched shift class (I coordinates), R2243
HIDDEN = 2                            # I basis: 2 hidden (block 4) then 4 visible (the orbit)


def inner_model(mu=GOOD_MU) -> fa.Orbifold:
    return shifted(exact_cycle_model("inner"), mu)


def charge_of(orb: fa.Orbifold, v24) -> tuple[Fr, ...]:
    """I-dual charges (p . b_j) of the left lattice vector v24 (root coordinates)."""
    m = orb.glued
    v = sp.Matrix([list(v24)]).row_join(sp.zeros(1, 6))
    amb = orb.I.basis * m.coords
    return tuple(Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in v * m.form * amb.T)


def restricted_27(orb: fa.Orbifold) -> tuple[Counter, Counter]:
    """Visible charges of the 27 and 27bar of the first E6 block (weights restricted to the
    c-fixed Cartan: (w + c w)/2 seen through the diagonal), as multisets."""
    from strings4d.niemeier_e6 import OMEGA1
    w1 = np.array([sp.Rational(x) for x in OMEGA1], dtype=object)
    orbit = {tuple(w1 @ w) for w in weyl_e6()}
    assert len(orbit) == 27
    s, sb = Counter(), Counter()
    for w in orbit:
        s[charge_of(orb, list(w) + [0] * 18)[HIDDEN:]] += 1
        sb[charge_of(orb, [-x for x in w] + [0] * 18)[HIDDEN:]] += 1
    return s, sb


def net_units(spec: dict) -> dict:
    """{(sector, hidden charge): Counter(visible charge)} of the net chiral helicity +1/2
    fermions (vector-like (q, -q) pairs removed within each sector)."""
    out: dict = {}
    for k, st in spec.items():
        fer = Counter()
        for (ch, r, _), n in st.items():
            if r[0] == Fr(1, 2):
                fer[ch] += n
        for ch, n in fa.net_chiral(fer).items():
            out.setdefault((k, ch[:HIDDEN]), Counter())[ch[HIDDEN:]] += n
    return out


def family_reading(orb: fa.Orbifold, spec: dict) -> dict:
    """R2245. Reads the net chiral spectrum of the inner model in SU(6) x SU(2) terms through
    restricted weights: per (sector, hidden charge) the number of copies and the unit multiset;
    'conj15' = the sector whose unit is the conjugate of (27 minus a 12-dim unit inside the 27)
    (so that unit is (6bar, 2) and the other is 15bar); 'six' = 6-dim units equal to a subset of
    the 27bar shifted by a doublet weight (+-1/2 of an SU(2) root, from the 2-dim units)."""
    import math
    s27, s27b = restricted_27(orb)
    units = net_units(spec)
    rows = []
    for key, c in units.items():
        g = math.gcd(*c.values())
        unit = Counter({w: n // g for w, n in c.items()})
        rows.append((key, g, unit))
    out = {"rows": [(k, g, sum(u.values())) for k, g, u in rows]}
    twelve = [(k, g, u) for k, g, u in rows if sum(u.values()) == 12 and all(
        s27[w] >= n for w, n in u.items())]
    fifteen = [(k, g, u) for k, g, u in rows if sum(u.values()) == 15]
    out["six_bar_two"] = [(k, g) for k, g, _ in twelve]
    out["fifteen_bar"] = []
    for _, _, u12 in twelve:
        rest = s27.copy()
        rest.subtract(u12)
        conj = Counter({tuple(-x for x in w): n for w, n in (+rest).items()})
        out["fifteen_bar"] += [(k, g) for k, g, u in fifteen if u == conj]
    doublet = set()
    for _, _, u in rows:
        if sum(u.values()) == 2 and len(u) == 2:
            doublet |= {w for w in u}
    halves = {tuple(x / 3 for x in w) for w in doublet}          # +-3/2 -> +-1/2
    out["six"] = []
    for k, g, u in rows:
        if sum(u.values()) != 6:
            continue
        for d in halves:
            if all(s27b[tuple(a - b for a, b in zip(w, d, strict=True))] >= n
                   for w, n in u.items()):
                out["six"].append((k, g))
                break
    n15 = sum(g for _, g in out["fifteen_bar"])
    n62 = sum(g for _, g in out["six_bar_two"])
    n6 = sum(g for _, g in out["six"])
    out["counts"] = {"15bar": n15, "(6bar,2)": n62, "6": n6}
    # SU(6) cubic anomaly: A(15bar) = -2, A(6bar) = -1 (x2 for the doublet), A(6) = +1
    out["su6_anomaly"] = -2 * n15 - 2 * n62 + n6
    # SU(5) < SU(6): 15bar = 10bar + 5bar, 6bar = 5bar + 1, 6 = 5 + 1
    out["net_10bar"] = n15
    out["net_5"] = n6 - n15 - 2 * n62
    return out


def adjoint_count(orb: fa.Orbifold, spec: dict) -> dict:
    """R2246. Untwisted helicity +1/2 states that are not gauginos (r.v not integral), per
    right-moving label r: (number with a gauge-root charge, number neutral). In the plane whose
    left eigenvalue is a cube root of unity the 3-cycle gives the eigenspace sigma = omega of
    e6 + e6 + e6, isomorphic to the fixed algebra itself: a full adjoint (38 = 32 + 6)."""
    gb = fa.gauge_bosons(spec)[0]
    roots = {ch for (ch, _), _n in gb.items() if any(ch)}
    out: dict = {}
    for (ch, r, _), n in spec[0].items():
        if r[0] != Fr(1, 2):
            continue
        if sum(a * b for a, b in zip(r, orb.v, strict=True)).denominator == 1:
            continue
        a, b = out.get(r, (0, 0))
        if ch in roots:
            a += n
        elif not any(ch):
            b += n
        out[r] = (a, b)
    return out


def gauge_norm_counts(orb: fa.Orbifold, spec: dict) -> Counter:
    gb = fa.gauge_bosons(spec)
    gi = orb.I.Ginv
    out = Counter()
    for c in gb.values():
        for (ch, pl2), n in c.items():
            q = sp.Matrix([list(ch)])
            nrm = sp.Rational((q * gi * q.T)[0])
            out[(Fr(int(nrm.p), int(nrm.q)), pl2)] += n
    return out
