"""R345-R349: 6A x Z6-I against 6A x Z6-II -- massless spectra, gauge groups, chirality.

Author: opus-5.5-high (2026-12-16). Note: notes/core-16.md. Only the primes 2 and 3.

The two rootless 4D models with the 6A = 1^2 2^2 3^2 6^2 left block (core-13, R341):

* 6A x Z6-II (R302; core_twelve): v = (1/6, 1/3, -1/2); B1 = (6, 0) rigid, B2 = (4, 2),
  B3 = (8, 2), B6 = (4, 2).
* 6A x Z6-I (R341; core_thirteen.SIX_A_Z6I): v = (1/6, 1/6, -1/3); B1 = (6, 0) and B2 = (4, 0)
  both rigid, B3 = (8, 2) with the -1/3 plane, B6 = (4, 4) with the two 1/6 planes.

The machinery is that of core_twelve (weight-resolved modular traces, direct counts N0, the
Gepner current algebra). `instance()` loads a second, independent copy of the core_twelve
module (its own caches) and sets its twist data to Z6-I: the fermion vector V, the right plane
angles, the block choice, and RIGID = (B1, B2). Two things are new in Z6-I and are added here:

1. B2 is rigid (purely left at every point of the moduli space), so the twisted sectors theta^2
   and theta^4, whose fixed lattice is Gamma ∩ (B1 + B2), have massless momenta with a B2
   component at a generic point. g maps p = p1 + p2 to p1 - p2, so these come in pairs and half
   of N0 survives (the traces Z(k, l) with gcd(k, l, 6) = 1 do not see them).
2. The rigid lattice R = Gamma ∩ (B1 + B2) has roots (A2 + A2, mixed between B1 and B2) that g
   exchanges: a generic-point gauge algebra larger than u(1)^6.

Conventions as core_twelve: lattice vectors are rows, g acts by x -> x g; left-handed fermions
have r_0 = -1/2; U(1) charges q_a = p . e_a in the B1 atom basis.
"""

from __future__ import annotations

import importlib.util
import itertools
import math
from collections import Counter
from fractions import Fraction
from functools import cache

import sympy as sp

from strings4d import core_twelve as z6ii
from strings4d.core_thirteen import Z6I_REALIZED

F = Fraction
KEY = (2, 2, 2, 2)
V_Z6I = (F(0), F(1, 6), F(1, 6), F(-1, 3))  # light-cone fermion first; B6, B6, B3 planes
RIGHT_Z6I = [F(1, 6), F(1, 6), F(-1, 3)]
HALF = F(1, 2)


# ------------------------------------------------------------------ the Z6-I instance


def _fresh_core_twelve():
    spec = importlib.util.find_spec("strings4d.core_twelve")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@cache
def instance(point: str = "generic"):
    """A private copy of core_twelve set to 6A x Z6-I. point = 'generic': the 'planes' of the
    copy are all of B3 and B6, so that its Gamma_L is the rigid lattice R = Gamma ∩ (B1 + B2),
    the left lattice at a generic point (the generic gauge algebra). point = 'A' or 'B': the
    right planes are a D4(-1) in B6 (B6_D4_POINTS) plus the A2(-1) atom of B3, the two kinds of
    maximal-symmetry point we found (there is no A2(-1)^3 Gepner point, `b6_has_no_a2_pair`)."""
    mod = _fresh_core_twelve()
    mod.TWIST = "Z6I"
    mod.RIGID = ("B1", "B2")
    mod.V = V_Z6I
    mod.RIGHT_BOSONS = list(RIGHT_Z6I)
    mod._choice = lambda key: Z6I_REALIZED[key][0]
    base_n0 = mod.n0

    def n0(k: int, key: tuple = KEY) -> dict:
        out = dict(base_n0(k, key))
        for x, val in rigid_extra_n0(k, key).items():
            out[x] = out.get(x, 0) + val
        return out

    mod.n0 = n0
    if point == "generic":
        mod.gepner_planes = cache(lambda key=KEY: _right_block_rows(mod, key))
    else:
        mod.gepner_planes = cache(lambda key=KEY: _enhanced_planes(mod, point, key))
    return mod


def _right_block_rows(mod, key: tuple = KEY) -> sp.Matrix:
    """Gamma-coordinate rows spanning the B3 + B6 blocks (all non-rigid directions)."""
    mb = mod.model_basis(key)
    n = mb["basis"].shape[0]
    rows = []
    for b in ("B3", "B6"):
        o, s = mb["offsets"][b], mb["sizes"][b]
        for i in range(s):
            x = [0] * n
            x[o + i] = 1
            rows.append(x)
    return sp.Matrix(rows) * mb["basis"].inv()


# --------------------------------------------- rigid B2 momenta in theta^2, theta^4 (new)


@cache
def rigid_momenta(k: int, key: tuple = KEY, max_h: F = HALF) -> list[tuple]:
    """Momenta of the g^k sector massless at every point because they lie in the rigid part:
    p in I_k* (I_k = Gamma ∩ ker(g^k - 1)) with zero component in B3 and B6 and a nonzero B2
    component, p^2/2 <= max_h. Returned as (B1 factor coordinates of p1, B2 coordinates, h)."""
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import lll_gram, short_vectors_exact

    mod = instance()
    mb = mod.model_basis(key)
    gm, r = mb["gram"], mb["g"]
    n = gm.shape[0]
    ik = integer_kernel(r**k - sp.eye(n))
    gi = ik * gm * ik.T
    dual = gi.inv() * ik
    blockc_dual = dual * mb["basis"]
    o3 = mb["offsets"]["B3"]
    cons = blockc_dual[:, o3:]  # p = c . dual must have zero B3, B6 block coordinates
    if all(x == 0 for x in cons):
        kern = sp.eye(dual.shape[0])
    else:
        den = 1
        for v in cons:
            den = math.lcm(den, sp.Rational(v).q)
        kern = integer_kernel(cons * den)
    basis = kern * dual
    if basis.shape[0] == 0:
        return []
    gram = basis * gm * basis.T
    t, red = lll_gram([[F(str(x)) for x in row] for row in gram.tolist()])
    tb = sp.Matrix(t) * basis
    n1, n2 = mb["sizes"]["B1"], mb["sizes"]["B2"]
    out = []
    for v in short_vectors_exact(red, 2 * max_h):
        if not any(v):
            continue
        p = sp.Matrix([v]) * tb
        bc = p * mb["basis"]
        x2 = tuple(F(int(sp.Rational(a).p), int(sp.Rational(a).q)) for a in bc[n1:n1 + n2])
        if not any(x2):
            continue  # B1 only: counted by core_twelve.sector_b1_momenta
        x1 = bc[:n1]
        parts, o = [], 0
        for g1 in mod.b1_factors(key):
            m = g1.shape[0]
            parts.append(tuple(F(int(sp.Rational(a).p), int(sp.Rational(a).q))
                               for a in x1[o:o + m]))
            o += m
        h = (p * gm * p.T)[0] / 2
        out.append((tuple(parts), x2, F(int(sp.Rational(h).p), int(sp.Rational(h).q))))
    return out


def rigid_extra_n0(k: int, key: tuple = KEY) -> dict[tuple, int]:
    """Signed N0 contribution, by (p1, r), of the rigid momenta with a B2 component (Z6-I)."""
    from strings4d.core_h4 import vacuum
    from strings4d.core_nine import frame_of_key

    mod = instance()
    if k % 6 == 0:
        return {}
    d = mod.model(key)["checks"]["D"][k - 1]
    ev = vacuum(frame_of_key(key), k)
    lf = mod.left_fock(k)
    rs = mod.right_states(k)
    out: dict = {}
    for xs, _, h in rigid_momenta(k, key):
        nl = lf.get(-ev - h, 0)
        if not nl:
            continue
        for r, nr in rs.items():
            sgn = -1 if r[0].denominator == 2 else 1
            out[(xs, r)] = out.get((xs, r), 0) + sgn * d * nl * nr
    return out


# ------------------------------------- the Z6-I points of maximal symmetry (no A2(-1)^3)


def b6_has_no_a2_pair(key: tuple = KEY) -> dict:
    """B6 = Gamma ∩ (B6 block)_Q is the block A2(-2)^2 + D4 itself (same determinant, 576), and
    its Gram matrix has rank 2 mod 2. A sublattice N with Gram M G M^T has rank_F2 <= 2, but
    A2(-1)^2 has odd determinant 9 (rank 4 mod 2): B6 contains no two orthogonal A2(-1), so the
    two right planes of B6 can never both be SU(3)_1 tori (no A2(-1)^3 Gepner point for Z6-I).
    The g-stable D4(-1) (det 4) is not excluded and exists (B6_D4_POINTS)."""
    from strings4d.core_nine import assemble
    from strings4d.lattice_lift import integer_kernel

    mod = instance()
    mb = mod.model_basis(key)
    gm, basis = mb["gram"], mb["basis"]
    n = gm.shape[0]
    o6, s6 = mb["offsets"]["B6"], mb["sizes"]["B6"]
    cols = [i for i in range(n) if not o6 <= i < o6 + s6]
    sub = basis[:, cols]
    den = 1
    for v in sub:
        den = math.lcm(den, sp.Rational(v).q)
    k6 = integer_kernel(sub * den)
    sat_det = int((k6 * gm * k6.T).det())
    gb6 = assemble({"B6": Z6I_REALIZED[key][0]["B6"]})["B6"][0]
    mod2 = sp.Matrix(gb6.tolist()).applyfunc(lambda x: x % 2)
    rank2 = _rank_mod2(mod2)
    return {"saturation_det": sat_det, "block_det": int(gb6.det()), "rank_mod_2": rank2,
            "no_a2_pair": sat_det == int(gb6.det()) and rank2 < 4}


def _rank_mod2(m: sp.Matrix) -> int:
    rows = [[int(x) % 2 for x in row] for row in m.tolist()]
    rank, col = 0, 0
    ncol = len(rows[0])
    while rank < len(rows) and col < ncol:
        piv = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if piv is None:
            col += 1
            continue
        rows[rank], rows[piv] = rows[piv], rows[rank]
        for i in range(len(rows)):
            if i != rank and rows[i][col]:
                rows[i] = [(a + b) % 2 for a, b in zip(rows[i], rows[rank], strict=True)]
        rank += 1
        col += 1
    return rank


# Two g-stable D4(-1) in the B6 block (block atom coordinates; rows u, ug, u', u'g), found by
# enumerating the norm -2 vectors of majorant norm <= 16 (5616 distinct D4(-1) planes; a sample of
# 8 gave only these two kinds of Gamma_L).
B6_D4_POINTS = {
    "A": [[-1, -1, -1, -1, -2, -1, -2, -2], [0, -1, 0, -1, -1, -2, 0, -2],
          [0, -1, -1, -1, -2, -2, -1, -2], [1, 0, 0, -1, 0, -2, 1, -1]],
    "B": [[1, 0, -1, -1, -1, -1, 1, -1], [1, 1, 0, -1, 0, -1, 2, 1],
          [0, 1, -1, -1, -1, -2, 1, 0], [-1, 0, 0, -1, 1, -1, 1, 1]],
}


def _enhanced_planes(mod, point: str, key: tuple = KEY) -> sp.Matrix:
    """Gamma-coordinate rows spanning the right six-plane at point A or B: the D4(-1) of B6 and
    the A2(-1) of B3 (core_twelve.a2_in_block)."""
    mb = mod.model_basis(key)
    n = mb["basis"].shape[0]
    _, uw = mod.a2_in_block("B3", key)
    rows = []
    for blk, vecs in (("B6", B6_D4_POINTS[point]), ("B3", uw.tolist())):
        o = mb["offsets"][blk]
        for v in vecs:
            x = [0] * n
            for i, a in enumerate(v):
                x[o + i] = int(a)
            rows.append(x)
    out = sp.Matrix(rows) * mb["basis"].inv()
    assert all(v.is_integer for v in out)
    return out


def d4_point_check(point: str, key: tuple = KEY) -> dict:
    """The B6 rows of a point span a g-stable, negative-definite D4(-1): Gram = -(D4 Gram) in
    the basis (u, ug, u', u'g), with g acting inside the span."""
    from strings4d.core_nine import assemble

    gs, rs = assemble({"B6": Z6I_REALIZED[key][0]["B6"]})["B6"]
    m = sp.Matrix(B6_D4_POINTS[point])
    gram = m * gs * m.T
    img = m * rs
    coef = img * m.T * (m * m.T).inv()
    stable = all(v.is_integer for v in coef) and coef * m == img
    return {"det": int(gram.det()), "negative": all(x < 0 for x in gram.eigenvals()),
            "norms": [gram[i, i] for i in range(4)], "g_stable": bool(stable)}


def point_summary(point: str, key: tuple = KEY) -> dict:
    """Gauge algebra and massless counts at an enhanced point of 6A x Z6-I."""
    mod = instance(point)
    gr = mod.gepner_roots(key)
    ga = mod.gauge_algebra(key)
    u = mod.untwisted_gepner_counts(key)
    extra = Counter()
    for (_, r), n in mod.gepner_twisted_extra(3, key).items():
        extra[r[0]] += n
    untw = u["chiral_1"] + u["chiral_2"] + u["chiral_3"]
    gen = generic_totals(key)
    return {"det": gr["det"], "roots": gr["components"], "dim": ga["dim"], "rank": ga["rank"],
            "components": sorted(ga["components"]), "u1": ga["u1"], "vectors": u["vectors"],
            "untwisted_chiral": untw, "theta3_extra": -extra[F(-1, 2)],
            "extra_23_4": (mod.gepner_twisted_extra(2, key), mod.gepner_twisted_extra(4, key)),
            "chiral_total": untw + gen["twisted_chiral"] - extra[F(-1, 2)],
            "E1_self_conjugate": mod.untwisted_weights(1, key)["self_conjugate"],
            "E3_self_conjugate": mod.untwisted_weights(3, key)["self_conjugate"]}


# ------------------------------------------- generic point: su(3) + u(1)^4 and its matter


@cache
def su3_simple_roots(key: tuple = KEY) -> tuple[sp.Matrix, list[sp.Matrix]]:
    """B1 parts p1 of the roots p = p1 + p2 of the rigid lattice R (A2 + A2, exchanged by g:
    gp = p1 - p2). The p1 form an A2 root system with p1^2 = 1 (the diagonal su(3), level 2).
    Returns (B1 Gram, two simple roots as B1 atom-coordinate rows)."""
    g = instance("generic")
    mb = g.model_basis(key)
    n1 = mb["sizes"]["B1"]
    gb1 = g.b1_gram(key)
    p1s = []
    for a in g.gepner_roots(key)["roots"]:
        x1 = (sp.Matrix([a]) * mb["basis"])[:, :n1]
        if x1 not in p1s:
            p1s.append(x1)
    assert len(p1s) == 6 and all((x * gb1 * x.T)[0] == 1 for x in p1s)
    a1 = p1s[0]
    a2 = next(x for x in p1s if (a1 * gb1 * x.T)[0] == F(-1, 2))
    return gb1, [a1, a2]


def su3_weight(q: tuple, key: tuple = KEY) -> tuple[tuple[int, int], tuple]:
    """Dynkin labels (2 w.a_i / a_i^2) of a U(1)^6 charge vector q (q_a = p . e_a in the B1 atom
    basis), and the projection of p orthogonal to the su(3) Cartan (the u(1)^4 charge, as
    exact B1 coordinates)."""
    gb1, simple = su3_simple_roots(key)
    x = sp.Matrix([list(q)]) * gb1.inv()  # p in B1 atom coordinates
    labels = tuple(int(2 * (x * gb1 * a.T)[0]) for a in simple)
    for lab, a in zip(labels, simple, strict=True):
        assert 2 * (x * gb1 * a.T)[0] == lab
    # orthogonal projection onto the complement of span(simple)
    s = sp.Matrix.vstack(*simple)
    m = s * gb1 * s.T
    coef = (x * gb1 * s.T) * m.inv()
    perp = x - coef * s
    return labels, tuple(F(int(sp.Rational(v).p), int(sp.Rational(v).q)) for v in perp)


FUND = [(1, 0), (-1, 1), (0, -1)]


def _sym(n: int, weights) -> Counter:
    out = Counter()
    for combo in itertools.combinations_with_replacement(range(3), n):
        w = (sum(weights[i][0] for i in combo), sum(weights[i][1] for i in combo))
        out[w] += 1
    return out


def _tensor(a: Counter, b: Counter) -> Counter:
    out = Counter()
    for x, m in a.items():
        for y, n in b.items():
            out[(x[0] + y[0], x[1] + y[1])] += m * n
    return out


@cache
def su3_character(a: int, b: int) -> Counter:
    """Weight multiplicities of the su(3) irrep with Dynkin labels (a, b):
    Sym^a 3 x Sym^b 3bar - Sym^(a-1) 3 x Sym^(b-1) 3bar."""
    bar = [(-x, -y) for x, y in FUND]
    out = _tensor(_sym(a, FUND), _sym(b, bar))
    if a and b:
        out.subtract(_tensor(_sym(a - 1, FUND), _sym(b - 1, bar)))
    return Counter({w: m for w, m in out.items() if m})


def su3_decompose(weights: Counter) -> Counter:
    """Decompose a weight multiset into su(3) irreps (a, b) by peeling highest weights; raises
    if it is not a character."""
    w = Counter(weights)
    out = Counter()
    while +w:
        dom = [x for x, m in w.items() if m > 0 and x[0] >= 0 and x[1] >= 0]
        top = max(dom, key=lambda x: (x[0] + x[1], x[0]))
        mult = w[top]
        out[top] += mult
        for x, m in su3_character(*top).items():
            w[x] -= m * mult
            assert w[x] >= 0, "not an su(3) character"
        w = +w
    return out


DIMS = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6, (3, 0): 10,
        (0, 3): 10, (2, 1): 15, (1, 2): 15}


@cache
def generic_z6i_matter(key: tuple = KEY) -> dict:
    """Left-handed twisted fermions of 6A x Z6-I at a generic point as su(3) x u(1)^4 irreps:
    {sector k: Counter((a, b), u(1)^4 charge) -> multiplicity}, and the net su(3) index
    #3 - #3bar (and the cubic anomaly A = sum over irreps of A(R), A(3) = 1, A(6) = 7,
    A(8) = 0, A(10) = 27, A(15) = 14) over all sectors."""
    mod = instance()
    per: dict = {}
    for k in range(1, 6):
        groups: dict = {}
        for (xs, r), n in mod.invariant_states(k, key).items():
            if r[0] != F(-1, 2):
                continue
            lab, perp = su3_weight(mod.charge_vector(xs, key), key)
            groups.setdefault(perp, Counter())[lab] += -n
        dec = Counter()
        for perp, wts in groups.items():
            for irr, m in su3_decompose(wts).items():
                dec[(irr, perp)] += m
        if dec:
            per[k] = dec
    anom = {(1, 0): 1, (0, 1): -1, (2, 0): 7, (0, 2): -7, (1, 1): 0, (0, 0): 0,
            (3, 0): 27, (0, 3): -27, (2, 1): 14, (1, 2): -14}
    tot = Counter()
    for dec in per.values():
        for (irr, _), m in dec.items():
            tot[irr] += m
    return {"sectors": per, "irreps": tot,
            "index_3": tot[(1, 0)] - tot[(0, 1)],
            "cubic_anomaly": sum(anom[i] * m for i, m in tot.items())}


# -------------------------------------------------------------- comparison helpers


def counts(mod, key: tuple = KEY) -> dict:
    """Left-handed fermions (chiral multiplets) per twisted sector k at a generic point."""
    left = Counter()
    for k in range(1, 6):
        for (_, r), n in mod.invariant_states(k, key).items():
            if r[0] == F(-1, 2):
                left[k] += -n
    return dict(left)


# 6A left oscillators by g-eigenvalue e(j/6)
LEFT_OSCILLATORS = {0: 6, 1: 2, 5: 2, 2: 4, 4: 4, 3: 4}


def untwisted_generic_chirals(v: tuple) -> int:
    """Neutral untwisted chiral multiplets at a generic point: left oscillators with eigenvalue
    e(v_j) paired with the plane fermion psi^j (j = 1, 2, 3); the same 6A left content for both
    twists."""
    return sum(LEFT_OSCILLATORS[int(6 * (x % 1)) % 6] for x in v[1:])


@cache
def generic_totals(key: tuple = KEY) -> dict:
    """6A x Z6-I at a generic point: vector multiplets (dim of the gauge algebra), untwisted and
    twisted chiral multiplets."""
    g = instance()
    tw = len(g.chiral_fermions(key))
    untw = untwisted_generic_chirals(V_Z6I)
    vec = g.gauge_algebra(key)["dim"]
    return {"vectors": vec, "untwisted_chiral": untw, "twisted_chiral": tw,
            "chiral": untw + tw, "chiral_minus_vector": untw + tw - vec}


def z6ii_generic_totals() -> dict:
    """The same numbers for 6A x Z6-II (core_twelve, R317)."""
    tw = len(z6ii.chiral_fermions())
    untw = untwisted_generic_chirals(z6ii.V)
    return {"vectors": 6, "untwisted_chiral": untw, "twisted_chiral": tw, "chiral": untw + tw,
            "chiral_minus_vector": untw + tw - 6}


def vector_like(fermions: list[tuple]) -> bool:
    """Is the multiset of U(1)^6 charge vectors symmetric under q -> -q?"""
    cnt = Counter(fermions)
    return all(cnt[q] == cnt[tuple(-x for x in q)] for q in cnt)
