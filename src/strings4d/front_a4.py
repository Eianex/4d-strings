"""Front A-4: the (6A-shaped Weyl element | Z6-II) orbifold of the Niemeier lattice N(A5^4 D4).

Author: opus-5.5-high (2026-12-17). Note: notes/front-a-4.md (R1130-R1137). Issue #605.

The left lattice is N(A5^4 D4) with the spacetime plane F = A2(2) inside the D4 slice
(niemeier_a5d4.d4_plane); the right lattice is (A2 + D4)(-1) with the Z6-II rotation theta of
leech_plane.right_lattice. The left element is the Weyl element of notes/front-b-2.md R1213:
a 6-cycle in the first two A5 blocks, two 3-cycles in the third, two 2-cycles in the fourth and the
identity on D4 (Frame shape 1^2 2^2 3^2 6^2, the shape of 6A).

A Weyl element is an *inner* automorphism: any lift of it to the lattice vertex algebra is
conjugate to a pure shift exp(2 pi i V.p) with V in the Cartan (Kac, Infinite dimensional Lie
algebras, 3rd ed., Prop. 8.1 / Lemma 8.1; Kostant for the Coxeter class). For a cycle of length l
in an A block the conjugate shift is rho_{A_{l-1}} / l, written in twelfths below; the freedom of
the lift is a shift mu on the g-fixed directions orthogonal to F. In the *shift frame* the orbifold
is (exp(2 pi i V.p_L) | theta_R), an exact input for the front_a3 engine (left rotation = 1). Every
lift that is a Z6 symmetry (6V in the left lattice) and level matched (V^2 in Z/3) falls into one of
three classes, distinguished by the unbroken gauge algebra (lift_classes). We compute all three with
the engine.

Coordinates: each A5 block is the sum-zero sublattice of Z^6, the D4 slice is Z^4; shifts are
written as integers in units of 1/12 (niemeier_a5d4.shift_vector).
"""

from __future__ import annotations

import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache

import sympy as sp

from strings4d import front_a3 as fa
from strings4d.leech_plane import D4_BASIS
from strings4d.niemeier_a5d4 import (
    A5_BASIS,
    LEFT_FORM,
    GluedA5D4,
    block_action,
    d4_plane,
    shift_vector,
)

HALF = Fr(1, 2)
FRONT_B2_CYCLES = ((6,), (6,), (3, 3), (2, 2, 1, 1))
RHO6 = (5, 3, 1, -1, -3, -5)                       # rho_{A5} / 6 in twelfths (Kostant, 6-cycle)

# Kostant shifts of the cycles of the front-b-2 element, in twelfths: rho_{A_{l-1}}/l per cycle.
KOSTANT = (RHO6, RHO6, (4, 0, -4, 4, 0, -4), (3, -3, 3, -3, 0, 0))

# One representative per lift class (twelfths): (four A5 blocks, D4 slice). Each equals KOSTANT
# plus a g-fixed shift mu orthogonal to F (checked in is_lift).
CLASS_REPS = {
    "I": (((5, 3, 1, -1, -3, -5), RHO6, (5, 1, -3, 3, -1, -5), (3, -3, 5, -1, 1, -5)),
          (0, 0, 2, -2)),
    "II": ((RHO6, RHO6, (5, 1, -3, 3, -1, -5), (3, -3, 5, -1, 3, -7)), (0, 0, 6, -6)),
    "III": ((RHO6, RHO6, (5, 1, -3, 3, -1, -5), (3, -3, 3, -3, 3, -3)), (0, 2, 2, -4)),
}
# A second class-III lift (larger norm, SU(2) on x3, x4): same spectrum, checked in the slow test.
CLASS_III_ALT = ((RHO6, RHO6, (5, 1, -3, 3, -1, -5), (3, -3, 3, -3, 3, -3)), (0, 0, 6, -6))
# The colour profile of notes/niemeier-a5d4-z6ii.md (cycles (6),(6),(3,2,1),(3,2,1), D4 identity)
# in its shift frame: V = (s, s, c, c; d)/12, V^2 = 2.
COLOUR_SHIFT_FRAME = ((tuple(reversed(RHO6)), tuple(reversed(RHO6)), (1, 5, -3, 1, -5, 1),
                       (1, 5, -3, 1, -5, 1)), (0, 4, -2, -2))


# ======================================================================= lifts of the element

def is_lift(a5, d4) -> bool:
    """V - KOSTANT is fixed by the element on each block and orthogonal to F (D4 part has x1 = 0
    and x2 + x3 + x4 = 0); every block sums to zero."""
    if any(sum(b) for b in a5) or d4[0] or sum(d4):
        return False
    mu = [tuple(x - y for x, y in zip(b, k, strict=True)) for b, k in zip(a5, KOSTANT, strict=True)]
    fixed = (mu[0] == (0,) * 6 and mu[1] == (0,) * 6
             and mu[2][0] == mu[2][1] == mu[2][2] and mu[2][3] == mu[2][4] == mu[2][5]
             and mu[3][0] == mu[3][1] and mu[3][2] == mu[3][3])
    return fixed


def is_order_six(a5, d4) -> bool:
    """6V lies in the pure-left lattice L = N cap F^perp. In twelfths: each A5 block has entries of
    one parity (6V in A5 class 0 or 3), the four classes form a glue word with trivial D4 part,
    i.e. all even or all odd, and the D4 slice entries are even."""
    par = {x % 2 for b in a5 for x in b}
    return len(par) == 1 and all(x % 2 == 0 for x in d4)


def norm144(a5, d4) -> int:
    """144 V^2."""
    return sum(x * x for b in a5 for x in b) + sum(x * x for x in d4)


def level_matched(a5, d4) -> bool:
    """V^2 in Z/3 (= 48/144): the level-matching condition of the shift frame (the right Z6-II
    rotation is level matched by itself, R1131)."""
    return norm144(a5, d4) % 48 == 0


def _equal_residues(v) -> tuple[int, ...]:
    c = Counter(x % 12 for x in v)
    return tuple(sorted((n for n in c.values() if n > 1), reverse=True))


def gauge_type(a5, d4) -> tuple:
    """Unbroken non-abelian factors per block: an SU(n) for every n entries equal mod 12
    (roots e_i - e_j with V.(e_i - e_j) in Z). D4 slice: only its A2 (coordinates 2..4) is
    orthogonal to F."""
    return tuple(_equal_residues(b) for b in a5) + (_equal_residues(d4[1:]),)


@cache
def lift_classes() -> dict[tuple, tuple[int, tuple]]:
    """All lifts V = KOSTANT + mu (mu fixed, orthogonal to F) modulo L that are order six and level
    matched, grouped by unbroken gauge type: {type: (number of lifts, minimal-norm example)}.
    mu runs over: t (1,1,1,-1,-1,-1) on block 3, (A, A, B, B, C, D) on block 4 and (0, a, b, -a-b)
    on D4, each modulo 12 (the lattice L absorbs multiples of 12). Blocks 1 and 2 are odd, so the
    order-six condition forces t, C odd and A, B, a, b even; only those residues are looped over
    (is_order_six is still checked)."""
    out: dict = {}
    odd, even = range(1, 12, 2), range(0, 12, 2)
    for t, A, B, C, a, b in itertools.product(odd, even, even, odd, even, even):
        v3 = tuple(k + s * t for k, s in zip(KOSTANT[2], (1, 1, 1, -1, -1, -1), strict=True))
        D = -(2 * A + 2 * B + C)
        v4 = (3 + A, -3 + A, 3 + B, -3 + B, C, D)
        a5 = (RHO6, RHO6, v3, v4)
        d4 = (0, a, b, -a - b)
        if not (is_order_six(a5, d4) and level_matched(a5, d4)):
            continue
        key = gauge_type(a5, d4)
        n, ex = out.get(key, (0, None))
        if ex is None or norm144(a5, d4) < norm144(*ex):
            ex = (a5, d4)
        out[key] = (n + 1, ex)
    return out


# ======================================================================= the engine input

@cache
def _gamma():
    """(gram_l, gram_r, coords, form, model) of the Narain lattice with the D4 plane."""
    m = GluedA5D4(d4_plane(), sp.eye(24))
    co, form = m.coords, m.form
    fl = sp.diag(LEFT_FORM, sp.zeros(6, 6))
    fr = sp.diag(sp.zeros(24, 24), m.gn)
    return co * fl * co.T, co * fr * co.T, co, form, m


def shift_frame_model(a5, d4) -> fa.Orbifold:
    """(exp(2 pi i V.p_L) | theta_R) with V given in twelfths."""
    gl, gr, co, form, m = _gamma()
    act = co * m.action(1) * form * co.T * m.gram.inv()            # left identity, right theta
    v = shift_vector(a5, d4).row_join(sp.zeros(1, 6))
    h = v * form * co.T * m.gram.inv()
    assert (h * co - v).is_zero_matrix
    return fa.Orbifold(6, gl, gr, act, list(h), (), fa.Z6II_ANGLES, fa.Z6II_V,
                       name=f"A5^4D4 shift frame V={a5},{d4}")


def rotation_frame_model(mu_a5, mu_d4) -> fa.Orbifold:
    """(front-b-2 Weyl element with g-fixed shift mu | theta_R), engine with trivial lift phases."""
    gl, gr, co, form, _ = _gamma()
    g = block_action(FRONT_B2_CYCLES)
    m = GluedA5D4(d4_plane(), g)
    act = co * m.action(1) * form * co.T * m.gram.inv()
    v = shift_vector(mu_a5, mu_d4).row_join(sp.zeros(1, 6))
    h = v * form * co.T * m.gram.inv()
    return fa.Orbifold(6, gl, gr, act, list(h), fa.LEECH_LEFT_ANGLES, fa.Z6II_ANGLES, fa.Z6II_V,
                       name="A5^4D4 rotation frame")


def standard_lift_order_twelve() -> bool:
    """p . g^3 p is odd for some p in Gamma: the standard lift of the Weyl element has order 12."""
    return not GluedA5D4(d4_plane(), block_action(FRONT_B2_CYCLES)).g_cubed_even()


NSV_DET_PRIME = {1: 2 ** 6 * 3 ** 5, 2: 3 ** 8, 3: 2 ** 12}       # rotation frame (6A shape)
NSV_DET_PRIME_SHIFT = {1: 12, 2: 9, 3: 16}                       # shift frame (right only)


def nsv_degeneracies(orb: fa.Orbifold, det_prime: dict) -> dict[int, Fr]:
    """D_k^2 = det'(1 - g^k) / |det Gamma^{g^k}| for k = 1, 2, 3."""
    return {k: Fr(det_prime[k], orb.lats[k].det) for k in (1, 2, 3)}


# ======================================================================= read-out

def _cartesian_map(orb: fa.Orbifold):
    """Rows: Cartesian left vectors (4 x 6 + 4 = 28 coordinates) of the dual basis of I = Gamma^g,
    so that charge . rows = the Cartesian left momentum."""
    _, _, co, _, _ = _gamma()
    inv = orb.I
    amb = (inv.basis * co)[:, :24]
    gi = inv.basis * (orb.gram_l - orb.gram_r) * inv.basis.T
    cart = sp.diag(*([A5_BASIS] * 4), D4_BASIS)
    c = gi.inv() * amb * cart
    basis = amb * cart
    conv = [[Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row] for row in c.tolist()]
    bas = [[Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row]
           for row in basis.tolist()]
    return conv, bas


def cartesian(conv, ch) -> tuple[Fr, ...]:
    return tuple(sum(ch[i] * conv[i][j] for i in range(len(ch))) for j in range(28))


def weyl_vectors(orb: fa.Orbifold, spec: dict, sectors=None) -> Counter:
    """Helicity +1/2 Weyl fermions by Cartesian left momentum (gauginos included)."""
    conv, _ = _cartesian_map(orb)
    out = Counter()
    for a, st in spec.items():
        if sectors is not None and a not in sectors:
            continue
        for (ch, r, _), n in st.items():
            if r[0] == HALF:
                out[cartesian(conv, ch)] += n
    return out


def gauge_roots(orb: fa.Orbifold, spec: dict) -> list[tuple[Fr, ...]]:
    conv, _ = _cartesian_map(orb)
    return sorted(cartesian(conv, ch) for a, c in fa.gauge_bosons(spec).items()
                  for (ch, _), n in c.items() if any(ch) for _ in range(n))


def gs_violations(orb: fa.Orbifold, ferm: Counter) -> tuple[int, Fr]:
    """Universal Green-Schwarz test on the full rank-22 Cartan: with l = Tr p, every cubic trace
    must equal Tr (p.x)(p.y)(p.z) = [(x.y)(l.z) + (y.z)(l.x) + (z.x)(l.y)] / 12 (heterotic, level
    k = 2 y^2). Returns (number of violated components, l.l); (0, 0) = anomaly free."""
    _, bas = _cartesian_map(orb)

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v, strict=True))

    lin = [sum(n * p[j] for p, n in ferm.items()) for j in range(28)]
    lb = [dot(lin, b) for b in bas]
    proj = {p: [dot(p, b) for b in bas] for p in ferm}
    r = len(bas)
    gram = [[dot(bas[i], bas[j]) for j in range(r)] for i in range(r)]
    bad = 0
    for i, j, k in itertools.combinations_with_replacement(range(r), 3):
        t = sum(n * proj[p][i] * proj[p][j] * proj[p][k] for p, n in ferm.items())
        if t != (gram[i][j] * lb[k] + gram[j][k] * lb[i] + gram[i][k] * lb[j]) / 12:
            bad += 1
    return bad, dot(lin, lin)


# ----------------------------------------------------------------------- representations

def _su3_weights(p: int, q: int) -> Counter:
    if p < 0 or q < 0:
        return Counter()
    c = Counter()
    for a in itertools.combinations_with_replacement(range(3), p):
        for b in itertools.combinations_with_replacement(range(3), q):
            v = [0, 0, 0]
            for i in a:
                v[i] += 1
            for i in b:
                v[i] -= 1
            c[(v[0] - v[1], v[1] - v[2])] += 1
    c.subtract(_su3_weights(p - 1, q - 1))
    return +c


def _irrep_weights(hw) -> Counter:
    (p, q), (r, s), j = hw
    out = Counter()
    for wa, na in _su3_weights(p, q).items():
        for wb, nb in _su3_weights(r, s).items():
            for m in range(-j, j + 1, 2):
                out[(wa, wb, m)] += na * nb
    return out


def _height(w):
    (a1, a2), (b1, b2), j = w
    return ((2 * a1 + a2) + (a1 + 2 * a2), (2 * b1 + b2) + (b1 + 2 * b2), j, a1, b1)


# Non-abelian factors as index groups of the 28 Cartesian coordinates: (SU(3), SU(3), SU(2)).
# Class III, minimal-norm lift: SU(3) on block-4 entries {0, 2, 4} and {1, 3, 5}; SU(2) on the D4
# slice coordinates x2, x3 (V_D4 = (0, 2, 2, -4)/12).
GROUPS_III = ((18, 20, 22), (19, 21, 23), (25, 26))
# The colour profile of notes/niemeier-a5d4-z6ii.md: SU(3) on the entries equal to 1/12 of blocks 3
# and 4, SU(2) on x3, x4 of the D4 slice (V_D4 = (0, 4, -2, -2)/12).
GROUPS_COLOUR = ((12, 15, 17), (18, 21, 23), (26, 27))


def split_weight(w, groups=GROUPS_III) -> tuple[tuple, tuple]:
    """(Dynkin labels under SU(3) x SU(3) x SU(2), abelian remainder) of a Cartesian vector."""
    (a0, a1, a2), (b0, b1, b2), (c0, c1) = groups
    for x, y in ((w[a0], w[a1]), (w[a1], w[a2]), (w[b0], w[b1]), (w[b1], w[b2]), (w[c0], w[c1])):
        assert (x - y).denominator == 1
    na = (int(w[a0] - w[a1]), int(w[a1] - w[a2]))
    nb = (int(w[b0] - w[b1]), int(w[b1] - w[b2]))
    rem = list(w)
    for grp in groups:
        mean = sum(w[i] for i in grp) / len(grp)
        for i in grp:
            rem[i] = mean
    return (na, nb, int(w[c0] - w[c1])), tuple(rem)


def decompose(vectors: Counter, groups=GROUPS_III) -> Counter:
    """Irreducible content {(highest weight, abelian charge): multiplicity}."""
    by: dict = defaultdict(Counter)
    for w, n in vectors.items():
        na, rem = split_weight(w, groups)
        by[rem][na] += n
    out = Counter()
    for rem, c in by.items():
        c = +c
        while c:
            hw = max(c, key=_height)
            n = c[hw]
            for w, k in _irrep_weights(hw).items():
                c[w] -= n * k
            assert all(v >= 0 for v in c.values()), (hw, rem)
            c = +c
            out[(hw, rem)] += n
    return out


def rep_name(hw) -> str:
    (p, q), (r, s), j = hw

    def d3(p, q):
        d = (p + 1) * (q + 1) * (p + q + 2) // 2
        return f"{d}" + ("b" if q > p else "")
    return f"({d3(p, q)},{d3(r, s)},{j + 1})"


def conjugate(hw, rem):
    (p, q), (r, s), j = hw
    return ((q, p), (s, r), j), tuple(-x for x in rem)


def net_reps(content: Counter) -> Counter:
    out = Counter()
    for k, n in content.items():
        m = n - content.get(conjugate(*k), 0)
        if m > 0:
            out[k] = m
    return out


def rep_table(content: Counter) -> dict[str, int]:
    return dict(sorted(Counter(rep_name(k[0]) for k in content.elements()).items()))


def full_spectrum(a5, d4) -> dict:
    """Everything for one lift: closure, N, gauge bosons, tachyons, sector table, net chirality and
    the Green-Schwarz test. Slow (about 40 s)."""
    orb = shift_frame_model(a5, d4)
    spec = fa.spectrum(orb)
    ferm = weyl_vectors(orb, spec)
    return {
        "closure": orb.closure_defect(),
        "N": fa.supersymmetries(orb, spec),
        "gauge": sum(sum(c.values()) for c in fa.gauge_bosons(spec).values()),
        "tachyons": fa.tachyons(orb),
        "table": fa.sector_table(orb, spec),
        "net": sum(fa.net_chiral(fa.weyl_fermions(spec)).values()),
        "gs": gs_violations(orb, ferm),
        "orb": orb,
        "spec": spec,
        "ferm": ferm,
    }
