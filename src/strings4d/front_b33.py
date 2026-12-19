"""Front B-33: a Z6 x Z2 that makes the 1/3 sector chiral. The Z2 is theta^3 acting on one side
only (notes/front-b-33.md, R1730-R1737).

Author: opus-5.5-high (2026-12-18). Issue #606.

Setting as in strings4d.front_b24 / front_b31: the chiral Leech model (6A | Z6-II), Gamma =
glue(Lambda ∩ F^perp, (A2 + D4)(-1)) at the base point W_R, theta = 6A x Z6-II with the order-3
chiral shift h0 (front_b12.chiral_shift), exact SL(2, Z) engine front_a3.Orbifold.

What is computed here:

* R1730 (which Z2 can exist). Gamma ⊗ Q splits into theta-isotypic, mutually orthogonal pieces:
  H (the 1/3-plane torus, Gamma = H ⊕ Gamma'), the three A2(2) of I = Gamma^theta, the three
  summands of K (theta = omega), the left parts WLm (theta = -1) and WL6 (theta = zeta6), and the
  right D4(-1) = WR split into its 1/6-plane part WR1 and its 1/2-plane part WR3. Of the 2^11
  sign assignments exactly 32 preserve Gamma (all commute with theta and lift with order 2). WR1
  and WR3 always flip together (the D4 glue): no automorphism of Gamma commuting with theta
  rotates the 1/2-plane alone. With an even number of right planes rotated (needed for an order-2
  action on spinors), the only right actions are 1 and theta^3_R. Modulo theta^3, a Z2 that
  separates the two helicities of theta^2 is therefore a LEFT-moving element k.
* R1731 (the minimal candidate). k = -1 on WLm ⊕ WL6 is exactly theta^3 on the left movers, so
  k = theta^3_L and theta^3 k = theta^3_R (the right-moving half turn of the 1/6- and 1/2-planes).
  It fixes h0, the U(1)^6 = I and the whole L_omega (H, K, the Wilson-line ball B^4). The cyclic
  subgroups <theta k> and <theta^2 k> close under S and T (front_a3.Orbifold) like <theta>.
* R1732 (theta^2 becomes chiral). The theta^2 sector needs only cyclic pairs: with
  G = <theta> x <k> each of its 6 I-charges keeps ONE helicity, multiplicity 3 (the fixed points of
  H survive) and a scalar partner (N = 1 kept).
* R1734 (negative): the non-cyclic pairs (g1, g2 with different non-trivial Z2 x Z2 parts) are
  not reachable from the cyclic engines. The naive seed Z(theta, k) = Z(theta, 1) with -1 on the
  twisted WLm/WL6 oscillators (k a constant on momenta and ground states) closes under SL(2, Z)
  and even gives an integral theta sector, but its image in the theta k sector has momenta
  outside (Gamma^{theta k})* + h0: it is not the trace of k. The full spectrum of the twelve
  sectors is therefore left open.
* R1735 (Yukawa data): the G selection rule splits into a left and a right rule; the right twists
  of Q u^c H are 1/6 + 1/3 + 1/2 = 1 in all four allowed left assignments; left U(1)^6 charge
  conservation gives 14 theta . theta^2 . theta^3 channels; the Heisenberg-invariant family
  tensor is unique and of rank 3 (Y proportional to a unitary): no rank-1 top.
"""

from __future__ import annotations

import copy
import itertools
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b12 as f12
from strings4d import front_b24 as b24
from strings4d import front_b25 as b25
from strings4d.front_b7 import _left_kernel

HALF = Fr(1, 2)
SPLIT = ("WLm0", "WL60")          # k = -1 here: theta^3 on the left movers
# complex left eigen-angles of theta on each piece (one entry per complex dimension)
LEFT_ANGLES = {"B10": (0,), "B11": (0,), "B12": (0,), "K0": (Fr(1, 3),), "K1": (Fr(1, 3),),
               "K2": (Fr(1, 3),), "H": (Fr(1, 3),), "WLm0": (HALF, HALF),
               "WL60": (Fr(1, 6), Fr(1, 6))}


# ================================================================ R1730: the pieces


@cache
def pieces() -> dict:
    """{name: rows (ambient)} of the theta-isotypic orthogonal pieces of Gamma ⊗ Q, and the
    integer matrices (Gamma basis) of the orthogonal projections, times their denominator."""
    d = b24.setup()
    m, f, th = d["m"], d["form"], d["theta"]
    co, gi = m.coords, m.gram.inv()
    wr = next(p for p in d["pieces"] if p["name"] == "WR0")["rows"]
    eye = sp.eye(30)

    def sat(rows, poly):
        span = sp.Matrix.hstack(*(rows * poly).T.nullspace()).T * rows
        orth = sp.Matrix.hstack(*(span * f).nullspace())
        return _left_kernel(co * f * orth) * co

    rows = {"H": d["H"]}
    for p in d["pieces"]:
        if p["name"] != "WR0":
            rows[p["name"]] = p["rows"]
    rows["WR1"] = sat(wr, th * th - th + eye)
    rows["WR3"] = sat(wr, th + eye)
    proj = {}
    for n, r in rows.items():
        pr = f * r.T * (r * f * r.T).inv() * r
        proj[n] = co * pr * f * co.T * gi
    den = int(sp.ilcm(*[sp.Rational(x).q for a in proj.values() for x in a]))
    ints = {n: np.array((a * den).tolist(), dtype=np.int64) for n, a in proj.items()}
    total = sum(proj.values(), sp.zeros(28, 28))
    return {"rows": rows, "proj": proj, "int": ints, "den": den, "identity": total == sp.eye(28),
            "rank": sp.Matrix.vstack(*rows.values()).rank()}


# right planes touched by each piece: H -> 1/3-plane, WR1 -> 1/6-plane, WR3 -> 1/2-plane
RIGHT_PLANE = {"WR1": 0, "H": 1, "WR3": 2}


def sign_involutions() -> list[tuple[str, ...]]:
    """All subsets S of pieces such that h_S = (-1 on S, +1 elsewhere) maps Gamma to itself."""
    p = pieces()
    names = list(p["rows"])
    out = []
    for mask in range(1 << len(names)):
        s = np.zeros((28, 28), dtype=np.int64)
        sub = tuple(n for i, n in enumerate(names) if mask >> i & 1)
        for n in sub:
            s += p["int"][n]
        if not np.any((2 * s) % p["den"]):
            out.append(sub)
    return out


def right_signs(sub) -> tuple[int, int, int]:
    """(eps_1/6, eps_1/3, eps_1/2): the action of h_S on the three right-moving planes."""
    e = [1, 1, 1]
    for n, i in RIGHT_PLANE.items():
        if n in sub:
            e[i] = -1
    return tuple(e)


def involution_census() -> dict:
    """R1730: counts of sign involutions by right action, the order of their spinor lift (an odd
    number of planes rotated by pi squares to (-1)^F) and whether WR1, WR3 ever separate."""
    subs = sign_involutions()
    by_right = Counter(right_signs(s) for s in subs)
    separate = any(("WR1" in s) != ("WR3" in s) for s in subs)
    even = {r: n for r, n in by_right.items() if r.count(-1) % 2 == 0}
    helicity = {r: n for r, n in even.items() if r[2] == -1}
    return {"n": len(subs), "by_right": dict(by_right), "wr_separate": separate,
            "even_right": even, "separating_helicities": helicity,
            "generators": _generators(subs)}


def _generators(subs) -> list[tuple[str, ...]]:
    """Minimal subsets: the indecomposable sign involutions (an F2 basis of the group)."""
    sets = [frozenset(s) for s in subs if s]
    return sorted(tuple(sorted(s)) for s in sets
                  if not any(t < s and (s - t) in sets for t in sets))


def kmat(sub=SPLIT) -> sp.Matrix:
    """h_S in the Gamma basis (rows = images of the basis vectors)."""
    a = sp.eye(28)
    for n in sub:
        a -= 2 * pieces()["proj"][n]
    return a


def k_checks(sub=SPLIT) -> dict:
    """R1731: k is integral, commutes with theta, lifts with order 2 (p.kp even), equals theta^3 on
    the left movers (theta^3 k acts only on the right), and fixes the chiral shift h0."""
    d = b24.setup()
    m = d["m"]
    th = m.action_in_basis(1)
    k = kmat(sub)
    g = m.gram
    kg = k * g
    t3k = th ** 3 * k
    co, f = m.coords, d["form"]
    diff = (t3k - sp.eye(28)) * co
    h0c = d["h0"] * f * co.T * m.gram.inv()                # h0 in Gamma coordinates
    return {"integral": all(x.is_integer for x in k), "commutes": k * th == th * k,
            "order2": k * k == sp.eye(28),
            "even_lift": all(kg[i, i] % 2 == 0 for i in range(28)),
            "theta3k_right_only": all(x == 0 for x in diff[:, :24]),
            "fixes_h0": (h0c * k - h0c).is_zero_matrix}


# ================================================================ engines


@cache
def base() -> fa.Orbifold:
    """<theta>: the chiral Leech model (front_b25.orbifold, chiral shift)."""
    m = f12.leech_model()
    return b25.orbifold(m, f12.chiral_shift(), "Z6-II")


@cache
def engine(a: int, sub=SPLIT, fermi: int = 0) -> fa.Orbifold:
    """The cyclic orbifold generated by theta^a k (k = h_sub, times (-1)^F if fermi)."""
    o = base()
    th = f12.leech_model().action_in_basis(1)
    act = th ** a * kmat(sub)
    angs = []
    for n, lst in LEFT_ANGLES.items():
        for x in lst:
            y = (a * x + (HALF if n in sub else 0)) % 1
            if y:
                angs.append(y)
    rang = tuple((a * x) % 1 for x in fa.Z6II_ANGLES)
    v = tuple(a * x for x in fa.Z6II_V)
    if fermi:
        v = (v[0] + 1, *v[1:])
    return fa.Orbifold(6, o.gram_l, o.gram_r, act, [a * x for x in o.h], angs, rang, v,
                       name=f"theta^{a} k{sub} F{fermi}")


def _chmap(o: fa.Orbifold):
    """Matrix c with (charge under base().I) = c (charge under o.I)."""
    ib, i0 = o.I.basis, base().I.basis
    c = i0 * ib.T * (ib * ib.T).inv()
    assert c * ib == i0
    return [[Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row] for row in c.tolist()]


# ================================================================ the group G = <theta> x <k>

# an element theta^j k^l is the pair (j mod 6, l mod 2)


def _mul(x, y):
    return ((x[0] + y[0]) % 6, (x[1] + y[1]) % 2)


def _pow(x, n):
    return ((n * x[0]) % 6, (n * x[1]) % 2)


def _neg(x):
    return ((-x[0]) % 6, x[1])


ELEMENTS = [(j, ll) for ll in (0, 1) for j in range(6)]
GENERATORS = ((1, 0), (1, 1), (2, 1))                 # theta, theta k, theta^2 k


def cyclic_source(g1, g2):
    """(generator index, a, b) with (g1, g2) = (gen^a, gen^b), or None (non-cyclic pair)."""
    for i, gen in enumerate(GENERATORS):
        pw = {_pow(gen, n): n for n in range(6)}
        if g1 in pw and g2 in pw:
            return i, pw[g1], pw[g2]
    return None


def _modify_seed(z: dict) -> dict:
    """Insert k = -1 on the twisted WLm/WL6 left oscillators of a twisted-sector trace z (no
    insertion): beta -> beta + 1/2 on every left boson factor whose twist is 1/6 or 1/2
    (alpha in {1/3, 2/3, 0}); the K, H factors (twist 1/3, alpha in {1/6, 5/6}) are untouched."""
    out: dict = {}
    for (etaL, etaR, facs), lv in z.items():
        ph = Fr(0)
        nf = []
        for f in facs:
            side, role, idx, al, be = f
            if side == "L" and role == "B" and al in (Fr(0), Fr(1, 3), Fr(2, 3)):
                a1, b1, p = fa._canon_theta(al, be + HALF, True)
                ph -= p                                   # theta^{-1}
                f = (side, role, idx, a1, b1)
            nf.append(f)
        key = (etaL, etaR, tuple(sorted(x for x in nf if x[1] == "B"))
               + tuple(x for x in nf if x[1] == "F"))
        out[key] = fa._add(out.get(key), lv.scaled(fa.e2pi(ph)))
    return out


def _orbit(seed_pair, seed_z) -> dict:
    """Z on the SL(2, Z) orbit of a seed pair (BFS with T: (a, b) -> (a, ab), S: (a, b) -> (b,
    a^-1)), and the worst closure defect found when a pair is reached twice."""
    zs = {seed_pair: seed_z}
    frontier = [seed_pair]
    worst = 0.0
    while frontier:
        nxt = []
        for p in frontier:
            for op, q in (("T", (p[0], _mul(p[0], p[1]))), ("S", (p[1], _neg(p[0])))):
                z = fa.Orbifold.apply(zs[p], op)
                if q in zs:
                    worst = max(worst, fa._distance(z, zs[q]))
                else:
                    zs[q] = z
                    nxt.append(q)
        frontier = nxt
    return {"Z": zs, "closure": worst}


@cache
def orbits(sub=SPLIT) -> dict:
    """The two non-cyclic orbits: seeds Z(theta, k) and Z(theta^3, k) (unit constant)."""
    o = base()
    out = {}
    for a in (1, 3):
        seed = _modify_seed(o.Z(a, 0))
        out[a] = _orbit(((a, 0), (0, 1)), seed)
    return out


def _expand_z(z: dict, level=Fr(1, 12)) -> dict:
    o = copy.copy(base())
    o._z = {(0, 0): z}
    return o.expand(0, 0, level)


def cyclic_trace(g1, g2) -> dict:
    """{(charge, r, pL^2/2): coefficient} of Z(g1, g2) on massless states for a CYCLIC pair, from
    the engine of <theta>, <theta k> or <theta^2 k>; charges under base().I (the U(1)^6)."""
    src = cyclic_source(g1, g2)
    assert src is not None, (g1, g2)
    i, a, b = src
    o = base() if i == 0 else engine(GENERATORS[i][0])
    mp = None if i == 0 else _chmap(o)
    out: dict = defaultdict(complex)
    for (ch, pl2, r), c in o.expand(a, b).items():
        if mp is not None:
            ch = tuple(sum(x * y for x, y in zip(row, ch, strict=True)) for row in mp)
        out[(ch, r, pl2)] += c
    return out


def projected(g1, elements) -> dict:
    """Massless states of sector g1 projected onto invariants of the subgroup `elements` (all
    pairs cyclic): {(charge, r, pL^2/2): n}; asserts non-negative integers."""
    acc: dict = defaultdict(complex)
    for g2 in elements:
        for key, c in cyclic_trace(g1, g2).items():
            acc[key] += c / len(elements)
    out = {}
    for key, c in acc.items():
        if key[1][0].denominator == 2:
            c = -c
        n = round(c.real)
        assert abs(c - n) < 1e-6 and n >= 0, (g1, key, c)
        if n:
            out[key] = n
    return out


@cache
def theta2_sector() -> dict:
    """R1732: the 1/3 sector theta^2 under the whole G (12 elements, all pairs cyclic)."""
    return projected((2, 0), ELEMENTS)


@cache
def theta2_sector_z6() -> dict:
    """The same sector under <theta> only (the model of front-b-30: vector-like)."""
    return projected((2, 0), [(j, 0) for j in range(6)])


def helicities(st: dict) -> dict:
    """{charge: Counter(helicity -> multiplicity)} for the fermions of one sector."""
    out: dict = {}
    for (ch, r, _), n in st.items():
        if r[0].denominator == 2:
            out.setdefault(ch, Counter())[r[0]] += n
    return out


def chirality_summary(st: dict) -> dict:
    """Number of fermion charges, how many carry one helicity only, the multiplicities, and the
    number of scalars (N = 1 partners)."""
    h = helicities(st)
    single = {ch: c for ch, c in h.items() if len(c) == 1}
    scal = sum(n for (ch, r, _), n in st.items() if r[0] == 0)
    return {"charges": len(h), "single_helicity": len(single),
            "by_helicity": dict(Counter(next(iter(c)) for c in single.values())),
            "multiplicities": sorted({n for c in h.values() for n in c.values()}),
            "fermions": sum(sum(c.values()) for c in h.values()), "scalars": scal}


# ================================================================ R1734: the naive seed fails

def seed_support_test() -> dict:
    """R1734. The naive seed Z(theta, k) (k = -1 on the twisted WLm/WL6 oscillators, a constant on
    the momenta and ground states) is SL(2, Z)-consistent (orbit closure) but wrong: its image
    Z(theta k, theta^-1) = S T seed has massless keys outside the theta k sector of the cyclic
    engine <theta k> (whose momenta are (Gamma^{theta k})* + h0). So k mixes the momentum and
    fixed-point labels of the twisted ground states (Lepowsky's induced module), and the
    non-cyclic pairs need that action explicitly."""
    seed = _modify_seed(base().Z(1, 0))
    z = fa.Orbifold.apply(fa.Orbifold.apply(seed, "T"), "S")
    keys = {(ch, r, pl2) for (ch, pl2, r) in _expand_z(z)}
    cyc = set(cyclic_trace((1, 1), (0, 0)))
    orb = orbits()
    return {"closure_theta": orb[1]["closure"], "closure_theta3": orb[3]["closure"],
            "orbit_sizes": (len(orb[1]["Z"]), len(orb[3]["Z"])),
            "inside": len(keys & cyc), "outside": len(keys - cyc), "cyclic_keys": len(cyc)}


# ================================================================ R1735: the Yukawa


def right_twist_triples() -> list[tuple]:
    """Sectors theta_L^a theta_R^b of G (a = b mod 3) giving a quark (right twist 1/6, b = 1), an
    antiquark (1/3, b = 2) and a Higgs (1/2, b = 3), with sum of a = 0 mod 6 (G selection rule):
    the left labels (a1, a2, a3) allowed."""
    out = []
    for a1, a2, a3 in itertools.product((1, 4), (2, 5), (0, 3)):
        if (a1 + a2 + a3) % 6 == 0:
            out.append((a1, a2, a3))
    return out


def _charge_set(st: dict, hel=None, boson=False) -> set:
    out = set()
    for ch, r, _ in st:
        if boson and r[0] == 0 or not boson and r[0] == hel:
            out.add(ch)
    return out


@cache
def yukawa_channels() -> dict:
    """theta . theta^2 . theta^3 with left U(1)^6 charge conservation: left-handed theta fermions
    (the 27 family charges, helicity of theta), left-handed theta^2 fermions (same helicity) and
    a theta^3 scalar of the <theta> model with charge -(q1 + q2). The theta^3 sector under G is
    not computed (R1734), so these are candidates."""
    s1 = base().sector(1)
    hel = next(iter({r[0] for (ch, r, _), n in s1.items() if r[0].denominator == 2}))
    q1s = _charge_set(s1, hel)
    t2 = theta2_sector()
    q2s = _charge_set(t2, hel)
    q3s = _charge_set(base().sector(3), boson=True)
    pairs = [(a, b) for a in q1s for b in q2s
             if tuple(-x - y for x, y in zip(a, b, strict=True)) in q3s]
    return {"helicity": hel, "n_q": len(q1s), "n_uc": len(q2s), "n_h": len(q3s),
            "channels": len(pairs), "quarks_coupled": len({a for a, _ in pairs}),
            "antiquarks_coupled": len({b for _, b in pairs})}


def heisenberg_yukawa() -> dict:
    """The fixed-point (Delta(27)) structure of Q_f u^c_f' H: Q in the 3-dim irrep of the order-27
    Heisenberg group with central character omega, u^c in the one with omega^2 (R1720: B_2 = -B),
    H (theta^3: no fixed points of H) in a character chi_(x, y). Invariant tensors Y_ff' with
    rho(g)^T Y rho2(g) chi(g) = Y for all g: dimension and rank for each chi."""
    w = np.exp(2j * np.pi / 3)
    xm = np.roll(np.eye(3), 1, axis=0)
    zm = np.diag([1, w, w * w])
    out = {}
    for cx, cy in itertools.product(range(3), repeat=2):
        rows = []
        for gx, gz in ((xm, w ** cx), (zm, w ** cy)):
            g2 = gx.conj()                    # the dual (conjugate) representation
            # vec(rho^T Y rho2) = (rho2^T kron rho^T) vec(Y) (column stacking)
            rows.append(np.kron(g2.T, gx.T) * gz - np.eye(9))
        a = np.vstack(rows)
        _, sv, vh = np.linalg.svd(a)
        null = vh[np.sum(sv > 1e-9):]
        ranks = [int(np.linalg.matrix_rank(v.reshape(3, 3, order="F"), tol=1e-9)) for v in null]
        out[(cx, cy)] = {"dim": len(null), "ranks": ranks}
    return out
