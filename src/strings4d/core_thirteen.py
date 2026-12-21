"""R320-R323: genus enumeration with the mass formula, two open D = 4 shapes, equal spectra.

Author: opus-5.5-high (2026-12-16). Note: notes/core-13.md. Only the primes 2 and 3.
Continues strings4d.core_eleven (R310-R314).

Part 1 (mass formula). The Smith-Minkowski-Siegel mass of a genus of even positive lattices of
even rank n whose discriminant is 2-elementary with an even (integer-valued) 2-part and
3-elementary. Conway-Sloane form (Low-dimensional lattices IV, Proc. R. Soc. A 419 (1988) 259):

    mass = 2^-n std(n, D) prod_{p | 6} m_p / std_p,

with the standard mass 2 pi^{-n(n+1)/4} prod_j Gamma(j/2) zeta(2) ... zeta(n-2) L(n/2, chi_D),
D = (-1)^{n/2} det, and the p-masses of the Jordan decomposition f_1 + p f_p: diagonal factors
by species (dimension, with the sign eps of the form for even dimension) and the cross term
p^{+n(1) n(p)/2}. Here every 2-adic Jordan constituent is of type II (even), so all of them are
"free" and the species is the dimension. The global 2^-n and the sign of the cross exponent
are fixed by the normalisation of the Gram (x.x, not x.x/2) and were checked against known
complete genera: D4, E6, E8, the three classes of the genus of A2^5 (R313) and the two genera
of R310 (tests/test_core_thirteen.py).

Part 2 (R320). The genus of E6 + A2^2 + D4 (rank 14, det 108, discriminant F2^2 even with
Gauss index 4 plus F3^3 with index 2): 36 classes, found by random Kneser 5-neighbours with
exact PARI isometry tests (scratch run). Sum 1/|Aut| equals the mass. Every class has roots,
and every root system contains an A2, so no index-2 sublattice is rootless either. Hence the
B2 block of 1^-11 2^13 3^1 6^1 (R252 glue (2 or 4, 2, 3, 2, k2 = 4)) never exists.
"""

from __future__ import annotations

import json
from fractions import Fraction
from functools import cache
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

from strings4d.core_eleven import _roots, disc_invariants
from strings4d.core_h4 import cyclotomic_multiplicities

F = Fraction
DATA = Path(__file__).resolve().parents[2] / "tests" / "data"

# ------------------------------------------------------------------ mass formula


def _species_mass(p: int, dim: int, eps: int) -> mp.mpf:
    """Diagonal factor M(f_q) of a Jordan constituent of this dimension (= species) and sign."""
    if dim == 0:
        return mp.mpf(1)
    t = dim // 2
    pr = mp.fprod([1 - mp.mpf(p) ** (-2 * i) for i in range(1, t + (dim % 2))])
    if dim % 2:
        return 1 / (2 * pr)
    return 1 / (2 * pr * (1 - eps * mp.mpf(p) ** (-t)))


def _legendre3(a: int) -> int:
    r = a % 3
    assert r
    return 1 if r == 1 else -1


def jordan_data(n: int, det: int, x: int, k2: int, z: int, k3: int) -> dict[int, list]:
    """Jordan constituents (scale exponent, dimension, sign) at p = 2 and 3 of an even lattice
    of rank n, det 2^x 3^z u, discriminant F2^x (even, Gauss index k2) + F3^z (index k3).

    p = 2: f_2 is even of dimension x; eps = + (hyperbolic) iff k2 = 0; its unit determinant
    is (-1)^{x/2} (1 or 5) mod 8, and f_1 gets u_1 = (det / 2^x) u_2 (mod squares), eps_1 = +
    iff (-1)^{n_1/2} u_1 = 1 mod 8. p = 3: the F3 form is a sum of <2/3> (index 2, unit 2) and
    <4/3> (index 6, unit 1); the number of <4/3> is fixed mod 2 by (k3 - 2z)/4."""
    if x:
        e2 = 1 if k2 % 8 == 0 else -1
        u2 = ((-1) ** (x // 2) * (1 if e2 == 1 else 5)) % 8
    else:
        e2, u2 = 0, 1
    u1 = ((det // 2**x) * u2) % 8
    n1 = n - x
    e1 = 1 if ((-1) ** (n1 // 2) * u1) % 8 == 1 else -1
    j2 = [(0, n1, e1)] + ([(1, x, e2)] if x else [])
    kk = ((k3 - 2 * z) % 8) // 4
    l3 = (-1) ** ((z - kk) % 2)
    l1 = _legendre3(det // 3**z) * l3
    e3 = _legendre3((-1) ** (z // 2)) * l3 if z % 2 == 0 else 0
    m1 = n - z
    f1 = _legendre3((-1) ** (m1 // 2)) * l1 if m1 % 2 == 0 else 0
    j3 = [(0, m1, f1)] + ([(1, z, e3)] if z else [])
    return {2: j2, 3: j3}


def _l_value(d: int, s: int) -> mp.mpf:
    """L(s, chi_D) with the Euler factors at 2 and 3 removed (chi of period 24)."""
    d0 = d
    for p in (2, 3):
        while d0 % (p * p) == 0:
            d0 //= p * p
    chi = [0 if k % 2 == 0 or k % 3 == 0 else int(sp.jacobi_symbol(d0 % k, k))
           for k in range(24)]
    return mp.dirichlet(s, chi)


def genus_mass(n: int, det: int, x: int, k2: int, z: int, k3: int, dps: int = 50) -> mp.mpf:
    """Mass sum_L 1/|Aut L| of the genus (n even, 2-part type II)."""
    with mp.workdps(dps):
        s = n // 2
        dd = (-1) ** s * det
        tot = 2 * mp.pi ** (-mp.mpf(n * (n + 1)) / 4)
        tot *= mp.fprod([mp.gamma(mp.mpf(j) / 2) for j in range(1, n + 1)])
        tot *= mp.fprod([mp.zeta(2 * i) for i in range(1, s)])
        tot *= _l_value(dd, s)
        for p, js in jordan_data(n, det, x, k2, z, k3).items():
            m = mp.fprod([_species_mass(p, dim, e) for _, dim, e in js])
            for i in range(len(js)):
                for j in range(i + 1, len(js)):
                    ex = (js[j][0] - js[i][0]) * js[i][1] * js[j][1]
                    m *= mp.mpf(p) ** (mp.mpf(ex) / 2)
            tot *= m * 2 * mp.fprod([1 - mp.mpf(p) ** (-2 * i) for i in range(1, s)])
        return +(tot / mp.mpf(2) ** n)


def genus_of(gram) -> tuple[int, int, int, int, int, int]:
    """(n, det, x, k2, z, k3) of an even positive lattice with elementary 2- and 3-parts."""
    gm = sp.Matrix(gram)
    inv = disc_invariants(gm)
    s2, el2, delta, k2 = inv[2]
    s3, el3, _, k3 = inv[3]
    assert el2 and el3 and delta == 0
    return (gm.shape[0], int(gm.det()), s2.bit_length() - 1, k2,
            round(np.log(s3) / np.log(3)), k3)


def mass_of(gram, dps: int = 50) -> mp.mpf:
    return genus_mass(*genus_of(gram), dps=dps)


def mass_check(grams: list, auts: list[int], dps: int = 50) -> tuple[Fraction, mp.mpf, bool]:
    """(sum 1/|Aut|, mass, agreement to 10^-30 relative): with pairwise non-isometric classes
    of one genus, agreement proves that the list is the whole genus."""
    tot = sum(F(1, a) for a in auts)
    m = mass_of(grams[0], dps)
    with mp.workdps(dps):
        ok = abs(mp.mpf(tot.numerator) / tot.denominator - m) < mp.mpf(10) ** -30 * m
    return tot, m, bool(ok)


# ------------------------------------------------------------------ genus data


@cache
def genus_data(name: str) -> dict:
    """Classes (Gram, |Aut| from PARI qfauto, theta counts) of a stored genus."""
    return json.loads((DATA / f"core13_{name}.json").read_text())


def root_profile(gram) -> tuple[int, bool]:
    """(number of roots, whether two roots have inner product +-1, i.e. an A2 inside)."""
    r = np.array(_roots(gram), dtype=np.int64)
    if len(r) == 0:
        return 0, False
    g = np.array(sp.Matrix(gram).tolist(), dtype=np.int64)
    ip = r @ g @ r.T
    return len(r), bool((np.abs(ip) == 1).any())


# ------------------------------------------- R322: 2-elementary sublattices that avoid roots


def _mod2_space(n: int) -> np.ndarray:
    """All vectors of F2^n as rows (index = integer with bit i = coordinate i)."""
    idx = np.arange(2**n, dtype=np.int64)
    return ((idx[:, None] >> np.arange(n)) & 1).astype(np.int64)


def _pack(bits: np.ndarray) -> np.ndarray:
    """Pack a boolean (N, m) matrix into (N, ceil(m/64)) uint64 words."""
    nw = max(1, -(-bits.shape[1] // 64))
    out = np.zeros((bits.shape[0], nw), dtype=np.uint64)
    for j in range(bits.shape[1]):
        out[:, j // 64] |= bits[:, j].astype(np.uint64) << np.uint64(j % 64)
    return out


def rootless_sublattices(gram, k: int) -> list[list[list[int]]]:
    """Totally singular k-spaces C of M/2M (M even, odd det; singular: c.c = 0 mod 4,
    isotropic: c.c' even) whose orthogonal C^perp = B/2M contains no root of M, i.e. the
    sublattices B = {x in M : x.c even for c in C} of index 2^k with 2-elementary even
    discriminant F2^{2k} (Gauss index 0) and no roots. Returns bases of C (one per ordered
    basis found; empty list = none). Exhaustive over k <= 3."""
    g = np.array(sp.Matrix(gram).tolist(), dtype=np.int64)
    n = g.shape[0]
    assert int(round(np.linalg.det(g))) % 2
    roots = np.array(_roots(gram), dtype=np.int64)
    space = _mod2_space(n)
    norms = np.einsum("ij,jk,ik->i", space, g, space)
    sing = space[(norms % 4 == 0) & space.any(axis=1)]
    if len(roots) == 0:
        return [[sing[0].tolist()]] if k else [[]]
    rg = roots @ g % 2  # root pairings, row r -> r.G mod 2
    odd = (sing @ rg.T) % 2 == 1  # (singular vectors x roots): r.c odd
    words = _pack(odd)
    full = _pack(np.ones((1, odd.shape[1]), dtype=bool))[0]
    orth = (sing @ g @ sing.T) % 2 == 0
    out = []
    for i1 in range(len(sing)):
        w1 = words[i1]
        if k == 1:
            if np.array_equal(w1, full):
                out.append([sing[i1].tolist()])
            continue
        cand = np.nonzero(orth[i1] & (np.arange(len(sing)) > i1))[0]
        w12 = words[cand] | w1
        if k == 2:
            for j in cand[(w12 == full).all(axis=1)]:
                out.append([sing[i1].tolist(), sing[j].tolist()])
            continue
        for a, i2 in enumerate(cand):
            c3 = cand[a + 1:]
            c3 = c3[orth[i2, c3]]
            if len(c3) == 0:
                continue
            ok = ((words[c3] | w12[a]) == full).all(axis=1)
            for j in c3[ok]:
                out.append([sing[i1].tolist(), sing[i2].tolist(), sing[j].tolist()])
                if len(out) > 50:
                    return out
    return out


def _f2_kernel(a: np.ndarray) -> list[list[int]]:
    """F2-basis of {x : x a = 0 mod 2} for an (n, k) integer matrix a."""
    n = a.shape[0]
    m = (a.T % 2).astype(np.int64).tolist()  # k equations in n unknowns
    piv, r = [], 0
    for col in range(n):
        pr = next((i for i in range(r, len(m)) if m[i][col]), None)
        if pr is None:
            continue
        m[r], m[pr] = m[pr], m[r]
        for i in range(len(m)):
            if i != r and m[i][col]:
                m[i] = [(x + y) % 2 for x, y in zip(m[i], m[r], strict=True)]
        piv.append(col)
        r += 1
    out = []
    for fc in (c for c in range(n) if c not in piv):
        v = [0] * n
        v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = m[i][fc] % 2
        out.append(v)
    return out


def sublattice_gram(gram, cs: list[list[int]]) -> sp.Matrix:
    """Gram of B = {x in M : x.c even for c in cs}."""
    from strings4d.leech import _int_row_reduce

    gm = np.array(sp.Matrix(gram).tolist(), dtype=np.int64)
    n = gm.shape[0]
    a = gm @ np.array(cs, dtype=np.int64).T
    rows = [[2 * int(i == j) for j in range(n)] for i in range(n)] + _f2_kernel(a)
    h, _, rk = _int_row_reduce(np.array(rows, dtype=object))
    b = sp.Matrix(h[:rk])
    assert rk == n
    return b * sp.Matrix(gm.tolist()) * b.T


# ------------------------------------------------------- R323: the pairs with equal spectra

EQUAL_PAIRS = {
    (3, 76): ((7, -5, -5, 7), (-2, 4, -2, 4)),
    (5, 252): ((4, 1, -4, 5), (13, -8, -7, 8)),
}


def charpoly_on_narain(key: tuple) -> sp.Poly:
    """Characteristic polynomial of g on the whole Narain lattice Gamma^{22,6} (rank 28)."""
    from strings4d.core_eleven import model

    x = sp.Symbol("x")
    return sp.Poly(model(key)["g"].charpoly(x).as_expr(), x)


def b1_genus(key: tuple) -> tuple:
    """(rank, signature, |det|, disc invariants) of B1 = Gamma^g."""
    from strings4d.core_eleven import fixed_lattice

    _, g1 = fixed_lattice(key, 1)
    ev = np.linalg.eigvalsh(np.array(g1.tolist(), dtype=float))
    sig = (int((ev > 0).sum()), int((ev < 0).sum()))
    inv = disc_invariants(g1)
    return g1.shape[0], sig, abs(int(g1.det())), inv


def block_ranks(key: tuple) -> dict[str, int]:
    from strings4d.core_eleven import model

    a = cyclotomic_multiplicities(model(key)["frame"])
    return {"B1": a[1], "B2": a[2], "B3": 2 * a[3], "B6": 2 * a[6]}


def enhancement_data(key: tuple, bound: int = 2) -> dict[tuple, int]:
    """Massless untwisted vectors at special points of the vector moduli space. A vector of
    Gamma' = Gamma ∩ (B1 + B2 + B3) (no B6 part: B6 carries hypermultiplet moduli) splits as
    p = p_1 + p_rig; it gives a massless vector where (p_1)_R = 0 iff p^2 = 2, so
    p_1^2 = 2 - p_rig^2 > 0. Returns {(q(class of p_1) mod 2, p_rig^2): number of p_rig} over
    the vectors p_rig of the projection of Gamma' to the rigid part with p_rig^2 < bound."""
    from strings4d.core_eleven import model
    from strings4d.lattice_lift import integer_kernel
    from strings4d.leech import _int_row_reduce, short_vectors_exact

    m = model(key)
    g, gm = m["g"], m["gram"]
    n = g.shape[0]
    eye = sp.eye(n)
    p1 = sum((g**k for k in range(6)), sp.zeros(n)) / 6
    gp = integer_kernel((g**3 - eye) * (g + eye))
    a = gp * (eye - p1)
    den_a = int(sp.ilcm(*[x.q for x in a] + [1]))
    h, u, rk = _int_row_reduce(np.array((den_a * a).tolist(), dtype=object))
    w = sp.Matrix(h[:rk]) / den_a
    t = sp.Matrix(u[:rk])
    wg = w * gm * w.T
    den = int(sp.ilcm(*[x.q for x in wg]))
    vecs = short_vectors_exact([[int(x) for x in r] for r in (den * wg).tolist()],
                               bound * den - 1)
    out: dict[tuple, int] = {}
    for v in vecs:
        vv = sp.Matrix([list(v)])
        nn = (vv * wg * vv.T)[0]
        lam = vv * t * gp * p1
        key2 = ((lam * gm * lam.T)[0] % 2, nn)
        out[key2] = out.get(key2, 0) + 1
    return out


# ------------------------------------- R340-R343: extending the 6D 6A block (spectral flow)

SIXTH = F(1, 6)
G6_RIGHT = (F(1, 6), F(-1, 6), F(0))  # the 6D 6A model: symplectic on T^4, trivial on T^2


def _canon(v: tuple) -> tuple:
    """Representative of v mod 1 up to permutations and overall sign (as sixths 0..5)."""
    a = tuple(sorted(int(x * 6) % 6 for x in v))
    b = tuple(sorted((-int(x * 6)) % 6 for x in v))
    return min(a, b)


def supercharges(v: tuple) -> int:
    """4D supercharges preserved by the right rotation v of three planes, lifted to SU(3)
    (sum exactly 0; None if no such lift): 4 x the invariant weights s in {+-1/2}^3 of one
    chirality (even number of minus signs), s.v in Z."""
    w = [F(x) % 1 for x in v]
    # choose the lift with sum exactly 0 if possible: shift the last angle by an integer
    tot = sum(w)
    if tot.denominator != 1:
        return 0
    w[2] -= tot
    signs = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    return 4 * sum(1 for s in signs if (sum(F(si, 2) * wi for si, wi in zip(s, w, strict=True))
                                       ).denominator == 1)


def n1_order6_right_twists() -> list[tuple]:
    """All right rotations v in ((1/6)Z/Z)^3 of order exactly 6 that preserve exactly 4
    supercharges (N = 1), up to permutations of the planes and v -> -v (conjugation)."""
    import itertools
    from math import lcm

    out = set()
    for t in itertools.product(range(6), repeat=3):
        v = tuple(F(x, 6) for x in t)
        orders = [6 // np.gcd(x, 6) for x in t]
        if lcm(*orders) != 6 or supercharges(v) != 4:
            continue
        out.add(_canon(v))
    return sorted(out)


def k3_torus_splits(v: tuple) -> list[int]:
    """Planes j that can be the extra c = 3 block: v_j = +-1/6 (dz -> e^{+-2 pi i/6} dz) and
    the other two planes (the K3 block) give Omega_K3 the inverse phase, of order 6."""
    out = []
    for j in range(3):
        rest = sum(v[i] for i in range(3) if i != j)
        if v[j] % 1 in (SIXTH, 1 - SIXTH) and (rest + v[j]) % 1 == 0:
            out.append(j)
    return out


def extension_group(h: tuple) -> set[tuple]:
    """Right point group generated by the 6D 6A rotation and h (as sixths mod 6)."""
    gens = [tuple(int(x * 6) % 6 for x in G6_RIGHT), tuple(int(x * 6) % 6 for x in h)]
    grp = {(0, 0, 0)}
    frontier = [(0, 0, 0)]
    while frontier:
        new = []
        for x in frontier:
            for gg in gens:
                y = tuple((a + b) % 6 for a, b in zip(x, gg, strict=True))
                if y not in grp:
                    grp.add(y)
                    new.append(y)
        frontier = new
    return grp


def a2_disc_action() -> dict[str, int]:
    """Action of the rotations of A2 by 1/6, 1/3, 1/2 on A2*/A2 = F3 (as +-1): a right-only
    automorphism (trivial on the left) must act trivially on the glue F3 between the right
    A2(-1) and the left lattice at the Gepner point, so it can only rotate by 0 or +-1/3 in a
    glued plane."""
    gm = sp.Matrix([[2, -1], [-1, 2]])
    z6 = sp.Matrix([[1, 1], [-1, 0]])  # x -> x z6, order 6 (core-12, R315)
    assert z6 * gm * z6.T == gm and z6**6 == sp.eye(2) and z6**3 != sp.eye(2)
    dual = gm.inv().row(0)  # a generator of A2*/A2
    out = {}
    for name, r in (("1/6", z6), ("1/3", z6**2), ("1/2", z6**3)):
        img = dual * r  # coordinates in the A2 basis: in A2 iff integral
        if all(x.is_integer for x in img - dual):
            out[name] = 1
        else:
            assert all(x.is_integer for x in img + dual)
            out[name] = -1
    return out


# Library choice (core_nine.realize(SIX_A, 4, twist="Z6I"), deterministic search order): a
# rootless 6A x Z6-I model in D = 4.
SIX_A_Z6I = {"B1": ("A2(2)", "D4(3)"), "B2": ("A2(2)", "A2(2)"),
             "B3": ("A2", "A2(-1)", "A2(2)", "A2(2)", "A2(2)"),
             "B6": ("A2(-2)", "A2(-2)", "D4")}

# R342: D = 4 census with the Z6-I right twist (core_nine.census(4, "Z6I"), rigid filter, and
# core_nine.realize with tries=60; scratch run). Realized shapes (key (m1, m2, m3, m6)) with
# their library blocks and NSV degeneracies D_1..D_5; packing-excluded and open shapes.
Z6I_REALIZED = {
    (-1, 8, 3, 0): ({"B1": ("A2(2)", "E6(2)"), "B2": ("E8(2)",), "B3": ("A2(-2)", "E6"),
                     "B6": ("D4(-1)",)}, [3, 9, 2, 9, 3]),
    (2, 2, 2, 2): (SIX_A_Z6I, [1, 3, 2, 3, 1]),
    (1, 7, -3, 3): ({"B1": ("E6(2)",), "B2": ("A2(2)", "A2xD4"), "B3": ("A2(-1)",),
                     "B6": ("A2", "A2", "A2", "A2(-1)", "A2(-1)")}, [4, 1, 128, 1, 4]),
    (-1, -1, 3, 3): ({"B1": ("A2(2)",), "B2": ("A2(2)",), "B3": ("A2(-2)", "D4", "E8"),
                      "B6": ("A2", "D4", "D4(-1)")}, [27, 243, 8, 243, 27]),
    (-2, 4, -2, 4): ({"B1": ("A2(2)",), "B2": ("A2(2)", "E6*(3)"), "B3": ("A2(-2)", "D4"),
                      "B6": ("A2", "A2", "A2(-1)", "A2(-1)", "A2(2)", "A2(2)")},
                     [24, 3, 128, 3, 24]),
    (4, 1, -4, 5): ({"B1": ("A2(2)", "A2(2)"), "B2": ("A2(2)", "D4(3)"),
                     "B3": ("A2(-1)", "A2(2)"),
                     "B6": ("A2", "A2(-1)", "A2(-1)", "A2(2)", "E6")}, [2, 3, 128, 3, 2]),
    (7, -5, -5, 7): ({"B1": ("A2(2)",), "B2": ("A2(2)",), "B3": ("A2(-2)", "D4"),
                      "B6": ("A2", "D4", "D4(-1)", "E8")}, [3, 243, 128, 243, 3]),
}
Z6I_PACKING = [(-17, 16, 3, 0), (-10, 8, 6, 0), (11, 2, -1, 2), (17, -1, -3, 3),
               (14, -4, -2, 4), (10, -2, -6, 6), (13, -8, -7, 8)]
Z6I_OPEN = [(5, 5, 1, 1), (-11, 13, 1, 1), (-4, 5, 4, 1), (-5, 10, -1, 2), (-7, 2, 5, 2),
            (8, -1, 0, 3), (-8, 7, 0, 3), (5, -4, 1, 4), (1, -2, -3, 6)]
# Same run for Z6-II: 18 realized, 3 packing-excluded, 2 open.
Z6II_COUNTS = {"realized": 18, "packing": 3, "open": 2}
