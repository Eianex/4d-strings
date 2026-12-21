"""R250-R254, R302: the open P1 shape 1^-1 2^8 3^3, and a complete census of rootless left shapes.

Author: opus-5.5-high (2026-12-16). Note: notes/core-9.md. Only the primes 2 and 3.

Setting (as notes/core-h4.md, R218/R220): a light-cone heterotic lattice Gamma^{26-D,10-D}, even
and self-dual, with an isometry g of order 6. Its characteristic polynomial splits into the four
cyclotomic blocks Phi1 = x - 1, Phi2 = x + 1, Phi3 = x^2 + x + 1, Phi6 = x^2 - x + 1. The right
twist is either the T^4 rotation (1/6, -1/6, 0) (right char poly (x-1)^{6-D} Phi6^2, needs D <= 6)
or Z6-II (1/6, 1/3, -1/2) (right char poly (x-1)^{4-D} Phi2^2 Phi3 Phi6, needs D <= 4). The left
side is a generalised shape 1^m1 2^m2 3^m3 6^m6 on 24 bosons, i.e. eigenvalue multiplicities
(a1, a2, a3, a6) >= 0 with a1 + a2 + 2 a3 + 2 a6 = 24 and a1 >= D - 2 (the transverse directions).

"Rootless" means: the part of Gamma that is purely left-moving at a generic point of the moduli
space (the blocks with no right-moving component) has no vectors of norm 2.

Glue (resultants): Phi1-Phi2 over F2, Phi1-Phi3 over F3, Phi2-Phi6 over F3, Phi3-Phi6 over F4.
Every block's discriminant group is elementary and is glued entirely (Gamma is unimodular).

Exact arithmetic throughout (integers, Fractions, sympy). The only floating point is in Gauss
sums (rounded to 8th roots of unity, checked to 1e-9) and the Blichfeldt bound (margin 1e-9).
"""

from __future__ import annotations

import cmath
import itertools
from fractions import Fraction
from functools import cache
from math import gamma, gcd, isqrt, pi

import numpy as np
import sympy as sp

from strings4d.core_h4 import X, cyclotomic_multiplicities, order_of, vacuum

F = Fraction
TWISTS = {
    "T4": (F(1, 6), F(-1, 6), F(0)),
    "Z6II": (F(1, 6), F(1, 3), F(-1, 2)),
    "Z6I": (F(1, 6), F(1, 6), F(-1, 3)),  # R342 (core-13): right char poly (x-1)^{4-D} Phi3 Phi6^2
}
SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}
R220_SHAPE = {1: 1, 2: 7, 3: -3, 6: 3}
OPEN_P1_SHAPE = {1: -1, 2: 8, 3: 3, 6: 0}

# ----------------------------------------------------------------- arithmetic: R251 census


def right_energies(v: tuple, k: int) -> set[Fraction]:
    """Right-moving ground energies mod 1 in the theta^k sector over the GSO classes (as
    k3_narain.right_energies, for any right twist v of three complex planes)."""
    w = [k * x for x in v]
    bos = sum((x % 1) * (1 - x % 1) / 2 for x in w)
    ww = (F(0), *w)
    out = set()

    def energy(r):
        return (F(-1, 2) + bos + sum((ri + wi) ** 2 for ri, wi in zip(r, ww, strict=True)) / 2) % 1

    for r in itertools.product(range(-2, 3), repeat=4):
        if sum(r) % 2:
            out.add(energy(r))
    for s in itertools.product((F(1, 2), F(-1, 2), F(3, 2), F(-3, 2)), repeat=4):
        if sum(1 for x in s if x < 0) % 2 == 0:
            out.add(energy(s))
    return out


@cache
def _right_table(twist: str) -> dict[int, frozenset]:
    return {k: frozenset(right_energies(TWISTS[twist], k)) for k in range(1, 6)}


def level_matches(frame: dict[int, int], twist: str = "T4") -> bool:
    tab = _right_table(twist)
    return all(((6 // gcd(6, k)) * (vacuum(frame, k) - e)).denominator == 1
               for k in range(1, 6) for e in tab[k])


def frame_from_mults(a1: int, a2: int, a3: int, a6: int) -> dict[int, int]:
    return {1: a1 - a2 - a3 + a6, 2: a2 - a6, 3: a3 - a6, 6: a6}


def shape_str(frame: dict[int, int]) -> str:
    sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return "".join(f"{d}{str(m).translate(sup)}" for d, m in sorted(frame.items()) if m)


def census(dim: int, twist: str = "T4") -> list[dict]:
    """All generalised order-6 left shapes with nonnegative multiplicities, a1 >= D - 2, and
    vacuum level matching against the right twist in every sector (complete: the
    multiplicities are bounded by a1 + a2 + 2 a3 + 2 a6 = 24)."""
    out = []
    for a6 in range(13):
        for a3 in range(13):
            for a2 in range(25):
                a1 = 24 - a2 - 2 * a3 - 2 * a6
                if a1 < max(dim - 2, 0):
                    continue
                fr = frame_from_mults(a1, a2, a3, a6)
                if order_of(fr) != 6 or not level_matches(fr, twist):
                    continue
                out.append({"frame": fr, "mults": (a1, a2, a3, a6),
                            "P1": vacuum(fr) == F(-1, 6), "trace": fr[1]})
    return out


def _rotated(twist: str) -> dict[int, int]:
    """Number of right planes with angle of exact order 2, 3, 6 (generic twists, nosusy-angles)."""
    out = {2: 0, 3: 0, 6: 0}
    for x in TWISTS[twist]:
        d = (F(x) % 1).denominator
        if d > 1:
            out[d] += 1
    return out


def twist_fits(dim: int, twist: str) -> bool:
    """The right twist rotates 4 (T4) or 6 (Z6II) of the 10 - D right internal bosons."""
    return 10 - dim >= 2 * sum(_rotated(twist).values())


# ----------------------------------------------------------------- R252: rigid filter


HERMITE = {1: F(1), 2: F(4, 3), 3: F(2), 4: F(4), 5: F(8), 6: F(64, 3), 7: F(64), 8: F(256),
           24: F(4**24)}


def packing_allows(rank: int, det: int) -> bool:
    """Necessary for an even positive lattice of this rank and det to have minimum >= 4:
    gamma_n^n det >= 4^n, with the exact Hermite constants (n <= 8, 24) and otherwise
    Blichfeldt's bound gamma_n <= (2/pi) Gamma(2 + n/2)^(2/n)."""
    if rank == 0:
        return True
    if rank in HERMITE:
        return HERMITE[rank] * det >= 4**rank
    g = (2 / pi) * gamma(2 + rank / 2) ** (2 / rank)
    return g**rank * det >= 4**rank * (1 - 1e-9)


def block_signatures(mults: tuple, dim: int, twist: str = "T4") -> dict[str, tuple[int, int]]:
    a1, a2, a3, a6 = mults
    a1i = a1 - (dim - 2)
    if twist == "T4":
        return {"B1": (a1i, 6 - dim), "B2": (a2, 0), "B3": (2 * a3, 0), "B6": (2 * a6, 4)}
    if twist == "Z6I":
        return {"B1": (a1i, 4 - dim), "B2": (a2, 0), "B3": (2 * a3, 2), "B6": (2 * a6, 4)}
    if twist == "Z6II":
        return {"B1": (a1i, 4 - dim), "B2": (a2, 2), "B3": (2 * a3, 2), "B6": (2 * a6, 2)}
    rot = _rotated(twist)  # generic right twist (nosusy_angles): 2 real directions per plane
    return {"B1": (a1i, 10 - dim - 2 * sum(rot.values())), "B2": (a2, 2 * rot[2]),
            "B3": (2 * a3, 2 * rot[3]), "B6": (2 * a6, 2 * rot[6])}


def rigid_filter(mults: tuple, dim: int, twist: str = "T4") -> dict:
    """For every purely-left (rigid) block: rank, largest determinant the glue allows, and
    whether a rootless lattice is allowed by Hermite/Blichfeldt. Glue dimensions:
    x (F2, B1-B2) <= min(rk1, rk2); y (F3, B1-B3) <= min(rk1, rk3/2); z (F3, B2-B6) <=
    min(rk2, rk6/2); w (F4, B3-B6) <= min(rk3/2, rk6/2)."""
    sig = block_signatures(mults, dim, twist)
    rk = {b: sum(s) for b, s in sig.items()}
    x = min(rk["B1"], rk["B2"])
    y = min(rk["B1"], rk["B3"] // 2)
    z = min(rk["B2"], rk["B6"] // 2)
    w = min(rk["B3"] // 2, rk["B6"] // 2)
    maxdet = {"B1": 2**x * 3**y, "B2": 2**x * 3**z, "B3": 3**y * 4**w, "B6": 3**z * 4**w}
    out = {}
    for b, (pos, neg) in sig.items():
        if neg == 0 and (b != "B1" or pos > 0) and pos > 0:
            out[b] = (pos, maxdet[b], packing_allows(pos, maxdet[b]))
    return out


def rigid_excluded(mults: tuple, dim: int, twist: str = "T4") -> str | None:
    """Reason a shape has no rootless model in this D, or None if the rigid filter passes."""
    rf = rigid_filter(mults, dim, twist)
    bad = [b for b, v in rf.items() if not v[2]]
    if bad:
        return "packing(" + ",".join(bad) + ")"
    if "B3" in rf and rf["B3"][0] == 6 and forced_dets(6, rf["B3"][1]) == [432]:
        return "R250"
    return None


def _gauss3_ok(k: int, dim: int) -> bool:
    """Gauss-sum index (mod 8) of some 3-elementary form of this F3-dimension: 0 for dim 0,
    otherwise 2 dim or 2 dim + 4 (each <2/3> gives 2, each <4/3> gives 6)."""
    return k % 8 == 0 if dim == 0 else k % 4 == (2 * dim) % 4


def binary_rootless(det: int) -> list[sp.Matrix]:
    """All reduced even positive binary forms [[a, b], [b, c]] of this det with minimum >= 4."""
    out = []
    for a in range(4, isqrt(4 * det // 3) + 1, 2):
        for b in range(-(a // 2), a // 2 + 1):
            if (det + b * b) % a == 0:
                c = (det + b * b) // a
                if c >= a and c % 2 == 0:
                    out.append(sp.Matrix([[a, b], [b, c]]))
    return out


def gauss2(gram: sp.Matrix) -> int | None:
    """Gauss index (mod 8) of the 2-part of the discriminant form, None if not elementary."""
    from strings4d.rootless_six_a import Disc

    d = Disc(gram)
    el = d.p_part(2)
    if not all(Disc.order(x) in (1, 2) for x in el):
        return None
    s = sum(cmath.exp(1j * pi * float(d.q(x))) for x in el) / len(el) ** 0.5
    return round((cmath.phase(s) / (2 * pi)) * 8) % 8


def glue_options(mults: tuple, dim: int) -> list[tuple[int, int, int, int, int]]:
    """R252 (T4 twist). Glue dimensions (x, y, z, w) and the Gauss index k2 of the F2-glue
    allowed by: integral NSV degeneracies D_1^2 = 2^{a2-x} 3^{a3-y}, D_2^2 = 3^{a3+a6+2-y-z},
    D_3^2 = 2^{a2+2(a6+2)-x-2w}; packing (Hermite/Blichfeldt) for every rigid block with its
    exact det; momentum level matching in the theta sector (n = 6), which makes the F2-glue
    even (delta = 0, so x even and k2 in {0, 4}); and Milgram's formula
    signature = Gauss index (mod 8) for B2 (a2 = k2 + k3(B2)), B3 (2 a3 = 4w + k3(B3): an
    F4-space carries w copies of the anisotropic plane, index 4 each) and B6 (2 a6 - 4 =
    -k3(B2) - 4w). In D = 6 a rigid B1 of rank <= 2 is enumerated and its own k2 imposed."""
    sig = block_signatures(mults, dim, "T4")
    rk = {b: sum(v) for b, v in sig.items()}
    _, a2, a3, a6 = mults
    c6 = a6 + 2
    out = []
    for x in range(0, min(rk["B1"], a2) + 1, 2):
        for y in range(min(rk["B1"], a3) + 1):
            for z in range(min(a2, c6) + 1):
                for w in range(min(a3, c6) + 1):
                    exps = [a2 - x, a3 - y, a3 + c6 - y - z, a2 + 2 * c6 - x - 2 * w]
                    if any(e < 0 or e % 2 for e in exps):
                        continue
                    if not (packing_allows(a2, 2**x * 3**z)
                            and packing_allows(2 * a3, 3**y * 4**w)):
                        continue
                    if 2 * a3 == 6 and 3**y * 4**w == 432:  # R250: no rootless such B3
                        continue
                    k2s = (0,) if x == 0 else (0, 4)
                    if dim == 6:
                        if not packing_allows(rk["B1"], 2**x * 3**y):
                            continue
                        if 0 < rk["B1"] <= 2:
                            forms = binary_rootless(2**x * 3**y) if rk["B1"] == 2 else []
                            k2s = tuple(sorted({(-gauss2(f)) % 8 for f in forms
                                                if gauss2(f) is not None} & set(k2s)))
                    for k2 in k2s:
                        if not _gauss3_ok(a2 - k2, z) or not _gauss3_ok(2 * a3 - 4 * w, y):
                            continue
                        if (2 * a6 - 4 + a2 - k2 + 4 * w) % 8:
                            continue
                        out.append((x, y, z, w, k2))
    return out


def forced_dets(rank: int, maxdet: int) -> list[int]:
    """Divisors 3^b 4^a of maxdet (Eisenstein glue) that Hermite allows for minimum 4."""
    out = []
    for a in range(12):
        for b in range(12):
            d = 4**a * 3**b
            if maxdet % d == 0 and packing_allows(rank, d):
                out.append(d)
    return sorted(set(out))


# --------------------------------------------- R250: the Eisenstein lattice of 1^-1 2^8 3^3


def herm_gram(h: list[int], off: dict[tuple[int, int], tuple[int, int]]) -> np.ndarray:
    """Real Gram (trace form) of a Hermitian Z[omega]-lattice in the basis e1, w e1, e2, w e2, ...
    Diagonal h_i gives the block h_i A2; the pair (p, q) = (e_i.e_j, e_i.(w e_j)) gives the block
    [[p, q], [-p - q, p]] (the general omega-invariant integral pairing)."""
    n = len(h)
    g = np.zeros((2 * n, 2 * n), dtype=np.int64)
    for i in range(n):
        g[2 * i:2 * i + 2, 2 * i:2 * i + 2] = [[2 * h[i], -h[i]], [-h[i], 2 * h[i]]]
    for (i, j), (p, q) in off.items():
        b = np.array([[p, q], [-p - q, p]])
        g[2 * i:2 * i + 2, 2 * j:2 * j + 2] = b
        g[2 * j:2 * j + 2, 2 * i:2 * i + 2] = b.T
    return g


def kernel_lattice_of_functional(weight: int) -> sp.Matrix:
    """L = {x in Z[w]^3 : phi(x) = 0 mod 2}, phi = (1, ..., 1, 0, ...) with `weight` ones, i.e.
    the kernel of an F4-functional on I_3 / 2 I_3 (every functional is one of these up to
    Aut(I_3) = monomial matrices with unit entries, since Z[w]^* -> F4^* is onto).
    Returned as a real Gram in the omega-pair basis."""
    # Z[w]-basis of L as vectors in Z[w]^3 (entries a + b w stored as (a, b))
    gens = {1: [(2, 0, 0), (0, 1, 0), (0, 0, 1)],
            2: [(1, 1, 0), (2, 0, 0), (0, 0, 1)],
            3: [(1, 1, 0), (0, 1, 1), (2, 0, 0)]}[weight]
    # real basis: v and w v for each generator; coordinates in the real basis of I_3
    w_mat = np.array([[0, 1], [-1, -1]])  # multiplication by w on (1, w) coordinates (row conv.)
    rows = []
    for v in gens:
        base = np.zeros(6, dtype=np.int64)
        for i, c in enumerate(v):
            base[2 * i] = c
        rows.append(base)
        wv = np.zeros(6, dtype=np.int64)
        for i in range(3):
            wv[2 * i:2 * i + 2] = base[2 * i:2 * i + 2] @ w_mat
        rows.append(wv)
    b = np.array(rows)
    a2_3 = herm_gram([1, 1, 1], {})
    return sp.Matrix((b @ a2_3 @ b.T).tolist())


def smith_invariants(gram: sp.Matrix) -> list[int]:
    from sympy.matrices.normalforms import smith_normal_form

    snf = smith_normal_form(gram, domain=sp.ZZ)
    return sorted(abs(int(snf[i, i])) for i in range(gram.shape[0]) if abs(int(snf[i, i])) != 1)


def min_norm(gram: sp.Matrix, bound: int = 4) -> int:
    """Minimum norm of a positive-definite even lattice if it is < bound, else bound."""
    from strings4d.rootless_six_a import count_short

    for m in range(2, bound, 2):
        if count_short(gram, m):
            return m
    return bound


def r250_genus_classification() -> dict:
    """R250. A rigid Phi3 block for 1^-1 2^8 3^3 is a rank-3 Hermitian Z[w]-lattice L with real
    det 432 and discriminant F4^2 + F3^3. Proof that none is rootless:
    (i) the F4^2 part carries a nondegenerate Hermitian form over F4, so it has an isotropic
        F4-line; the overlattice L' is even, Z[w]-stable, of real det 27, and w acts trivially
        on its F3^3 (the glue to Phi1 needs it), so L'^# = L': unimodular Hermitian, rank 3;
    (ii) unimodular rank 3 => I_3 (Hermite: a norm-2 real vector exists in rank 6 det 27 and in
        rank 4 det 9, and a unimodular vector splits off);
    (iii) so L is the kernel of an F4-functional on I_3/2I_3, of weight 1, 2 or 3. The three
        cases are computed here: weight 1 and 3 have discriminant 2-part (Z/4)^2 (wrong genus),
        weight 2 is A2 + A2(2)^2, the only lattice of the genus, and it has roots."""
    out = {}
    for wgt in (1, 2, 3):
        gm = kernel_lattice_of_functional(wgt)
        out[wgt] = {"det": int(gm.det()), "invariants": smith_invariants(gm),
                    "min": min_norm(gm)}
    hermite = {"rank6_det27_min2": HERMITE[6] * 27 < 4**6, "rank4_det9_min2": HERMITE[4] * 9 < 4**4}
    return {"kernels": out, "hermite": hermite}


def r250_brute_force(rng: int = 2, hmax: int = 3) -> dict:
    """Independent (not exhaustive) check: all omega-invariant even Grams with diagonal
    h = (2, h2, h3), 2 <= h2 <= h3 <= hmax and pairings in [-rng, rng], filtered by det 432 and
    minimum 4: their discriminant invariants. Rootless lattices of det 432 exist, but always
    with a 2-part (Z/4)^2, never F4^2 (the exhaustive statement is r250_genus_classification)."""
    found: dict[tuple, int] = {}
    pairs = [(0, 1), (0, 2), (1, 2)]
    rr = range(-rng, rng + 1)
    for h2 in range(2, hmax + 1):
        for h3 in range(h2, hmax + 1):
            for offs in itertools.product(itertools.product(rr, rr), repeat=3):
                g = herm_gram([2, h2, h3], dict(zip(pairs, offs, strict=True)))
                if round(np.linalg.det(g)) != 432 or np.linalg.eigvalsh(g).min() <= 0:
                    continue
                gm = sp.Matrix(g.tolist())
                if min_norm(gm) < 4:
                    continue
                inv = tuple(smith_invariants(gm))
                found[inv] = found.get(inv, 0) + 1
    return found


# ---------------------------------------------------------- R253: library and glue search

R60 = sp.Matrix([[1, 1], [-1, 0]])  # zeta6 on (e, w e)
A2 = sp.Matrix([[2, -1], [-1, 2]])
U = sp.Matrix([[0, 1], [1, 0]])


def _m(a) -> sp.Matrix:
    return sp.Matrix(np.asarray(a).tolist())


@cache
def _herm_root_lattices() -> dict[str, sp.Matrix]:
    """D4, E6, E8 as Hermitian Z[w]-lattices (h_ii = 1), found by search; even positive
    lattices of rank 4, 6, 8 with det 4, 3, 1 are unique."""
    out = {}
    for name, n, det in (("D4", 2, 4), ("E6", 3, 3), ("E8", 4, 1)):
        pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        for offs in itertools.product(itertools.product((-1, 0, 1), repeat=2), repeat=len(pairs)):
            g = herm_gram([1] * n, dict(zip(pairs, offs, strict=True)))
            if round(np.linalg.det(g)) == det and np.linalg.eigvalsh(g).min() > 0:
                out[name] = _m(g)
                break
    return out


def cartan(kind: str) -> sp.Matrix:
    """Gram matrices of D6 and E7 (simply laced Cartan matrices)."""
    n, edges = {"D6": (6, [(0, 1), (1, 2), (2, 3), (3, 4), (3, 5)]),
                "E7": (7, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (2, 6)])}[kind]
    m = 2 * sp.eye(n)
    for i, j in edges:
        m[i, j] = m[j, i] = -1
    return m


def _zeta(n: int) -> sp.Matrix:
    return sp.diag(*([R60] * n))


def atom(name: str) -> tuple[sp.Matrix, sp.Matrix | None]:
    """(Gram, zeta6) of a library lattice; zeta6 is None if no fixed-point-free order-6
    structure is provided. Hermitian atoms are in the pair basis (e, w e)."""
    hr = _herm_root_lattices()
    herm = {
        "A2": (A2, 1), "A2(2)": (2 * A2, 1), "A2(-1)": (-A2, 1), "A2(-2)": (-2 * A2, 1),
        "D4": (hr["D4"], 2), "D4(-1)": (-hr["D4"], 2), "D4(3)": (3 * hr["D4"], 2),
        "E6": (hr["E6"], 3), "E6(-1)": (-hr["E6"], 3), "E6(2)": (2 * hr["E6"], 3),
        "E8": (hr["E8"], 4), "E8(-1)": (-hr["E8"], 4), "E8(2)": (2 * hr["E8"], 4),
        "A2xA2": (sp.Matrix(sp.kronecker_product(A2, A2)), 2),
        "A2xD4": (sp.Matrix(sp.kronecker_product(sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1],
                                                             [0, -1, 2, 0], [0, -1, 0, 2]]),
                                                  A2)), 4),
        "HH": (_m(herm_gram([0, 0], {(0, 1): (0, -1)})), 2),
        "A2xU": (sp.Matrix(sp.kronecker_product(U, A2)), 2),
        "A2xD6": (sp.Matrix(sp.kronecker_product(cartan("D6"), A2)), 6),
        "A2xE7": (sp.Matrix(sp.kronecker_product(cartan("E7"), A2)), 7),
        "A2xU(2)": (sp.Matrix(sp.kronecker_product(2 * U, A2)), 2),
        "E8(3)": (3 * hr["E8"], 4),
    }
    if name in herm:
        gm, n = herm[name]
        z = _zeta(n)
        if name == "A2xA2":  # A2 (x) A2 in the pair basis: second factor carries w
            z = sp.Matrix(sp.kronecker_product(sp.eye(2), R60))
        return gm, z
    if name == "E6*(3)":
        e6 = hr["E6"]
        return 3 * e6.inv(), _zeta(3).inv().T
    plain = {
        "U": U, "U(2)": 2 * U, "U(3)": 3 * U, "U(6)": 6 * U,
        "<6>": sp.Matrix([[6]]), "<-6>": sp.Matrix([[-6]]), "<2>": sp.Matrix([[2]]),
        "<-2>": sp.Matrix([[-2]]),
    }
    return plain[name], None


ROOTLESS_PLAIN = ["<6>", "A2(2)", "D4(3)", "E6*(3)", "E6(2)", "A2xD4", "E8(2)", "E8(3)",
                  "A2xD6", "A2xE7"]
ROOTLESS_HERM = ["A2(2)", "D4(3)", "E6*(3)", "E6(2)", "A2xD4", "E8(2)", "E8(3)", "A2xD6",
                 "A2xE7"]
INDEF_PLAIN = ["U", "U(2)", "U(3)", "U(6)", "<2>", "<-2>", "<6>", "<-6>", "A2", "A2(-1)",
               "A2(2)", "A2(-2)", "D4", "D4(-1)", "E6", "E6(-1)", "E8", "E8(-1)", "D4(3)"]
INDEF_HERM = ["HH", "A2xU", "A2xU(2)", "A2", "A2(-1)", "A2(2)", "A2(-2)", "D4", "D4(-1)", "E6",
              "E6(-1)", "E8", "E8(-1)"]


def _signature(gm: sp.Matrix) -> tuple[int, int]:
    ev = np.linalg.eigvalsh(np.array(gm.tolist(), dtype=float))
    return int((ev > 0).sum()), int((ev < 0).sum())


@cache
def atom_data(name: str) -> dict:
    """Signature, rank and discriminant invariants per prime: (F_p-dimension, parity delta for
    p = 2, Gauss-sum index k with gamma = e^{2 pi i k / 8}); None if the p-part is not
    elementary."""
    from strings4d.rootless_six_a import Disc

    gm, z = atom(name)
    d = Disc(gm)
    inv = {}
    for p in (2, 3):
        el = d.p_part(p)
        dim = round(np.log(len(el)) / np.log(p))
        elementary = all(Disc.order(x) in (1, p) for x in el)
        if not elementary:
            inv[p] = None
            continue
        s = sum(cmath.exp(1j * pi * float(d.q(x))) for x in el) / len(el) ** 0.5
        k = round((cmath.phase(s) / (2 * pi)) * 8) % 8
        assert abs(s - cmath.exp(2j * pi * k / 8)) < 1e-9
        delta = int(any(d.q(x).denominator != 1 for x in el)) if p == 2 else 0
        inv[p] = (dim, delta, k)
    # glue to Phi1 (B3) or Phi2 (B6) needs omega = 1 on the 3-part (resultant module F3)
    triv = True
    if z is not None:
        om = np.array((z**2).tolist(), dtype=np.int64)
        triv = all(((np.array(v) @ om - np.array(v)) % 3 == 0).all() for v in p_kernel(gm, 3))
    return {"sig": _signature(gm), "rank": gm.shape[0], "inv": inv, "omega_trivial_3": triv}


def combine(names: tuple[str, ...]) -> dict | None:
    """Invariants of a direct sum (dims add, delta ORs, Gauss indices add mod 8)."""
    pos = neg = 0
    inv = {2: (0, 0, 0), 3: (0, 0, 0)}
    for n in names:
        a = atom_data(n)
        pos += a["sig"][0]
        neg += a["sig"][1]
        for p in (2, 3):
            if a["inv"][p] is None:
                return None
            d0, e0, k0 = inv[p]
            d1, e1, k1 = a["inv"][p]
            inv[p] = (d0 + d1, e0 | e1, (k0 + k1) % 8)
    return {"sig": (pos, neg), "inv": inv}


def _multisets(atoms: list[str], sig: tuple[int, int], max_parts: int = 8):
    """Multisets of atoms with total signature sig (bounded number of parts)."""
    data = [(a, atom_data(a)["sig"]) for a in atoms]
    data = [x for x in data if sum(x[1]) > 0]

    def rec(i, left, acc):
        if left == (0, 0):
            yield tuple(acc)
            return
        if i == len(data) or len(acc) >= max_parts:
            return
        name, (p, n) = data[i]
        k = 0
        while k * p <= left[0] and k * n <= left[1] and len(acc) + k <= max_parts:
            yield from rec(i + 1, (left[0] - k * p, left[1] - k * n), acc + [name] * k)
            k += 1

    yield from rec(0, sig, [])


def _anti(inv: dict) -> dict:
    return {p: (v[0], v[1], (-v[2]) % 8) for p, v in inv.items()}


def search_blocks(mults: tuple, dim: int, limit: int = 1, twist: str = "T4"):
    """Library search for rootless models: yields dicts {block: atom names} whose discriminant
    invariants match for all four glues. Rigid (purely left) blocks use rootless atoms."""
    sig = block_signatures(mults, dim, twist)

    def lib(block, herm):
        if sig[block][1] == 0:
            return ROOTLESS_HERM if herm else ROOTLESS_PLAIN
        return INDEF_HERM if herm else INDEF_PLAIN

    b1_atoms = lib("B1", False)

    def herm_ok(names):
        return [a for a in names if atom_data(a)["omega_trivial_3"]]
    found = 0
    b2_list = [c for c in _multisets(lib("B2", False), sig["B2"]) if combine(c)]
    b3_list = [c for c in _multisets(herm_ok(lib("B3", True)), sig["B3"]) if combine(c)]
    b1_list = [c for c in _multisets(b1_atoms, sig["B1"]) if combine(c)]
    b6_list = [c for c in _multisets(herm_ok(INDEF_HERM), sig["B6"]) if combine(c)]
    idx1: dict = {}
    for c in b1_list:
        inv = combine(c)["inv"]
        idx1.setdefault((inv[2], inv[3]), []).append(c)
    idx6: dict = {}
    for c in b6_list:
        inv = combine(c)["inv"]
        idx6.setdefault((inv[3], inv[2]), []).append(c)
    for c2 in b2_list:
        i2 = combine(c2)["inv"]
        for c3 in b3_list:
            i3 = combine(c3)["inv"]
            t1 = (_anti(i2)[2], _anti(i3)[3])
            t6 = (_anti(i2)[3], _anti(i3)[2])
            for c1 in idx1.get(t1, []):
                for c6 in idx6.get(t6, []):
                    yield {"B1": c1, "B2": c2, "B3": c3, "B6": c6}
                    found += 1
                    if found >= limit:
                        return


def assemble(choice: dict, omega_power: int = 2) -> dict:
    """Block-diagonal (Gram, g) per block: g = 1 on B1, -1 on B2, w^{+-1} on B3, zeta6 on B6."""
    out = {}
    for b, names in choice.items():
        grams, gs = [], []
        for n in names:
            gm, z = atom(n)
            grams.append(gm)
            k = gm.shape[0]
            if b == "B1":
                gs.append(sp.eye(k))
            elif b == "B2":
                gs.append(-sp.eye(k))
            elif b == "B3":
                gs.append(z**omega_power)
            else:
                gs.append(z)
        if grams:
            out[b] = (sp.diag(*grams), sp.diag(*gs))
    return out


def glue_plan(blocks: dict) -> tuple:
    plan = []
    for src, p, tgt in (("B2", 2, "B1"), ("B3", 3, "B1"), ("B2", 3, "B6"), ("B3", 2, "B6")):
        if src in blocks and tgt in blocks and p_kernel(blocks[src][0], p):
            plan.append((src, p, tgt))
    return tuple(plan)


def p_kernel(gram: sp.Matrix, p: int) -> list[tuple[int, ...]]:
    """F_p-basis of {v : v G = 0 mod p}: the elementary p-part of the discriminant group is
    {v / p} (valid when that p-part is elementary, which every glued block here satisfies)."""
    # Gaussian elimination over F_p (G is symmetric, so v G = 0 <=> G v^T = 0)
    a = [list(r) for r in (np.array(gram.tolist(), dtype=np.int64) % p).tolist()]
    n = len(a)
    piv_cols, r = [], 0
    for c in range(n):
        pr = next((i for i in range(r, n) if a[i][c] % p), None)
        if pr is None:
            continue
        a[r], a[pr] = a[pr], a[r]
        inv = pow(a[r][c], -1, p)
        a[r] = [(x * inv) % p for x in a[r]]
        for i in range(n):
            if i != r and a[i][c] % p:
                f = a[i][c]
                a[i] = [(x - f * y) % p for x, y in zip(a[i], a[r], strict=True)]
        piv_cols.append(c)
        r += 1
    free = [c for c in range(n) if c not in piv_cols]
    basis = []
    for fc in free:
        v = [0] * n
        v[fc] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = (-a[i][fc]) % p
        basis.append(tuple(v))
    return basis


class _Form:
    """Elementary p-part {v/p} of a lattice discriminant with its form and g-action."""

    def __init__(self, gram: sp.Matrix, g: sp.Matrix, p: int):
        self.p = p
        self.gm = np.array(gram.tolist(), dtype=object)
        self.g = np.array(g.tolist(), dtype=object)
        self.basis = p_kernel(gram, p)
        self.elements = self._span(self.basis)

    def _span(self, basis):
        out = {tuple([0] * self.gm.shape[0])}
        for b in basis:
            out = {tuple((x + c * y) % self.p for x, y in zip(v, b, strict=True))
                   for v in out for c in range(self.p)}
        return sorted(out)

    def q(self, v) -> Fraction:
        a = np.array(v, dtype=object)
        return F(int(a @ self.gm @ a), self.p**2) % 2

    def b(self, v, w) -> Fraction:
        return F(int(np.array(v, dtype=object) @ self.gm @ np.array(w, dtype=object)),
                 self.p**2) % 1

    def act(self, v):
        return tuple(int(x) % self.p for x in np.array(v, dtype=object) @ self.g)


def _add_mod(v, w, c, p):
    return tuple((x + c * y) % p for x, y in zip(v, w, strict=True))


def equivariant_anti_isometry(src: _Form, tgt: _Form) -> list | None:
    """Pairs (x, y) along an F_p-basis of src.elements of a g-equivariant isomorphism onto
    tgt.elements with q(y) = -q(x), b(y, y') = -b(x, x'). Backtracking over module generators."""
    p = src.p
    if len(src.elements) != len(tgt.elements):
        return None
    full = len(src.elements)
    cand = [y for y in tgt.elements if any(y)]

    def extend(pairs, span):
        if len(span) == full:
            return pairs
        x = next(v for v in src.elements if v not in span)
        for y in cand:
            if tgt.q(y) != (-src.q(x)) % 2:
                continue
            new_pairs, new_span, ok = list(pairs), dict(span), True
            xv, yv = x, y
            for _ in range(6):
                if xv in new_span:
                    if new_span[xv] != yv:
                        ok = False
                    break
                if tgt.q(yv) != (-src.q(xv)) % 2 or any(
                        tgt.b(yv, yy) != (-src.b(xv, xx)) % 1 for xx, yy in new_pairs):
                    ok = False
                    break
                new_pairs.append((xv, yv))
                ext = {}
                for s, t in new_span.items():
                    for c in range(1, p):
                        ext[_add_mod(s, xv, c, p)] = _add_mod(t, yv, c, p)
                if len(set(ext.values()) | set(new_span.values())) != len(new_span) + len(ext):
                    ok = False
                    break
                new_span.update(ext)
                xv, yv = src.act(xv), tgt.act(yv)
            if ok:
                res = extend(new_pairs, new_span)
                if res is not None:
                    return res
        return None

    zero = tuple([0] * src.gm.shape[0])
    return extend([], {zero: tuple([0] * tgt.gm.shape[0])})


def glue(blocks: dict, plan: tuple) -> dict | None:
    """Glue blocks {name: (Gram, g)} along plan ((src, p, tgt), ...); None if some p-part has
    no g-equivariant anti-isometry."""
    import math

    from strings4d.leech import _int_row_reduce

    names = list(blocks)
    sizes = [blocks[n][0].shape[0] for n in names]
    offs = dict(zip(names, np.cumsum([0, *sizes[:-1]]).tolist(), strict=True))
    total = sum(sizes)
    gtot = sp.diag(*[blocks[n][0] for n in names])
    rtot = sp.diag(*[blocks[n][1] for n in names])
    rows = []
    for src, p, tgt in plan:
        pairs = equivariant_anti_isometry(_Form(*blocks[src], p), _Form(*blocks[tgt], p))
        if pairs is None:
            return None
        for x, y in pairs:
            row = [F(0)] * total
            for i, v in enumerate(x):
                row[offs[src] + i] = F(v, p)
            for i, v in enumerate(y):
                row[offs[tgt] + i] = F(v, p)
            rows.append(row)
    den = 1
    for row in rows:
        for v in row:
            den = math.lcm(den, v.denominator)
    gens = [[den * int(i == j) for j in range(total)] for i in range(total)]
    gens += [[int(v * den) for v in row] for row in rows]
    h, _, rank = _int_row_reduce(gens)
    assert rank == total
    basis = sp.Matrix(h[:total]) / den
    return {"gram": basis * gtot * basis.T, "g": basis * rtot * basis.inv()}


def build(choice: dict) -> dict | None:
    """Glue the chosen blocks; tries both w and w^2 on B3 (the F4-glue to B6 must intertwine
    them). Returns the model or None if no equivariant anti-isometry exists."""
    for op in (2, 4):
        bl = assemble(choice, op)
        m = glue(bl, glue_plan(bl))
        if m is not None:
            m["blocks"] = choice
            return m
    return None


def _right_charpoly(dim: int, twist: str = "T4"):
    if twist == "T4":
        return (X - 1) ** (6 - dim) * (X**2 - X + 1) ** 2
    if twist == "Z6I":
        return (X - 1) ** (4 - dim) * (X**2 + X + 1) * (X**2 - X + 1) ** 2
    rot = _rotated(twist)
    return ((X - 1) ** (10 - dim - 2 * sum(rot.values())) * (X + 1) ** (2 * rot[2])
            * (X**2 + X + 1) ** rot[3] * (X**2 - X + 1) ** rot[6])


def model_checks(m: dict, frame: dict[int, int], dim: int, twist: str = "T4") -> dict:
    """Even self-dual Gamma^{26-D,10-D}; g of order 6 with char poly = left (shape minus the
    transverse directions) x right (T4); vacuum and momentum level matching in all sectors;
    integral NSV degeneracies; lambda.g^3 lambda even; rootless: Gamma ∩ ker Phi2(g) and
    Gamma ∩ ker Phi3(g) have no norm-2 vectors, nor (in D = 6, where it is rigid) the invariant
    lattice, so that m1 is the trace of g on the weight-one currents (R186). Mixed roots of the
    whole rigid part are reported (rigid_roots_total): g permutes them (level > 1, R216)."""
    from strings4d.lattice_lift import integer_kernel
    from strings4d.rootless_six_a import count_short

    gm, r = m["gram"], m["g"]
    n = gm.shape[0]
    one = sp.eye(n)
    left = sp.prod([(X**d - 1) ** k for d, k in frame.items()]) / (X - 1) ** (dim - 2)
    expect = sp.expand(sp.cancel(left * _right_charpoly(dim, twist)))
    out = {
        "even_unimodular": all(v.is_integer for v in gm) and abs(int(gm.det())) == 1
        and all(int(gm[i, i]) % 2 == 0 for i in range(n)),
        "signature": _signature(gm) == (26 - dim, 10 - dim),
        "isometry": all(v.is_integer for v in r) and r * gm * r.T == gm,
        "order6": r**6 == one and r**3 != one and r**2 != one,
        "charpoly": sp.expand(r.charpoly(X).as_expr() - expect) == 0,
    }
    tab = _right_table(twist)
    sectors = []
    for k in range(1, 6):
        nk = 6 // gcd(6, k)
        ker = integer_kernel(r**k - one)
        ik = ker * gm * ker.T if ker.shape[0] else sp.Matrix([[1]])  # empty: unimodular
        inv = ik.inv() if ker.shape[0] else sp.zeros(1, 1)
        m_ok = all((nk * inv[i, i] / 2).q == 1 for i in range(inv.shape[0])) and all(
            (nk * inv[i, j]).q == 1 for i in range(inv.shape[0]) for j in range(i))
        p = sp.Poly((r**k).charpoly(X).as_expr(), X)
        while p.eval(1) == 0:
            p = sp.Poly(sp.quo(p.as_expr(), X - 1), X)
        d2 = F(abs(int(p.eval(1))), abs(int(ik.det())))
        el = vacuum(frame, k)
        sectors.append({
            "k": k,
            "vacuum_ok": all((nk * (el - e)).denominator == 1 for e in tab[k]),
            "momenta_ok": m_ok,
            "D": isqrt(d2.numerator) if d2.denominator == 1
            and isqrt(d2.numerator) ** 2 == d2.numerator else None,
        })
    out["sectors_ok"] = all(s["vacuum_ok"] and s["momenta_ok"] and s["D"] for s in sectors)
    out["D"] = [s["D"] for s in sectors]
    q = gm * (r**3).T
    out["even_power"] = all(q[i, i] % 2 == 0 for i in range(n))
    sig = block_signatures((0, 0, 0, 0), dim, twist)  # only the right-moving ranks matter
    parts = [part for part, b in ((r - one, "B1"), (r + one, "B2"), (r**2 + r + one, "B3"))
             if sig[b][1] == 0]
    roots = []
    for part in parts:
        kr = integer_kernel(part)
        roots.append(count_short(kr * gm * kr.T, 2) if kr.shape[0] else 0)
    out["rootless"] = not any(roots)
    out["ok"] = all(v for k, v in out.items() if k not in ("D",))
    if twist == "T4" and dim == 6:  # whole rigid part: mixed roots are permuted by g (level > 1)
        kr = integer_kernel((r - one) * (r + one) * (r**2 + r + one))
        out["rigid_roots_total"] = count_short(kr * gm * kr.T, 2)
    return out


def realize(frame: dict[int, int], dim: int, tries: int = 40, twist: str = "T4") -> dict | None:
    """First library model for this shape in dimension D that passes model_checks."""
    a = cyclotomic_multiplicities(frame)
    mults = (a[1], a[2], a[3], a[6])
    for choice in search_blocks(mults, dim, limit=tries, twist=twist):
        m = build(choice)
        if m is None:
            continue
        c = model_checks(m, frame, dim, twist)
        if c["ok"]:
            return {"choice": choice, "checks": c, "model": m}
    return None


# --------------------------------- R253, R254, R302: the explicit models and the table

def _key(frame: dict[int, int]) -> tuple:
    return tuple(frame.get(d, 0) for d in (1, 2, 3, 6))


# Library choices found by realize() (search order is deterministic); each passes model_checks.
REALIZED = {
    ("T4", 6): {
        (2, 2, 2, 2): {"B1": ("D4(3)",), "B2": ("D4(3)",), "B3": ("A2xD4",),
                       "B6": ("A2(-1)", "A2(-1)", "A2(2)", "A2(2)")},
    },
    ("T4", 4): {
        (5, 5, 1, 1): {"B1": ("A2(-1)", "A2(2)", "D4", "D4"), "B2": ("E6(2)",),
                       "B3": ("A2(2)", "A2(2)"), "B6": ("A2(2)", "D4(-1)")},
        (11, 2, -1, 2): {"B1": ("A2(-2)", "D4", "E8"), "B2": ("A2(2)", "A2(2)"),
                         "B3": ("A2(2)",), "B6": ("A2(-1)", "A2(-1)", "D4")},
        (2, 2, 2, 2): {"B1": ("U", "U", "D4"), "B2": ("D4(3)",), "B3": ("E8(2)",),
                       "B6": ("A2(2)", "A2(2)", "A2(-2)", "A2(-2)")},
        (17, -1, -3, 3): {"B1": ("U", "U", "D4", "E8"), "B2": ("A2(2)",), "B3": (),
                          "B6": ("HH", "HH", "A2")},
        (1, 7, -3, 3): {"B1": ("U(2)", "U(2)", "D4"), "B2": ("A2(2)", "A2xD4"), "B3": (),
                        "B6": ("A2", "A2", "A2", "A2(-1)", "A2(-1)")},
        (-2, 4, -2, 4): {"B1": ("A2(-1)", "A2(2)"), "B2": ("A2(2)", "E6*(3)"),
                         "B3": ("A2(2)", "A2(2)"),
                         "B6": ("A2", "A2", "A2(-1)", "A2(-1)", "A2(2)", "A2(2)")},
        (5, -4, 1, 4): {"B1": ("U(3)", "U(3)", "A2"), "B2": (), "B3": ("A2(2)", "A2xD4"),
                        "B6": ("D4", "D4", "D4(-1)")},
        (4, 1, -4, 5): {"B1": ("U", "U", "A2"), "B2": ("E6*(3)",), "B3": ("A2(2)",),
                        "B6": ("A2", "A2(-1)", "A2(-1)", "A2(2)", "E6")},
        (10, -2, -6, 6): {"B1": ("U", "U", "D4"), "B2": ("D4(3)",), "B3": (),
                          "B6": ("A2(-1)", "A2(-1)", "E6", "E6")},
        (7, -5, -5, 7): {"B1": ("A2(-1)", "A2(2)"), "B2": ("A2(2)",), "B3": ("A2(2)", "A2(2)"),
                         "B6": ("A2", "D4", "D4(-1)", "E8")},
        (13, -8, -7, 8): {"B1": ("U", "U", "A2"), "B2": (), "B3": ("A2(2)",),
                          "B6": ("D4(-1)", "E8", "E8")},
    },
    ("Z6II", 4): {
        (-1, 8, 3, 0): {"B1": ("A2xD4",), "B2": ("A2(-1)", "D4", "D4"),
                        "B3": ("A2", "A2", "A2(-1)", "A2(2)"), "B6": ("A2(-2)",)},
        (-17, 16, 3, 0): {"B1": (), "B2": ("A2(-1)", "E8", "E8"), "B3": ("HH", "D4"),
                          "B6": ("A2(-2)",)},
        (-10, 8, 6, 0): {"B1": ("A2(2)",), "B2": ("A2(-2)", "E8"), "B3": ("HH", "A2", "E8"),
                         "B6": ("A2(-1)",)},
        (-11, 13, 1, 1): {"B1": ("A2(2)",), "B2": ("A2(-2)", "E6", "E8"),
                          "B3": ("A2(-2)", "D4"), "B6": ("A2(2)", "A2(-2)")},
        (-4, 5, 4, 1): {"B1": ("D4(3)",), "B2": ("A2(-2)", "E6"),
                        "B3": ("A2(-1)", "A2(2)", "A2(2)", "E6"), "B6": ("A2(2)", "A2(-2)")},
        (-5, 10, -1, 2): {"B1": ("A2(2)", "A2(2)"), "B2": ("A2(-2)", "D4", "E8"),
                          "B3": ("A2(-1)", "A2(2)"), "B6": ("A2(-1)", "D4")},
        (2, 2, 2, 2): {"B1": ("A2(2)", "D4(3)"), "B2": ("A2(-2)", "D4"),
                       "B3": ("A2", "A2", "A2", "A2(-1)", "A2(2)"), "B6": ("A2(-1)", "D4")},
        (-7, 2, 5, 2): {"B1": (), "B2": ("A2", "A2", "A2(-1)"), "B3": ("HH", "D4", "E8"),
                        "B6": ("A2", "A2(-1)", "A2(2)")},
        (1, 7, -3, 3): {"B1": ("E6(2)",), "B2": ("A2(2)", "A2(2)", "A2(-2)", "E6"),
                        "B3": ("A2(-1)",), "B6": ("A2", "A2", "A2", "A2(-1)")},
        (8, -1, 0, 3): {"B1": ("A2xD4",), "B2": ("A2(2)", "A2(-2)"),
                        "B3": ("A2(-1)", "A2(2)", "A2(2)", "A2(2)"),
                        "B6": ("A2(2)", "A2(-2)", "D4")},
        (-8, 7, 0, 3): {"B1": (), "B2": ("A2", "A2(-1)", "E8"), "B3": ("HH", "D4"),
                        "B6": ("A2(-2)", "E6")},
        (-1, -1, 3, 3): {"B1": ("A2(2)",), "B2": ("A2(-1)", "A2(2)"),
                         "B3": ("A2(-2)", "D4", "E8"), "B6": ("A2(-1)", "A2(2)", "D4")},
        (-2, 4, -2, 4): {"B1": ("A2(2)",), "B2": ("A2(-2)", "E8"), "B3": ("A2(-2)", "D4"),
                         "B6": ("A2(-1)", "D4", "D4")},
        (5, -4, 1, 4): {"B1": ("D4(3)",), "B2": ("A2(-2)",),
                        "B3": ("A2(-1)", "A2(2)", "A2(2)", "E6"), "B6": ("A2(-1)", "D4", "D4")},
        (4, 1, -4, 5): {"B1": ("A2(2)", "A2(2)"), "B2": ("A2(-1)", "A2(2)", "D4(3)"),
                        "B3": ("A2(-1)", "A2(2)"),
                        "B6": ("A2", "A2", "A2", "A2", "A2(-1)", "A2(2)")},
        (10, -2, -6, 6): {"B1": ("E6(2)",), "B2": ("A2(2)", "A2(2)", "A2(-2)"),
                          "B3": ("A2(-1)",), "B6": ("A2(-1)", "E6", "E6")},
        (1, -2, -3, 6): {"B1": (), "B2": ("A2", "A2", "A2(-1)"), "B3": ("HH", "D4"),
                         "B6": ("A2(-2)", "E6", "E6")},
        (7, -5, -5, 7): {"B1": ("A2(2)",), "B2": ("A2(-1)", "A2(2)"), "B3": ("A2(-2)", "D4"),
                         "B6": ("A2(-1)", "D4", "D4", "E6")},
    },
}


def frame_of_key(key: tuple) -> dict[int, int]:
    return dict(zip((1, 2, 3, 6), key, strict=True))


def realized_checks(twist: str, dim: int, key: tuple) -> dict:
    m = build(REALIZED[(twist, dim)][key])
    return model_checks(m, frame_of_key(key), dim, twist)


def table(twist: str = "T4", dim: int = 4) -> dict[tuple, str]:
    """Status of every shape of the census: 'realized' (explicit model, REALIZED),
    'excluded:<reason>' (R250, packing, or the R252 glue/Milgram conditions, T4 only), 'open'."""
    out = {}
    for r in census(dim, twist):
        key = _key(r["frame"])
        if key in REALIZED.get((twist, dim), {}):
            out[key] = "realized"
            continue
        ex = rigid_excluded(r["mults"], dim, twist)
        if ex:
            out[key] = "excluded:" + ex
        elif twist == "T4" and not glue_options(r["mults"], dim):
            out[key] = "excluded:milgram"
        else:
            out[key] = "open"
    return out

