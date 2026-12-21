"""R310-R314: the last D = 6 shape and the 4D N = 2 spectra of the new rootless models.

Author: opus-5.5-high (2026-12-16). Note: notes/core-11.md. Only the primes 2 and 3.
Continues strings4d.core_nine (R250-R254, R302).

Part 1 (R310). 1^5 2^5 3^1 6^1 in D = 6 with the T4 twist. R252 (core_nine.glue_options) forces
the rigid invariant block B1 = Gamma^g to be an even positive lattice of rank 8, det 576 and
discriminant F2^6 + F3^2 with an even (integer-valued) 2-part. Rescaling at 2,

    L  <->  K = L_2^#(2),   L_2^# = {v in L^# : 2 v in L},

is an involution between such L and the even positive rank-8 lattices K of det 36 with
discriminant F2^2 (even) + F3^2; it sends norm-2 vectors of L to norm-1 vectors of K_2^#, and
L = K_2^#(2). By Milgram the possible genera of K are two (Gauss indices (0, 0) and (4, 4)).
Their classes were enumerated by Kneser 5-neighbours with exact isometry tests (PARI qfisom):
2 + 3 classes, closed under all 19656 5-neighbours of every class (scratch run; the class
Grams are stored in K_CLASSES, the neighbour counts in NEIGHBOUR_COUNTS). Every L has roots.

Part 2 (R311-R313). Massless 4D N = 2 spectrum at a generic point of the moduli of every
T4-twist model of core_nine.REALIZED[("T4", 4)], by the method of R265 (verify_h4): the traces
Z(k, l) with gcd(k, l, 6) = 1 are the modular images of Z(0, 1); here its lattice factor is
the exact Weil-representation entry rho(gamma)_{00} of the discriminant form of B1 (instead of
a positive-definite stand-in), and its oscillator factor is the eta product of the shape.
Non-coprime traces Z(k, 0) are direct counts (NSV degeneracy x oscillators x left-only momenta).

Conventions: integer Gram matrices, row vectors, automorphisms x -> x g (as core_nine).
"""

from __future__ import annotations

import cmath
from fractions import Fraction
from functools import cache
from math import isqrt

import mpmath as mp
import numpy as np
import sympy as sp

from strings4d.core_h4 import cyclotomic_multiplicities, vacuum
from strings4d.core_nine import REALIZED, build, frame_of_key
from strings4d.lattice_lift import integer_kernel
from strings4d.leech import _int_row_reduce, short_vectors_exact
from strings4d.rootless_six_a import Disc, count_short
from strings4d.verify_h4 import _gamma_for, eta, right_fn, sl2_word, spin_image

F = Fraction

# ------------------------------------------------------------------ R310: the D = 6 shape

SHAPE_5_5_1_1 = {1: 5, 2: 5, 3: 1, 6: 1}

# Even positive rank-8 lattices of det 36, discriminant F2^2 (even) + F3^2: all classes of the
# two genera, keyed by the Gauss indices (k2, k3) of the 2- and 3-parts.
K_CLASSES = {
    (0, 0): [
        [[2, -1, -1, 1, -1, 0, -1, 0], [-1, 2, 0, -1, 1, 0, 0, 0], [-1, 0, 2, 0, 0, 0, 0, 0],
         [1, -1, 0, 2, -1, 0, 0, 0], [-1, 1, 0, -1, 2, 0, 1, 0], [0, 0, 0, 0, 0, 2, -1, 0],
         [-1, 0, 0, 0, 1, -1, 4, -1], [0, 0, 0, 0, 0, 0, -1, 2]],
        [[2, 1, 1, 1, -1, 0, 0, 1], [1, 2, 0, 0, -1, 0, 0, 0], [1, 0, 2, 0, 0, 0, 0, 1],
         [1, 0, 0, 2, -1, 0, 0, 0], [-1, -1, 0, -1, 2, 0, 0, 0], [0, 0, 0, 0, 0, 2, -1, 0],
         [0, 0, 0, 0, 0, -1, 2, 0], [1, 0, 1, 0, 0, 0, 0, 4]],
    ],
    (4, 4): [
        [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, 0, 0, 0, 0, 0, 0], [0, 0, 2, -1, 0, 0, 0, 0],
         [0, 0, -1, 2, 0, 0, 0, 0], [0, 0, 0, 0, 2, -1, 1, -1], [0, 0, 0, 0, -1, 2, 0, 0],
         [0, 0, 0, 0, 1, 0, 2, 0], [0, 0, 0, 0, -1, 0, 0, 2]],
        [[2, -1, 1, 1, -1, 1, -1, -1], [-1, 2, 0, -1, 0, -1, 1, 1], [1, 0, 2, 1, -1, 0, 0, 0],
         [1, -1, 1, 2, -1, 0, 0, 0], [-1, 0, -1, -1, 2, 0, 0, 0], [1, -1, 0, 0, 0, 2, -1, -1],
         [-1, 1, 0, 0, 0, -1, 4, 1], [-1, 1, 0, 0, 0, -1, 1, 4]],
        [[2, 1, -1, -1, 1, -1, 0, 0], [1, 2, 0, 0, 1, -1, 0, 0], [-1, 0, 2, 0, -1, 0, 0, 0],
         [-1, 0, 0, 2, 0, 1, 0, 0], [1, 1, -1, 0, 2, 0, 0, 0], [-1, -1, 0, 1, 0, 2, 0, 0],
         [0, 0, 0, 0, 0, 0, 4, 2], [0, 0, 0, 0, 0, 0, 2, 4]],
    ],
}
# |Aut K| (PARI qfauto) and the number of 5-neighbours of class i in class j (all 19656
# isotropic lines of K/5K, each identified by qfisom). Kneser reciprocity: N_ij/|Aut_i| =
# N_ji/|Aut_j|.
AUT_ORDERS = {(0, 0): [23040, 92160], (4, 4): [331776, 368640, 1244160]}
NEIGHBOUR_COUNTS = {
    (0, 0): [[16488, 3168], [12672, 6984]],
    (4, 4): [[11016, 6912, 1728], [7680, 9288, 2688], [6480, 9072, 4104]],
}


def disc_invariants(gram) -> dict[int, tuple[int, bool, int, int]]:
    """Per prime p in (2, 3): (|p-part|, elementary, delta (2-part not integer-valued), Gauss
    index k with gamma_p = e^{2 pi i k / 8})."""
    d = Disc(sp.Matrix(gram))
    out = {}
    for p in (2, 3):
        el = d.p_part(p)
        s = sum(cmath.exp(1j * cmath.pi * float(d.q(x))) for x in el) / len(el) ** 0.5
        k = round(cmath.phase(s) / (2 * cmath.pi) * 8) % 8
        assert abs(s - cmath.exp(2j * cmath.pi * k / 8)) < 1e-9
        delta = int(any(d.q(x).denominator != 1 for x in el)) if p == 2 else 0
        out[p] = (len(el), all(Disc.order(x) in (1, p) for x in el), delta, k)
    return out


def rescale_at_two(gram) -> sp.Matrix:
    """M -> M_2^#(2) with M_2^# = M + {v/2 : v in M, v G = 0 mod 2}: an involution on lattices
    whose 2-part of the discriminant is elementary (Gram in an LLL-free HNF basis)."""
    gm = sp.Matrix(gram)
    n = gm.shape[0]
    a = np.array(gm.tolist(), dtype=np.int64) % 2
    from strings4d.core_nine import p_kernel

    rows = [[2 * int(i == j) for j in range(n)] for i in range(n)]
    rows += [list(v) for v in p_kernel(sp.Matrix(a.tolist()), 2)]
    h, _, rk = _int_row_reduce(np.array(rows, dtype=object))
    b = sp.Matrix(h[:rk]) / 2
    return 2 * b * gm * b.T


def r310_classification() -> list[dict]:
    """For every class K: det, discriminant invariants, roots of K, and roots of L = K_2^#(2)."""
    out = []
    for key, grams in K_CLASSES.items():
        for i, k in enumerate(grams):
            km = sp.Matrix(k)
            lm = rescale_at_two(km)
            out.append({
                "genus": key, "index": i, "det_K": int(km.det()), "inv_K": disc_invariants(km),
                "det_L": int(lm.det()), "inv_L": disc_invariants(lm),
                "back": rescale_at_two(lm).det() == km.det(),
                "roots_K": count_short(km, 2), "roots_L": count_short(lm, 2),
            })
    return out


def kneser_reciprocity() -> bool:
    """N_ij / |Aut_i| = N_ji / |Aut_j| and every row sums to the number of isotropic lines."""
    # isotropic lines of K/5K: a split (plus type, det 36 a square mod 5) 8-dim form over F5
    lines = (5**4 - 1) * (5**3 + 1) // (5 - 1)
    ok = True
    for key, n in NEIGHBOUR_COUNTS.items():
        a = AUT_ORDERS[key]
        for i in range(len(n)):
            ok &= sum(n[i]) == lines
            for j in range(len(n)):
                ok &= F(n[i][j], a[i]) == F(n[j][i], a[j])
    return ok


def kneser_closure(key: tuple, p: int = 5) -> list[list[int]]:  # pragma: no cover - slow
    """Recompute NEIGHBOUR_COUNTS[key] with PARI (cypari2): every p-neighbour of every class
    is identified by qfisom; an assertion fails if a new class appears. About 2 min per genus."""
    import itertools

    import cypari2

    pari = cypari2.Pari()

    def mat(rows):
        return pari.matrix(len(rows), len(rows[0]), [x for r in rows for x in r])

    grams = [mat(g) for g in K_CLASSES[key]]
    thetas = [tuple(int(x) for x in pari.qfrep(g, 6, 1)) for g in grams]
    counts = []
    for gl in K_CLASSES[key]:
        n = len(gl)
        row = [0] * len(grams)
        for v in itertools.product(range(p), repeat=n):
            if next(x for x in [*v, 1] if x) != 1 or not any(v):
                continue
            c = [sum(gl[i][j] * v[j] for j in range(n)) for i in range(n)]
            if sum(v[i] * c[i] for i in range(n)) % p:
                continue
            i0 = next(i for i in range(n) if c[i] % p)
            t = (-(sum(v[i] * c[i] for i in range(n)) // (2 * p)) * pow(c[i0], -1, p)) % p
            w = [v[j] + (p * t if j == i0 else 0) for j in range(n)]
            c = [sum(gl[i][j] * w[j] for j in range(n)) for i in range(n)]
            ci = pow(c[i0], -1, p)
            gens = [[p * int(j == jj) + (p * ((-c[jj] * ci) % p) if j == i0 else 0)
                     for j in range(n)] for jj in range(n) if jj != i0]
            gens += [[p * p * int(j == i0) for j in range(n)], w]
            h = pari.mathnf(mat(gens).mattranspose())
            b = h.mattranspose() / p
            gn = b * mat(gl) * b.mattranspose()
            th = tuple(int(x) for x in pari.qfrep(gn, 6, 1))
            hit = [j for j in range(len(grams)) if thetas[j] == th and pari.qfisom(grams[j], gn)]
            assert len(hit) == 1, "new class"
            row[hit[0]] += 1
        counts.append(row)
    return counts


# ------------------------------------------------- R313: three open D = 4 shapes excluded

# Genus of A2^5 (even, positive, rank 10, det 243, discriminant F3^5 with Gauss index 2): all
# classes, closed under every 2-neighbour (495 per class; scratch run with PARI qfisom).
GENUS_A2_5 = [
    [[2, -1, 0, 0, 0, 0, 0, 0, 0, 0], [-1, 2, 0, 0, 0, 0, 0, 0, 0, 0],
     [0, 0, 2, -1, 0, 0, 0, 0, 0, 0], [0, 0, -1, 2, 0, 0, 0, 0, 0, 0],
     [0, 0, 0, 0, 2, -1, 0, 0, 0, 0], [0, 0, 0, 0, -1, 2, 0, 0, 0, 0],
     [0, 0, 0, 0, 0, 0, 2, -1, 0, 0], [0, 0, 0, 0, 0, 0, -1, 2, 0, 0],
     [0, 0, 0, 0, 0, 0, 0, 0, 2, -1], [0, 0, 0, 0, 0, 0, 0, 0, -1, 2]],
    [[2, 1, 1, -1, -1, -1, 1, 0, 0, -1], [1, 2, 0, 0, -1, 0, 0, 0, 0, -1],
     [1, 0, 2, 0, -1, -1, 1, 0, 0, 0], [-1, 0, 0, 2, 0, 1, -1, 0, 0, 1],
     [-1, -1, -1, 0, 4, 2, 1, 0, 0, 2], [-1, 0, -1, 1, 2, 4, -1, 0, 0, 2],
     [1, 0, 1, -1, 1, -1, 4, 0, 0, 1], [0, 0, 0, 0, 0, 0, 0, 2, -1, 0],
     [0, 0, 0, 0, 0, 0, 0, -1, 2, 0], [-1, -1, 0, 1, 2, 2, 1, 0, 0, 4]],
    [[2, 1, 1, 1, 1, 1, 1, 1, -1, 1], [1, 2, 0, 1, 0, 1, 0, 1, -1, 1],
     [1, 0, 2, 0, 1, 1, 0, 1, -1, 1], [1, 1, 0, 2, 0, 1, 1, 0, -1, 0],
     [1, 0, 1, 0, 2, 1, 1, 0, -1, 0], [1, 1, 1, 1, 1, 4, 1, 0, -2, 0],
     [1, 0, 0, 1, 1, 1, 4, 0, 0, 0], [1, 1, 1, 0, 0, 0, 0, 4, -1, 1],
     [-1, -1, -1, -1, -1, -2, 0, -1, 4, -1], [1, 1, 1, 0, 0, 0, 0, 1, -1, 4]],
]
AUT_A2_5 = [29859840, 2654208, 2073600]
NEIGHBOUR_A2_5 = [[90, 405, 0], [36, 171, 288], [0, 225, 270]]


def a2_5_reciprocity() -> bool:
    """2-neighbour counts: rows sum to 495 and N_ij/|Aut_i| = N_ji/|Aut_j|."""
    n, a = NEIGHBOUR_A2_5, AUT_A2_5
    return all(sum(r) == 495 for r in n) and all(
        F(n[i][j], a[i]) == F(n[j][i], a[j]) for i in range(3) for j in range(3))


def _roots(gram) -> list[list[int]]:
    from strings4d.leech import lll_gram

    gl = [[int(x) for x in row] for row in sp.Matrix(gram).tolist()]
    u, red = lll_gram(gl)
    vecs = [v for v in short_vectors_exact(red, 2) if any(v)]
    um = np.array(u, dtype=object)
    return [list(np.array(v, dtype=object) @ um) for v in vecs]


def index_two_rootless(gram) -> int:
    """Number of index-2 sublattices {x : x.w even} (w in M/2M, w != 0) of the even lattice M
    with odd det that have no roots: every root r of M must have r.w odd."""
    gm = np.array(sp.Matrix(gram).tolist(), dtype=np.int64)
    roots = np.array(_roots(gram), dtype=np.int64) @ gm % 2  # r.G mod 2
    n = gm.shape[0]
    ws = np.array(np.meshgrid(*[[0, 1]] * n, indexing="ij")).reshape(n, -1).T[1:]
    par = roots @ ws.T % 2  # (roots x w)
    return int(np.all(par == 1, axis=0).sum())


def r313_exclusions() -> dict[str, dict]:
    """The three open D = 4 shapes (T4 twist) that the rigid block B2 alone excludes. For each
    R252 glue option (x, y, z, w, k2), B2 is even, positive, rank a2, det 2^x 3^z, discriminant
    F2^x (integer-valued, Gauss index k2) + F3^z (index a2 - k2)."""
    from strings4d.core_h4 import cyclotomic_multiplicities as cm
    from strings4d.core_nine import binary_rootless, gauss2, glue_options

    out = {}
    # 1^8 2^-1 6^3: B2 has rank 2; the only rootless binary form of det 12 is A2(2), index 4
    m = cm({1: 8, 2: -1, 6: 3})
    mults = (m[1], m[2], m[3], m[6])
    opts = glue_options(mults, 4)
    forms = {o: binary_rootless(2 ** o[0] * 3 ** o[2]) for o in opts}
    out["1^8 2^-1 6^3"] = {
        "options": opts,
        "B2": {o: [(f.tolist(), gauss2(f)) for f in fs] for o, fs in forms.items()},
        "excluded": all(gauss2(f) != o[4] for o, fs in forms.items() for f in fs),
    }
    # 1^1 2^-2 3^-3 6^6: B2 has rank 4 = z, so B2 = N(3) with N integral of det 2^x; even
    # forces N even. x = 0: N unimodular of rank 4 is odd (even ones need rank = 0 mod 8).
    # x = 2: N even of det 4 is D4 (class number one), and D4(3) has 2-index 4, not 0.
    m = cm({1: 1, 2: -2, 3: -3, 6: 6})
    mults = (m[1], m[2], m[3], m[6])
    opts = glue_options(mults, 4)
    d43 = 3 * sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])
    out["1^1 2^-2 3^-3 6^6"] = {
        "options": opts, "z_is_rank": all(o[2] == mults[1] for o in opts),
        "D4(3)_index": gauss2(d43),
        "excluded": all(o[2] == mults[1] and (o[0] == 0 or gauss2(d43) != o[4]) for o in opts),
    }
    # 1^-8 2^7 6^3: B2 has rank 10, z = 5, k2 = 0: genus of A2^5 (x = 0) or an index-2
    # sublattice of a member (x = 2: the 2-part is the hyperbolic plane, whose isotropic class
    # gives an even overlattice of det 243 with the same 3-part).
    m = cm({1: -8, 2: 7, 6: 3})
    mults = (m[1], m[2], m[3], m[6])
    opts = glue_options(mults, 4)
    a25 = disc_invariants(GENUS_A2_5[0])
    out["1^-8 2^7 6^3"] = {
        "options": opts, "genus_ok": a25[3] == (243, True, 0, 2),
        "roots": [count_short(sp.Matrix(g), 2) for g in GENUS_A2_5],
        "rootless_index_two": [index_two_rootless(g) for g in GENUS_A2_5],
    }
    r = out["1^-8 2^7 6^3"]
    r["excluded"] = (all(o[2] == 5 and o[4] == 0 and o[0] in (0, 2) for o in opts)
                     and r["genus_ok"] and all(r["roots"]) and not any(r["rootless_index_two"]))
    return out


# --------------------------------------------- R311-R313: 4D N = 2 spectra (T4 twist, D = 4)


def eigen_mults(frame: dict[int, int]) -> dict[int, int]:
    """Multiplicity of e^{2 pi i j / 6} (j = 0..5) of g on the 24 left bosons."""
    a = cyclotomic_multiplicities(frame)
    return {0: a[1], 3: a[2], 2: a[3], 4: a[3], 1: a[6], 5: a[6]}


def oscillator_counts(frame: dict[int, int], k: int, top: Fraction) -> dict[Fraction, int]:
    """Number of left oscillator states of the g^k-twisted bosons at each level <= top
    (a boson with g^k-eigenvalue e^{2 pi i r}, 0 <= r < 1, has modes of frequency n - r for
    r > 0 and n for r = 0, n >= 1)."""
    freqs = []
    for j, m in eigen_mults(frame).items():
        r = F(k * j, 6) % 1
        f = 1 - r if r else F(1)
        while f <= top:
            freqs += [f] * m
            f += 1
    poly = {F(0): 1}
    for f in freqs:
        new = dict(poly)
        for lev, c in poly.items():  # bosonic mode: any occupation number
            e = lev + f
            while e <= top:
                new[e] = new.get(e, 0) + c
                e += f
        poly = new
    return poly


@cache
def model(key: tuple) -> dict:
    m = build(REALIZED[("T4", 4)][key])
    return {"gram": m["gram"], "g": m["g"], "frame": frame_of_key(key)}


def _sublattice(gm: sp.Matrix, rows: sp.Matrix) -> sp.Matrix:
    return rows * gm * rows.T


def fixed_lattice(key: tuple, k: int) -> tuple[sp.Matrix, sp.Matrix]:
    """Basis rows (in Gamma coordinates) and Gram of Gamma^{g^k}."""
    m = model(key)
    ker = integer_kernel(m["g"] ** k - sp.eye(m["g"].shape[0]))
    return ker, _sublattice(m["gram"], ker)


def nsv_degeneracy(key: tuple, k: int) -> int:
    m = model(key)
    p = sp.Poly((m["g"] ** k).charpoly(sp.Symbol("x")).as_expr(), sp.Symbol("x"))
    x = sp.Symbol("x")
    while p.eval(1) == 0:
        p = sp.Poly(sp.quo(p.as_expr(), x - 1), x)
    _, gk = fixed_lattice(key, k)
    d2 = F(abs(int(p.eval(1))), abs(int(gk.det())))
    d = isqrt(d2.numerator)
    assert d2.denominator == 1 and d * d == d2.numerator
    return d


def left_only_momenta(key: tuple, k: int) -> sp.Matrix | None:
    """Gram of the left-only momenta of the theta^k sector at a generic point:
    (Gamma^{g^k})^# ∩ (rigid directions) = dual of the projection of Gamma^{g^k} onto its
    rigid part (Phi2 for k = 2, Phi3 for k = 3; B1 and B6 carry right movers in D = 4)."""
    if k % 6 in (1, 5):
        return None
    m = model(key)
    n = m["g"].shape[0]
    poly = (m["g"] + sp.eye(n)) if k % 2 == 0 else (m["g"] ** 2 + m["g"] + sp.eye(n))
    rig = integer_kernel(poly)
    if rig.shape[0] == 0:
        return None
    gm = m["gram"]
    ker, gk = fixed_lattice(key, k)
    rg = _sublattice(gm, rig)
    proj = ker * gm * rig.T * rg.inv()  # coordinates (in the rig basis) of the projections
    den = int(sp.ilcm(*[x.q for x in proj]))
    h, _, rk = _int_row_reduce(np.array((den * proj).tolist(), dtype=object))
    pb = sp.Matrix(h[:rk]) / den
    pi = pb * rg * pb.T
    return pi.inv()


def direct_count(key: tuple, k: int) -> int:
    """Z(k, 0) at the massless level: (left massless states) x 2 (right NS states), with the
    left states = D_k x sum over left-only momenta p of oscillator states at -E_L - p^2/2."""
    fr = model(key)["frame"]
    el = -vacuum(fr, k)
    osc = oscillator_counts(fr, k, el)
    mom = left_only_momenta(key, k)
    norms = {F(0): 1}
    if mom is not None and el > 0:
        den = int(sp.ilcm(*[x.q for x in mom]))
        vecs = short_vectors_exact((den * mom).tolist(), 2 * el * den)
        norms = {}
        for v in vecs:
            vv = sp.Matrix([v])
            nn = F(int((vv * den * mom * vv.T)[0]), den)
            norms[nn] = norms.get(nn, 0) + 1
    left = sum(c * osc.get(el - nn / 2, 0) for nn, c in norms.items())
    return 2 * nsv_degeneracy(key, k) * left


# ------------------------------------------------- Weil representation of disc(B1)


@cache
def _b1_disc(key: tuple) -> tuple[np.ndarray, np.ndarray, int]:
    """Discriminant group of B1 = Gamma^g as rational coordinate rows (float, exact small
    denominators), with q(mu) = mu G mu (mod 2) and b(mu, nu) = mu G nu (mod 1); and sig(B1)."""
    _, g1 = fixed_lattice(key, 1)
    d = Disc(g1)
    el = np.array([[float(a) for a in x] for x in d.elements])
    gf = np.array(g1.tolist(), dtype=float)
    bil = el @ gf @ el.T
    ev = np.linalg.eigvalsh(gf)
    sig = int((ev > 0).sum()) - int((ev < 0).sum())
    zero = next(i for i, x in enumerate(d.elements) if not any(x))
    return np.diag(bil).copy(), bil, sig, zero


def weil_00(key: tuple, gam: tuple) -> complex:
    """rho(gamma)_{00} for the Weil representation of disc(B1) with
    rho(T) e_mu = e(q(mu)/2) e_mu, rho(S) e_mu = e(-sig/8)/sqrt|D| sum_nu e(-b(mu, nu)) e_nu,
    the representation of the vector-valued theta function (Theta(gamma tau) =
    (c tau + d)^{sig/2} rho(gamma) Theta(tau) for an even signature). The word of sl2_word may
    give -gamma; then (-1)^{sig/2} corrects the automorphy factor."""
    qq, bil, sig, zero = _b1_disc(key)
    n = len(qq)
    tq = np.exp(1j * np.pi * qq)
    smat = np.exp(-2j * np.pi * bil) * cmath.exp(-2j * cmath.pi * sig / 8) / n**0.5
    word = sl2_word(gam)
    prod = sp.eye(2)
    for op in word:
        prod = prod * (sp.Matrix([[0, -1], [1, 0]]) if op[0] == "S"
                       else sp.Matrix([[1, op[1]], [0, 1]]))
    sign = 1 if prod == sp.Matrix([[gam[0], gam[1]], [gam[2], gam[3]]]) else -1
    assert sig % 2 == 0
    vec = np.zeros(n, dtype=complex)
    vec[zero] = 1
    for op in word:  # row e_0^T rho(W1) ... rho(Wn)
        vec = vec @ smat if op[0] == "S" else vec * tq ** op[1]
    return complex(vec[zero]) * sign ** (sig // 2)


def left_eta(frame: dict[int, int], t):
    val = mp.mpc(1)
    for d, m in frame.items():
        if m:
            val *= eta(d * t) ** (-m)
    return val


def massless_trace(key: tuple, k: int, l2: int, y: float = 1.0, m_pts: int = 96) -> complex:
    """Massless bosonic coefficient of Z(k, l2) = Z((0, 1) gamma), gcd(k, l2, 6) = 1."""
    fr = model(key)["frame"]
    a1 = cyclotomic_multiplicities(fr)[1]
    gam = _gamma_for(1, k, l2)
    aa, bb, cc, dd = gam
    spins = [(F(0), F(0)), (F(0), F(1, 2)), (F(1, 2), F(0)), (F(1, 2), F(1, 2))]
    ns = [s for s in spins if spin_image(s, gam)[0] == 0]
    acc = [mp.mpc(0), mp.mpc(0)]
    period = 12
    for i in range(m_pts):
        t = mp.mpc(period * i / m_pts, y)
        w = (aa * t + bb) / (cc * t + dd)
        j = cc * t + dd
        acc[0] += j ** (a1 // 2) * left_eta(fr, w)
        acc[1] += j**2 * sum(right_fn(1, s, w) for s in ns)
    lq, rq = (v / m_pts for v in acc)
    return complex(weil_00(key, gam) * complex(lq) * complex(mp.conj(rq)))


def spectrum(key: tuple, m_pts: int = 96) -> dict:
    """n_V, n_H (generic point) with every sector's counts and the traces used."""
    fr = model(key)["frame"]
    a = cyclotomic_multiplicities(fr)
    tr = {(k, l2): massless_trace(key, k, l2, m_pts=m_pts)
          for k, l2 in ((1, 0), (1, 1), (2, 1), (2, 3), (3, 1), (3, 2))}
    z = {kl: round(v.real) for kl, v in tr.items()}
    err = max(abs(v - z[kl]) for kl, v in tr.items())
    n1 = direct_count(key, 1)
    n2 = direct_count(key, 2)
    n3 = direct_count(key, 3)
    inv2 = F(n2 + z[(2, 3)], 2)
    inv3 = F(2 * n3 + 4 * z[(3, 1)], 6)
    hyp = {"untwisted": a[6], "theta1": F(n1, 2), "theta2": inv2 / 2, "theta3": inv3 / 4}
    return {
        "n_V": a[1] - 1, "n_H": sum(hyp.values()), "hypers": hyp, "traces": z,
        "trace_error": err, "direct": {1: n1, 2: n2, 3: n3},
        "D": [nsv_degeneracy(key, k) for k in (1, 2, 3)],
    }


# Results of spectrum(key, m_pts=48) for every T4 model of core_nine.REALIZED[("T4", 4)]:
# (n_V, n_H) and the hypermultiplets per sector (untwisted, theta+theta^5, theta^2+theta^4,
# theta^3). Each run checks that all multiplicities are integers and that the modular Z(1, 0)
# equals the direct count of the theta sector.
SPECTRA = {
    (2, 2, 2, 2): (7, 248, (2, 36, 126, 84)),
    (1, 7, -3, 3): (7, 80, (3, 12, 45, 20)),
    (5, -4, 1, 4): (5, 42, (4, 4, 14, 20)),
    (4, 1, -4, 5): (5, 252, (5, 40, 119, 88)),
    (7, -5, -5, 7): (3, 76, (7, 7, 41, 21)),
    (5, 5, 1, 1): (11, 24, (1, 3, 15, 5)),
    (11, 2, -1, 2): (13, 62, (2, 10, 32, 18)),
    (17, -1, -3, 3): (15, 136, (3, 21, 69, 43)),
    (-2, 4, -2, 4): (3, 76, (4, 8, 40, 24)),
    (10, -2, -6, 6): (7, 272, (6, 42, 138, 86)),
    (13, -8, -7, 8): (5, 252, (8, 37, 122, 85)),
}


def isotropic_b1_vectors(key: tuple, bound: int = 6) -> int:
    """Nonzero x in Gamma^g with |coordinates| <= bound and x.x = 0 (a U summand, i.e. a
    decompactification limit, needs one). Exhaustive in the box; the proof of anisotropy for
    A2(-1) + A2(2) is in notes/core-11.md (the norm form of Z[w] never takes the value 2 L)."""
    import itertools

    _, g1 = fixed_lattice(key, 1)
    gm = np.array(g1.tolist(), dtype=np.int64)
    n = gm.shape[0]
    rng = range(-bound, bound + 1)
    pts = np.array(list(itertools.product(rng, repeat=n)), dtype=np.int64)
    norms = np.einsum("ij,jk,ik->i", pts, gm, pts)
    return int((norms == 0).sum()) - 1
