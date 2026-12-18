"""Front B-37: fixed-point families can carry non-abelian charge (umbral lattices, minuscule reps).

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-37.md (R1840-R1845). Issue #606.
Continues front_b36 (R1803: a gauge root of U(1)^6 charge c acts on families only if c^2 < 4/3;
in the N(D4^6) rootless-plane model all roots have c^2 = 4/3).

Three pieces:

1. Orbit norm (R1840). If the w-orbit of a root alpha has length l and its members are pairwise
   orthogonal, its U(1)^6 charge c = (1/l) sum_j w^j alpha has c^2 = 2/l: 2, 1, 2/3, 1/3 for
   l = 1, 2, 3, 6, the same fractions as the norm ladder of the twisted sectors (R1801). The
   invariant combination is the diagonal su(2) (or su(n)) of l copies: level l.
2. Minuscule lemma (R1841). In a chiral coset (h of order 3 or 6 mod I*), a family charge q
   (q^2 = 1/3) has weight 2 q.c / c^2 in {-1, 0, 1} under every gauge root c whose su(2) Cartan
   is along c. |weight| >= 2 needs c^2 <= |q.c| <= sqrt(c^2 / 3), i.e. c^2 <= 1/3 with q = +-c in
   I*, impossible since q is in I* + h with h not in I*. So families sit in minuscule
   representations (fundamentals of SU(n), never adjoints or symmetric tensors).
3. Umbral lattices (R1842-R1844). The 6A frame shape 1^2 2^2 3^2 6^2 is literally the cycle shape
   of the class 6A of M24 permuting the 24 A1's of N(A1^24). With a rootless A2(2) plane, D_1 = 3
   and Z6-II, the two 6-cycles give SU(2) x SU(2) at level 6 (roots of norm 1/3), and the 27
   family charges are 3 x (2 + 1) x (2 + 1): fixed-point families are SU(2) doublets.

Coordinates: Niemeier lattices from strings4d.niemeier_glue (root coordinates, block Cartan form);
an element is a 24 x 24 matrix whose rows are the images of the simple roots.
"""

from __future__ import annotations

import functools
import itertools
import math
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d.niemeier_glue import GLUE, code

X = sp.symbols("x")
SIX_A_POLY = sp.Poly((X - 1) ** 8 * (X + 1) ** 4 * (X ** 2 + X + 1) ** 4 * (X ** 2 - X + 1) ** 2, X)

# M24 element of class 6A (cycle shape 1^2 2^2 3^2 6^2) on the 24 coordinates of
# niemeier_glue's Golay code (coordinate 0 = infinity, coordinate j + 1 = j in F23); found as a
# word in PSL2(23) and Conway's delta (x -> x^3 / 9 on squares, 9 x^3 on non-squares).
M24_6A = (19, 1, 14, 8, 18, 2, 4, 17, 3, 22, 6, 10, 0, 9, 5, 11, 21, 12, 15, 23, 20, 16, 13, 7)
# M24 element of class 3A (1^6 3^6), same construction.
M24_3A = (4, 15, 3, 22, 12, 9, 18, 23, 5, 8, 1, 11, 0, 13, 6, 10, 16, 17, 14, 19, 20, 7, 2, 21)

# Cycle shapes (on the permuted points) of the classes of M24 and M12 whose cycles have length
# 1, 2, 3 or 6 only (ATLAS); a longer cycle brings Phi_4, Phi_5, ... into the frame shape.
M24_SHAPES = ((1,) * 24, (1,) * 8 + (2,) * 8, (2,) * 12, (1,) * 6 + (3,) * 6, (3,) * 8,
              (1, 1, 2, 2, 3, 3, 6, 6), (6,) * 4)
M12_SHAPES = ((1,) * 12, (1,) * 4 + (2,) * 4, (2,) * 6, (1,) * 3 + (3,) * 3, (3,) * 4,
              (1, 2, 3, 6), (6, 6))

A2_ROT = sp.Matrix([[0, 1], [-1, -1]])           # alpha1 -> alpha2 -> -alpha1 - alpha2
A2_REF = sp.Matrix([[-1, 0], [1, 1]])            # s_1
MONODROMY_A1 = {"+": sp.Matrix([[1]]), "-": sp.Matrix([[-1]])}
MONODROMY_A2 = {"1": sp.eye(2), "r": A2_ROT, "s": A2_REF,
                "-1": -sp.eye(2), "-r": -A2_ROT, "-s": -A2_REF}

# A rootless A2(2) plane of N(A1^24)^w for w = M24_6A with det I = 1728 (D_1 = 3), root coords.
A1_PLANE = ((0, Fr(1, 2), Fr(-1, 2), 0, 0, Fr(-1, 2), 0, 0, 0, Fr(1, 2), 0, 0, 0, Fr(1, 2),
             Fr(-1, 2), 0, 0, 0, 0, 0, Fr(-1, 2), 0, Fr(1, 2), 0),
            tuple(-1 if i == 1 else 1 if i == 20 else 0 for i in range(24)))

# N(A2^12): the 2.M12 element of permutation shape 1^4 2^4 with monodromies (1, 1, r, r) on the
# fixed blocks and (1, 1, r, r) on the 2-cycles: {block i: (image block, 2x2 matrix)}.
A2_1424 = {0: (9, -sp.eye(2)), 1: (11, sp.eye(2)), 2: (3, -A2_ROT), 3: (2, -sp.eye(2)),
           4: (6, -A2_ROT), 5: (5, sp.eye(2)), 6: (4, -sp.eye(2)), 7: (7, sp.eye(2)),
           8: (8, A2_ROT), 9: (0, -sp.eye(2)), 10: (10, A2_ROT), 11: (1, sp.eye(2))}

# The same permutation shape with the rotations placed differently (D_L = 3, det S = 144, 384
# D_1 = 3 planes, all with H1), and one of its planes whose 2-cycles keep c^2 = 1 roots.
A2_DL3 = {0: (9, -A2_ROT), 1: (11, A2_ROT), 2: (3, -sp.eye(2)), 3: (2, -sp.eye(2)),
          4: (6, -sp.eye(2)), 5: (5, A2_ROT), 6: (4, -sp.eye(2)), 7: (7, sp.eye(2)),
          8: (8, A2_ROT), 9: (0, -sp.eye(2)), 10: (10, sp.eye(2)), 11: (1, sp.eye(2))}
A2_DL3_PLANE = ((0, 0, 0, 0, Fr(2, 3), Fr(1, 3), Fr(-2, 3), Fr(-1, 3), Fr(-1, 3), Fr(1, 3), 0, 0,
                 Fr(1, 3), Fr(-1, 3), Fr(-1, 3), Fr(-2, 3), 0, 0, 0, 0, Fr(-2, 3), Fr(-1, 3), 0, 0),
                tuple(1 if i in (15, 20) else 0 for i in range(24)))

# ---------------------------------------------------------------- permutations and codes

def cycles(perm) -> list[list[int]]:
    seen, out = set(), []
    for i in range(len(perm)):
        if i in seen:
            continue
        c, j = [], i
        while j not in seen:
            seen.add(j)
            c.append(j)
            j = perm[j]
        out.append(c)
    return out


def cycle_shape(perm) -> tuple[int, ...]:
    return tuple(sorted(len(c) for c in cycles(perm)))


@functools.cache
def _code(name: str) -> frozenset:
    return frozenset(code(name))


def preserves_code(name: str, perm, signs=None) -> bool:
    """The monomial map (coordinate i -> perm[i], label times signs[i]) preserves the glue code of
    N(name) (A1^24: binary Golay; A2^12: ternary Golay)."""
    comps, words = GLUE[name]
    mod = comps[0][1] + 1
    cw = _code(name)
    signs = signs or (1,) * len(perm)
    for w in words:
        v = [0] * len(perm)
        for i, p in enumerate(perm):
            v[p] = (w[i] * signs[i]) % mod
        if tuple(v) not in cw:
            return False
    return True


def a1_element(perm, signs=None) -> sp.Matrix:
    """Signed permutation of the 24 A1's (rows = images of the simple roots)."""
    signs = signs or (1,) * 24
    w = sp.zeros(24, 24)
    for i, p in enumerate(perm):
        w[i, p] = signs[i]
    return w


def a2_element(blocks: dict) -> sp.Matrix:
    """Block-monomial element of O(A2^12): block i goes to block j through the 2x2 matrix m."""
    w = sp.zeros(24, 24)
    for i, (j, m) in blocks.items():
        w[2 * i:2 * i + 2, 2 * j:2 * j + 2] = m
    return w


def is_six_a(w: sp.Matrix) -> bool:
    return sp.Poly(w.charpoly(X).as_expr(), X) == SIX_A_POLY


# ---------------------------------------------------------------- R1842: frame-shape solutions

def _cycle_poly(length: int, mu: sp.Matrix) -> sp.Poly:
    """Characteristic polynomial of an l-cycle of blocks with monodromy mu: det(x^l - mu)."""
    return sp.Poly((X ** length * sp.eye(mu.rows) - mu).det(), X)


def _cyclotomic_exponents(poly: sp.Poly) -> Counter | None:
    """{n: e} with poly = prod Phi_n^e, or None if poly is not a product of Phi_1, Phi_2, Phi_3,
    Phi_6."""
    out, rest = Counter(), poly
    for n in (1, 2, 3, 6):
        phi = sp.Poly(sp.cyclotomic_poly(n, X), X)
        while True:
            q, r = sp.div(rest, phi)
            if not r.is_zero:
                break
            out[n] += 1
            rest = q
    return out if rest.degree() == 0 else None


def frame_solutions(shapes, monodromies: dict) -> list[tuple]:
    """(cycle shape, ((l, monodromy labels), ...)) whose characteristic polynomial is the 6A frame
    shape Phi1^8 Phi2^4 Phi3^4 Phi6^2: the necessary condition for a block-monomial element."""
    target = Counter({1: 8, 2: 4, 3: 4, 6: 2})
    exps = {(ln, lab): _cyclotomic_exponents(_cycle_poly(ln, mu))
            for ln in (1, 2, 3, 6) for lab, mu in monodromies.items()}
    out = []
    for shape in shapes:
        per = [[(ln, c) for c in itertools.combinations_with_replacement(sorted(monodromies), k)
                if all(exps[(ln, lab)] is not None for lab in c)]
               for ln, k in sorted(Counter(shape).items())]
        for choice in itertools.product(*per):
            tot = Counter()
            for ln, c in choice:
                for lab in c:
                    tot.update(exps[(ln, lab)])
            if +tot == target:
                out.append((shape, choice))
    return out


# ---------------------------------------------------------------- planes

def fixed_lattice(name: str, w: sp.Matrix):
    from strings4d import front_b29 as f29
    return f29.fixed_lattice(name, w)


def a2_2_planes(name: str, w: sp.Matrix) -> tuple[int, Counter, dict]:
    """(det S, Counter(det I -> number of primitive A2(2) planes K in S = N^w), {det I: [plane
    bases (u, v) in root coordinates, u^2 = v^2 = 4, u.v = -2]}), I = K^perp in S."""
    from strings4d.leech import _int_row_reduce, short_vectors
    f, g, basis = fixed_lattice(name, w)
    gm = sp.Matrix(g.tolist())
    gn = np.array(g.tolist(), dtype=object)
    sv = short_vectors([[Fr(int(x)) for x in r] for r in g.tolist()], 4.01)
    n4 = [tuple(int(x) for x in v) for v in sv]
    n4 = [v for v in n4 if int(np.array(v) @ gn @ np.array(v)) == 4]
    fm = sp.Matrix(f.tolist())
    count, reps, seen = Counter(), {}, set()
    for a, b in itertools.combinations(n4, 2):
        if int(np.array(a) @ gn @ np.array(b)) != -2:
            continue
        key = frozenset(tuple(s * x for x in v) for v in
                        (a, b, tuple(p + q for p, q in zip(a, b, strict=True))) for s in (1, -1))
        if key in seen:
            continue
        seen.add(key)
        minors = [a[i] * b[j] - a[j] * b[i] for i, j in itertools.combinations(range(8), 2)]
        if math.gcd(*minors) != 1:
            continue
        kb = sp.Matrix([a, b])
        _, u, r = _int_row_reduce(np.array([[int(x) for x in row] for row in (kb * gm).T.tolist()],
                                           dtype=object))
        ib = sp.Matrix(np.array(u[r:], dtype=object).tolist())
        d = int((ib * gm * ib.T).det())
        count[d] += 1
        reps.setdefault(d, []).append((sp.Matrix([a]) * fm * basis, sp.Matrix([b]) * fm * basis))
    return int(gm.det()), count, reps


@functools.cache
def _right_glue():
    """(Gram of K = A2(2), right lattice Gram gn, theta, anti-isometry chi: K*/K -> N*/N)."""
    from strings4d.leech_plane import find_anti_isometry, right_lattice
    gk = sp.Matrix([[4, -2], [-2, 4]])
    gn, theta = right_lattice()
    return gk, gn, theta, find_anti_isometry(gk, gn)


def h1_holds(name: str, ku: sp.Matrix, kw: sp.Matrix, w: sp.Matrix) -> bool:
    """Condition H1 (x . g^3 x even on Gamma), as GluedModelNiemeier.g_cubed_even, without building
    the model: Gamma is generated by (lambda - pi_K lambda, chi(pi_K lambda)) for the basis lambda
    of N and by (0, M), with form diag(form, -gn) and g^3 = (w^3, theta^3). Since g^3 is an
    involutive isometry preserving Gamma, x.g^3x mod 2 is additive, so generators suffice."""
    from strings4d.niemeier_glue import niemeier
    basis, form = niemeier(name)
    gk, gn, theta, chi = _right_glue()
    kb = sp.Matrix.vstack(ku, kw)
    c = (basis * form * kb.T) * gk.inv()                 # K-coordinates of each lambda
    left = basis - c * kb
    right = (c * gk) * sp.Matrix.vstack(*chi)
    q_left = left * (w ** 3 * form) * left.T
    q_right = right * (theta ** 3 * gn) * right.T
    q_m = theta ** 3 * gn
    vals = [q_left[i, i] - q_right[i, i] for i in range(24)] + [q_m[i, i] for i in range(gn.rows)]
    return all(sp.Rational(x).q == 1 and x % 2 == 0 for x in vals)


def d1_from_det_i(det_i: int) -> Fr:
    """D_1^2 det I = 1296 * 12 (Z6-II, R1490)."""
    r = Fr(15552, det_i)
    s = math.isqrt(r.numerator) if r.denominator == 1 else None
    return Fr(s) if s is not None and s * s == r else r


# ---------------------------------------------------------------- R1840: orbit norms

def root_orbit_norms(m) -> Counter:
    """Counter((orbit length l, c^2)) over the roots of N orthogonal to F, c the projection on the
    w-fixed space, c^2 = (1/l) sum_{j<l} alpha . w^j alpha."""
    from strings4d.niemeier_completion import massless_untwisted_roots
    out = Counter()
    g, form = m.element, m.left_form
    for a, d in massless_untwisted_roots(m):
        v = sp.Matrix([list(a)])
        c2 = sum(((v * g ** j) * form * v.T)[0] for j in range(d)) / sp.Integer(d)
        out[(d, Fr(int(sp.Rational(c2).p), int(sp.Rational(c2).q)))] += 1
    return out


def orbit_norm(length: int) -> Fr:
    """c^2 of an orbit of l pairwise orthogonal roots: 2 / l."""
    return Fr(2, length)


# ---------------------------------------------------------------- R1841: minuscule lemma

def weight_bound(c2: Fr) -> float:
    """Largest |2 q.c / c^2| allowed by Cauchy-Schwarz for q^2 = 1/3: 2 / sqrt(3 c^2)."""
    return 2 / math.sqrt(3 * c2)


def family_weights(orb, spec) -> tuple[list, Counter]:
    """(positive gauge roots c (one of each +-c pair), Counter over the 1/6-sector family charges of
    their weight vectors (2 q.c / c^2 for each c))."""
    from strings4d import front_a3 as fa
    from strings4d import front_b36 as f36
    gi = f36._gram_inv(orb)

    def dot(x, y):
        return (sp.Matrix([list(x)]) * gi * sp.Matrix(list(y)))[0]
    roots = [c for (c, _), n in fa.gauge_bosons({0: spec[0]})[0].items() if any(c)]
    pos = [c for c in roots if c > tuple(-x for x in c)]
    fam = sorted({c for (c, r, _), n in spec[1].items() if r[0] == -Fr(1, 2)})
    return pos, Counter(tuple(2 * dot(q, c) / dot(c, c) for c in pos) for q in fam)


def su2_multiplets(weights: Counter) -> Counter:
    """Decompose families under SU(2)^k when every weight is in {-1, 0, 1}: a weight vector with m
    non-zero entries is one component of a (2, ..., 2) of dimension 2^m; returns Counter(m ->
    number of multiplets)."""
    out = Counter()
    for wv, n in weights.items():
        m = sum(1 for x in wv if x)
        out[m] += Fr(n, 2 ** m)
    return Counter({m: int(n) for m, n in out.items()})


# ---------------------------------------------------------------- models

def a1_model():
    """Z6-II model on N(A1^24) with w = M24 6A and the rootless A2(2) plane A1_PLANE (D_1 = 3)."""
    from strings4d.niemeier_completion import GluedModelNiemeier
    ku = sp.Matrix([[sp.Rational(x.numerator, x.denominator) if isinstance(x, Fr) else x
                     for x in A1_PLANE[0]]])
    kw = sp.Matrix([list(A1_PLANE[1])])
    return GluedModelNiemeier("A1^24", ku, kw, a1_element(M24_6A))


def a2_model(plane: int = 0):
    """Z6-II model on N(A2^12) with the 1^4 2^4 element A2_1424 and its plane number `plane` with
    det I = 1728."""
    from strings4d.niemeier_completion import GluedModelNiemeier
    w = a2_element(A2_1424)
    _, _, reps = a2_2_planes("A2^12", w)
    ku, kw = reps[1728][plane]
    return GluedModelNiemeier("A2^12", ku, kw, w)


def _row(v) -> sp.Matrix:
    return sp.Matrix([[sp.Rational(x.numerator, x.denominator) if isinstance(x, Fr) else x
                       for x in v]])


def a2_dl3_model():
    """Z6-II model on N(A2^12) with the D_L = 3 element A2_DL3 and the plane A2_DL3_PLANE."""
    from strings4d.niemeier_completion import GluedModelNiemeier
    return GluedModelNiemeier("A2^12", _row(A2_DL3_PLANE[0]), _row(A2_DL3_PLANE[1]),
                              a2_element(A2_DL3))


def engine_summary(m, a) -> dict:
    """Exact-engine read-out of one shift coset: gauge content, families and consistency."""
    from strings4d import front_a3 as fa
    from strings4d import front_b25 as f25
    from strings4d import front_b36 as f36
    orb = f25.orbifold(m, a, "Z6-II")
    spec = fa.spectrum(orb)
    ga = f36.gauge_action(orb, spec)
    pos, wts = family_weights(orb, spec)
    return {"vectors": {k: sum(v.values()) for k, v in fa.gauge_bosons(spec).items()},
            "neutral": ga["neutral"], "root_norms": ga["root_norms"], "moves": ga["moves"],
            "profile": f25.family_profile(spec), "anomaly_free": f25.anomaly_free(spec),
            "tachyons": fa.tachyons(orb), "susy": fa.supersymmetries(orb, spec),
            "weights": wts, "positive_roots": len(pos)}


__all__ = ["A1_PLANE", "A2_1424", "A2_DL3", "A2_DL3_PLANE", "M12_SHAPES", "M24_3A", "M24_6A",
           "M24_SHAPES", "MONODROMY_A1", "MONODROMY_A2", "a1_element", "a1_model", "a2_2_planes",
           "a2_dl3_model", "a2_element", "a2_model", "cycle_shape", "cycles", "d1_from_det_i",
           "engine_summary", "family_weights", "frame_solutions", "h1_holds", "is_six_a",
           "orbit_norm", "preserves_code", "root_orbit_norms", "su2_multiplets", "weight_bound"]
