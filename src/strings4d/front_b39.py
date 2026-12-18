"""Front B-39: colour on a line. The line rule (gauge group inside SU(3)^3) and the D4^6 model
with SU(3) x SU(3) acting on the fixed-point families.

Author: opus-5.5-high (2026-12-18). Note: notes/front-b-39.md (R1980-R1987). Issue #606.
Continues front_b37 (R1840-R1845: M24 6A on N(A1^24) gives SU(2) x SU(2) on two lines).

1. Line rule (R1980). In a Z6-II model with D_1 = 3 the net chiral index is 3 on the 27 charges
   S27 = {u1 + u2 + u3} (u_i one of the three weights of line i, the 3^3 pattern) and zero on the
   other 1/6-sector charges. A gauge root c whose su(2) Cartan lies in the U(1)^6 acts by its Weyl
   reflection s_c, which must map S27 to itself. The isometries of R^6 preserving S27 are the
   automorphisms of the Hamming graph H(3, 3), S3 wr S3 (order 1296), and exactly 9 of them are
   reflections: the transpositions inside one line. So every such root is a line root
   u_i^a - u_i^b (c^2 = 1/3, one line), and the visible gauge algebra is a root subsystem of
   A2 + A2 + A2: on each line nothing, SU(2) or SU(3). Roots with c^2 = 2/3, 1 or 4/3 can survive
   only together with extra neutral vectors (hidden Cartan directions), as in N(D4^6) R1803.
2. Index rule (R1981). A line root has c^2 = 1/3 = 2/6, i.e. embedding index 6 in the Niemeier
   algebra. For an l-cycle of components with monodromy mu, a root of the fixed algebra has index
   l k', with k' in {1, 2, 3, 4} the index of a fixed-point subalgebra of a finite-order
   automorphism (k' = 2: short roots of an outer involution; k' = 3: the su(3) or short G2 roots of
   an order-3 outer automorphism of D4). The 6A frame budget (Phi6^2) leaves three sources of an
   SU(3) of index 6: a 6-cycle of A2's (only N(A2^12), M12 6A: no D_1 = 3, R1842), a 3-cycle of
   E6 or A5 with outer monodromy (N(E6^4), N(A5^4 D4)), a 2-cycle of D4's with order-3 outer
   monodromy (N(D4^6)).
3. Census (R1982). Every code automorphism of N(E6^4), N(A5^4 D4) with a 3-cycle, and of N(D4^6)
   with a 2-cycle whose monodromy is an order-3 outer automorphism, times every Weyl class of the
   monodromies with the 6A frame shape: only N(D4^6) has rootless A2(2) planes with D_1 = 3 and H1.
4. The D4^6 model (R1983-R1985). w = omega . (2 3)(4 5), the order-6 element of the umbral group
   3.S6 that multiplies the hexacode by omega (triality on every D4) and swaps two pairs of
   components. Z6-II, N = 1, no tachyons, anomaly free; gauge group SU(3) x SU(3) x U(1)^2, each
   SU(3) the index-6 su(3) of one 2-cycle; families 3 x [(3, 3)] per value of the abelian line.

Coordinates: Niemeier lattices from strings4d.niemeier_glue (root coordinates, block Cartan form,
row vectors, x -> x w).
"""

from __future__ import annotations

import functools
import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_b22 as f22
from strings4d import front_b37 as f37
from strings4d.niemeier_completion import block_offsets
from strings4d.niemeier_glue import GLUE, _class_weight, code
from strings4d.rigid_wilson_lines import cartan

# ---------------------------------------------------------------- R1980: the line rule

LINE_GRAM = sp.Matrix([[2, -1], [-1, 2]]) / 18          # the three weights of a line, norm 1/9
LINE_WEIGHTS = ((1, 0), (0, 1), (-1, -1))


def s27() -> dict[tuple, sp.Matrix]:
    """{(a, b, c) in (Z/3)^3: u1^a + u2^b + u3^c} in R^6 = three orthogonal lines."""
    return {p: sp.Matrix([[*LINE_WEIGHTS[p[0]], *LINE_WEIGHTS[p[1]], *LINE_WEIGHTS[p[2]]]])
            for p in itertools.product(range(3), repeat=3)}


def s27_gram() -> sp.Matrix:
    return sp.diag(LINE_GRAM, LINE_GRAM, LINE_GRAM)


def hamming_automorphisms() -> list:
    """S3 wr S3 acting on (Z/3)^3: permute the lines, then permute the values in each line."""
    perms = list(itertools.permutations(range(3)))
    return [functools.partial(_ham, pi, s) for pi in perms
            for s in itertools.product(perms, repeat=3)]


def _ham(pi, s, p):
    return tuple(s[i][p[pi[i]]] for i in range(3))


def s27_isometries() -> list[sp.Matrix]:
    """The 6 x 6 matrices (x -> x M) of the isometries of R^6 preserving S27. Since <q, q'> =
    1/3 - d(q, q')/6 (d = Hamming distance), every such isometry is a Hamming automorphism and
    every Hamming automorphism is one: the group is S3 wr S3."""
    pts = s27()
    base = [(0, 0, 0), (1, 0, 0), (2, 0, 0), (0, 1, 0), (0, 2, 0), (0, 0, 1)]
    bi = sp.Matrix.vstack(*[pts[p] for p in base]).inv()
    out = []
    for h in hamming_automorphisms():
        m = bi * sp.Matrix.vstack(*[pts[h(p)] for p in base])
        assert all(pts[p] * m == pts[h(p)] for p in pts)
        out.append(m)
    return out


def s27_reflections() -> list[sp.Matrix]:
    """Normals c (rows) of the reflections among the S27 isometries."""
    out = []
    for m in s27_isometries():
        e = m - sp.eye(6)
        if e.rank() == 1 and m * m == sp.eye(6):
            out.append(next(e.row(i) for i in range(6) if any(e.row(i))))
    return out


def lines_moved(c) -> int:
    """Number of lines on which a charge c (S27 coordinates) is non-zero."""
    return sum(1 for i in range(3) if any(c[2 * i:2 * i + 2]))


def reflection_preserves_s27(c) -> bool:
    """Does the reflection in c map S27 to itself?"""
    g = s27_gram()
    v = sp.Matrix([list(c)])
    c2 = (v * g * v.T)[0]
    pts = {tuple(p) for p in s27().values()}
    for p in s27().values():
        img = p - 2 * (p * g * v.T)[0] / c2 * v
        if tuple(img) not in pts:
            return False
    return True


# ---------------------------------------------------------------- R1981: index-6 sources

KAC_INDICES = (1, 2, 3, 4)     # indices of fixed-point subalgebras of finite-order automorphisms


def index_six_splittings() -> list[tuple[int, int]]:
    """(cycle length l, component index k') with l k' = 6, l in {1, 2, 3, 6}."""
    return [(ln, k) for ln in (1, 2, 3, 6) for k in KAC_INDICES if ln * k == 6]


# ---------------------------------------------------------------- automorphisms of components

def perm_matrix(p) -> np.ndarray:
    m = np.zeros((len(p), len(p)), dtype=np.int64)
    for i, j in enumerate(p):
        m[i, j] = 1
    return m


def diagram_automorphisms(kind: str, n: int) -> list[tuple[int, ...]]:
    """Node permutations of the Dynkin diagram (node order of rigid_wilson_lines.cartan)."""
    if (kind, n) == ("E", 6):
        return [(0, 1, 2, 3, 4, 5), (5, 1, 4, 3, 2, 0)]
    if kind == "A":
        return [tuple(range(n)), tuple(range(n - 1, -1, -1))]
    if (kind, n) == ("D", 4):
        out = []
        for p in itertools.permutations((0, 2, 3)):
            q = [0, 1, 0, 0]
            for a, b in zip((0, 2, 3), p, strict=True):
                q[a] = b
            out.append(tuple(q))
        return out
    if kind == "D":
        return [tuple(range(n)), tuple(range(n - 2)) + (n - 1, n - 2)]
    return [tuple(range(n))]


TRIALITY = (2, 1, 3, 0)        # D4 nodes 0 -> 2 -> 3 -> 0 (node 1 central)


@functools.cache
def weyl_group(kind: str, n: int) -> tuple[np.ndarray, ...]:
    c = f22._mat(cartan(kind, n))
    gens = [f22.reflection(c, [int(i == j) for j in range(n)]) for i in range(n)]
    return tuple(np.array(g, dtype=np.int64).reshape(n, n)
                 for g in f22.generate_group(gens, n, limit=10 ** 6))


def _key(m) -> tuple:
    return tuple(int(x) for x in np.asarray(m).flatten())


@functools.cache
def coset_classes(kind: str, n: int, diagram: tuple[int, ...]) -> tuple[np.ndarray, ...]:
    """Representatives of the W-conjugacy classes in the coset W d (d the diagram permutation)."""
    d = perm_matrix(diagram)
    c = f22._mat(cartan(kind, n))
    gens = [np.array(f22.reflection(c, [int(i == j) for j in range(n)]), dtype=np.int64)
            for i in range(n)]
    seen, reps = set(), []
    for w in weyl_group(kind, n):
        m = w @ d
        if _key(m) in seen:
            continue
        orbit, front = {_key(m)}, [m]
        while front:
            nxt = []
            for x in front:
                for g in gens:
                    y = g @ x @ g
                    if _key(y) not in orbit:
                        orbit.add(_key(y))
                        nxt.append(y)
            front = nxt
        seen |= orbit
        reps.append(m)
    return tuple(reps)


def class_permutation(kind: str, n: int, diagram) -> dict[int, int]:
    """Glue class i -> j induced by a diagram automorphism."""
    labels = {"A": n + 1, "D": 4, "E": 3 if n == 6 else 2}[kind]
    m = sp.Matrix(perm_matrix(diagram).tolist())
    out = {}
    for i in range(labels):
        v = _class_weight(kind, n, i) * m
        out[i] = next(j for j in range(labels)
                      if all(x.is_integer for x in v - _class_weight(kind, n, j)))
    return out


def code_automorphisms(name: str, shape_filter=None) -> list[tuple[tuple, tuple]]:
    """(sigma, diagrams): component i -> sigma(i) through diagram automorphism diagrams[i], mapping
    the glue code to itself (checked on the generators; the induced map on glue classes is
    additive). With a filter on the cycle shape of sigma."""
    comps, gens = GLUE[name]
    cw = code(name)
    opts = [[(d, class_permutation(k, n, d)) for d in diagram_automorphisms(k, n)]
            for k, n in comps]
    out = []
    for sig in itertools.permutations(range(len(comps))):
        if any(comps[i] != comps[sig[i]] for i in range(len(comps))):
            continue
        if shape_filter and not shape_filter(f37.cycle_shape(list(sig))):
            continue
        for choice in itertools.product(*opts):
            ok = True
            for wd in gens:
                v = [0] * len(comps)
                for i in range(len(comps)):
                    v[sig[i]] = choice[i][1][wd[i]]
                if tuple(v) not in cw:
                    ok = False
                    break
            if ok:
                out.append((tuple(sig), tuple(c[0] for c in choice)))
    return out


def monodromy(sig, diagrams, cyc) -> np.ndarray:
    mu = np.eye(len(diagrams[cyc[0]]), dtype=np.int64)
    for i in cyc:
        mu = mu @ perm_matrix(diagrams[i])
    return mu


def _cycle_exponents(length: int, mu: np.ndarray):
    x = f37.X
    p = sp.Poly((x ** length * sp.eye(mu.shape[0]) - sp.Matrix(mu.tolist())).det(), x)
    e = f37._cyclotomic_exponents(p)
    return None if e is None else tuple(e[i] for i in (1, 2, 3, 6))


def six_a_elements(name: str, sig, diagrams) -> list[tuple[sp.Matrix, tuple]]:
    """Every element (code automorphism) x (Weyl elements) with the 6A frame shape, one per choice
    of W-conjugacy class of each cycle's monodromy (Weyl part on the first block of the cycle):
    [(24 x 24 matrix, ((cycle length, cyclotomic exponents of its block), ...))]."""
    comps, _ = GLUE[name]
    offs = block_offsets(name)
    cycles = f37.cycles(list(sig))
    per = []
    for cyc in cycles:
        kind, n = comps[cyc[0]]
        mu = monodromy(sig, diagrams, cyc)
        dkey = tuple(int(np.argmax(mu[i])) for i in range(n))
        opts = []
        for m in coset_classes(kind, n, dkey):
            e = _cycle_exponents(len(cyc), m)
            if e is not None and all(a <= b for a, b in zip(e, f22.FRAME_6A, strict=True)):
                opts.append((m, e, mu))
        per.append(opts)
    out = []
    for choice in itertools.product(*per):
        if tuple(sum(c[1][i] for c in choice) for i in range(4)) != f22.FRAME_6A:
            continue
        w = sp.zeros(24, 24)
        for cyc, (m, _, mu) in zip(cycles, choice, strict=True):
            for pos, i in enumerate(cyc):
                _, n, ci = offs[i]
                cj = offs[sig[i]][2]
                b = perm_matrix(diagrams[i])
                if pos == 0:
                    b = (m @ np.round(np.linalg.inv(mu)).astype(np.int64)) @ b
                w[ci:ci + n, cj:cj + n] = sp.Matrix(b.tolist())
        out.append((w, tuple((len(c), x[1]) for c, x in zip(cycles, choice, strict=True))))
    return out


def d1_three_h1_planes(name: str, w: sp.Matrix) -> tuple[int, Counter, list]:
    """(det S, Counter(det I), [rootless A2(2) planes with det I = 1728 (D_1 = 3) and H1])."""
    det_s, cnt, reps = f37.a2_2_planes(name, w)
    good = [(u, v) for u, v in reps.get(1728, []) if f37.h1_holds(name, u, v, w)]
    return det_s, cnt, good


# ---------------------------------------------------------------- R1983: the D4^6 model

D4_SIGMA = (0, 1, 3, 2, 5, 4)          # two transpositions of components; 0, 1 fixed
# a rootless A2(2) plane (u, v) of N(D4^6)^w in the two fixed components (det I = 1728, H1):
# u = -(sum of the simple roots of D4 #0) + (sum of D4 #1), v = -alpha_1(#0) + alpha_1(#1)
D4_PLANE = ((-1, -1, -1, -1, 1, 1, 1, 1) + (0,) * 16, (0, -1, 0, 0, 0, 1, 0, 0) + (0,) * 16)


def d4_element() -> sp.Matrix:
    """omega . (2 3)(4 5): triality on every D4 (hexacode times omega), components 2 <-> 3 and
    4 <-> 5 swapped. Order 6, frame shape 1^2 2^2 3^2 6^2."""
    w = sp.zeros(24, 24)
    t = sp.Matrix(perm_matrix(TRIALITY).tolist())
    for i, j in enumerate(D4_SIGMA):
        w[4 * i:4 * i + 4, 4 * j:4 * j + 4] = t
    return w


def d4_model():
    from strings4d.niemeier_completion import GluedModelNiemeier
    ku, kw = (sp.Matrix([list(x)]) for x in D4_PLANE)
    return GluedModelNiemeier("D4^6", ku, kw, d4_element())


def survival(m, a) -> Counter:
    """Counter((orbit length l, c^2 in I-dual coordinates, survives)) over the roots of N
    orthogonal to F with c != 0: an orbit of length l gives one invariant vector iff l h . c is
    an integer (h = a . b / 6, trivial lift signs; the engine's untwisted trace)."""
    from strings4d import z6ii_chirality as zc
    from strings4d.niemeier_completion import massless_untwisted_roots
    b1, g1 = zc.invariant_basis(m, 1)
    gi = g1.inv()
    out = Counter()
    for al, d in massless_untwisted_roots(m):
        c = sp.Matrix([list(al) + [0] * 6]) * m.form * b1.T
        if not any(c):
            continue
        hc = sum(sp.Rational(x, 6) * y for x, y in zip(a, c, strict=True))
        out[(d, (c * gi * c.T)[0], (d * hc) % 1 == 0)] += 1
    return out


# ---------------------------------------------------------------- R1985: Standard-Model check

def lines_of_gram(g: sp.Matrix) -> list[tuple[int, int]]:
    """The three 2 x 2 blocks of a block-diagonal (up to permutation) Gram of I = A2(2)^3."""
    out, used = [], set()
    for i in range(g.rows):
        if i in used:
            continue
        j = next(k for k in range(g.rows) if k != i and g[i, k] != 0)
        out.append((i, j))
        used |= {i, j}
    return out


def sm_decomposition(fam_c: list, extra_c: list) -> dict:
    """Hypercharge on the line C carrying SU(2)_L (two of its three weights u^1, u^2 a doublet, Y
    = 1/6 on them, -1/3 on u^3; Y has no component on the colour line and the abelian line, as the
    9 quark doublets force). fam_c: line-C components of the family weights (u^a); extra_c: the
    line-C components of the norm-1 chiral states (-3 u^a). Returns Y of each."""
    us = sorted(set(fam_c))
    y = {us[0]: Fr(1, 6), us[1]: Fr(1, 6), us[2]: Fr(-1, 3)}
    return {"family": y, "extra": {tuple(-3 * x for x in u): -3 * y[u] for u in us}}


__all__ = ["D4_PLANE", "D4_SIGMA", "LINE_GRAM", "LINE_WEIGHTS", "TRIALITY", "code_automorphisms",
           "coset_classes", "d1_three_h1_planes", "d4_element", "d4_model", "diagram_automorphisms",
           "index_six_splittings", "lines_moved", "lines_of_gram", "monodromy",
           "reflection_preserves_s27", "s27", "s27_gram", "s27_isometries", "s27_reflections",
           "net_chiral", "readout", "six_a_elements", "sm_decomposition", "survival", "weyl_group"]


# ---------------------------------------------------------------- engine read-out

def net_chiral(spec: dict) -> dict[tuple, int]:
    """{charge q: net left-handed multiplicity > 0} over all sectors (the CPT partner -q carries
    the opposite sign and is dropped)."""
    from strings4d import front_b25 as f25
    net = {q: sum(row.values()) for q, row in f25.index_by_pair(spec).items()}
    return {q: n for q, n in net.items() if n > 0}


def readout(m, a) -> dict:
    """front_b37.engine_summary plus the net chiral spectrum and the Gram of I, from one engine
    run."""
    from strings4d import front_a3 as fa
    from strings4d import front_b25 as f25
    from strings4d import front_b36 as f36
    orb = f25.orbifold(m, a, "Z6-II")
    spec = fa.spectrum(orb)
    ga = f36.gauge_action(orb, spec)
    pos, wts = f37.family_weights(orb, spec)
    roots = [c for (c, _), n in fa.gauge_bosons({0: spec[0]})[0].items() if any(c)]
    return {"vectors": {k: sum(v.values()) for k, v in fa.gauge_bosons(spec).items()},
            "neutral": ga["neutral"], "root_norms": ga["root_norms"], "moves": ga["moves"],
            "profile": f25.family_profile(spec), "anomaly_free": f25.anomaly_free(spec),
            "tachyons": fa.tachyons(orb), "susy": fa.supersymmetries(orb, spec),
            "weights": wts, "positive_roots": len(pos), "roots": roots,
            "net": net_chiral(spec), "gram": sp.Matrix(orb.I.G.tolist())}
