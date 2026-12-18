"""Front B-18: complex line => chiral as a theorem, the (3,3,3) pattern as three more complex lines,
and why Leech forces the right twist Z6-II (1/2 + 1/3 + 1/6 = 1).

Author: opus-5.5-high (2026-12-17). Note: notes/front-b-18.md (R1420-R1426). Issue #606.
Builds on front_b13 (Lambda^{6A} = A2 (x) D4), front_b15 (R1410-R1416), front_b7/front_b8
(D_1 = [K* : pi_K(Lambda^g)], chirality <=> 3 | D_1) and front_a7 (R1505: Z6-I or Z6-II).

1. The tensor lattice N = A2 (x) D4 (pure algebra, R1420). Every norm-4 vector of N is a pure
   tensor u (x) beta (u a minimal vector of A2, beta a root of D4): writing
   x = e1 (x) f + e2 (x) f', x.x = f.f + f'.f' + (f - f').(f - f') = 4 forces two of f, f',
   f - f' to be roots and the third zero. Hence every plane A2(2) spanned by norm-4 vectors is
   either a complex line A2 (x) beta
   (12 of them) or a real plane u (x) B with B an A2 subsystem of D4 (3 x 16 = 48). For a complex
   line pi_K(N) = A2 (x) beta/2 and K* = A2* (x) beta/2, so D_1 = [A2* : A2] = 3 = |Z[w]/(1 - w)|;
   for a real plane pi_K(N) = (u/2) (x) B* = K*, so D_1 = 1. O(N) is transitive on each kind.
2. The 27 charges (R1422). In the chiral model the invariant lattice I = Lambda^g ∩ K^perp =
   A2 (x) <beta1, beta2, beta3> = A2(2)^3; the projections of the 27 family charges on the three
   complex lines A2 (x) beta_i take exactly 3 values each (an equilateral triangle: an omega-orbit),
   and the 27 charges are exactly the 27 triples: the (3,3,3) pattern is the frame
   alpha, beta1, beta2, beta3 of D4, one Z3 = Z[w]/(1 - w) per frame root (3 x 27 = 3^4).
3. The right twist (R1423-R1424). If a right twist theta_R of order 6, without fixed plane and with
   spinor lift of order 6 (R1505: Z6-I (1,1,2)/6 or Z6-II (1,2,3)/6), glues to a plane F of the
   Leech lattice (any g in Co0), then by the gluing lemma of R1416 theta_R lies in W(R_M), R_M of
   rank 6 and det R_M >= det K >= 12. The only rank-6 simply-laced root systems with det >= 12 and
   a Weyl element of type Z6-I or Z6-II are A2 + D4 and A5 + A1, both only Z6-II; A5 + A1 has the
   wrong discriminant form. So theta_R = Coxeter(A2) x Coxeter(D4), angles 1/3 and (1/6, 1/2):
   1/6 + 1/3 + 1/2 = 1. Z6-I needs E6 (det 3), i.e. roots. The Hurwitz (quaternion) order-6
   rotation of D4 is isoclinic (1/6, 1/6) and lies outside W(D4): triality, not a Weyl element.
"""

from __future__ import annotations

import itertools
from collections import Counter
from functools import cache

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d import front_b13 as b13

A2 = sp.Matrix(b13.A2)
D4 = sp.Matrix(b13.D4)
A2_ROTATION = sp.Matrix([[0, 1], [-1, -1]])        # omega on A2 in the simple-root basis


# ================================================================ 1. the tensor lattice A2 (x) D4

@cache
def tensor_gram() -> sp.Matrix:
    """Gram of N = A2 (x) D4 in the basis e_i (x) f_j, index 4 i + j."""
    return sp.Matrix(b13.a2_tensor_d4())


def _vectors(gram: sp.Matrix, norm: int) -> list[sp.Matrix]:
    g = [[int(x) for x in r] for r in gram.tolist()]
    return [sp.Matrix([v]) for v in b13.vectors_by_norm(g, norm).get(norm, [])]


@cache
def d4_roots() -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(int(x) for x in v) for v in _vectors(D4, 2))


@cache
def a2_minimal() -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(int(x) for x in v) for v in _vectors(A2, 2))


def pure_tensor_factors(x: sp.Matrix) -> tuple[tuple[int, ...], tuple[int, ...]] | None:
    """(u, beta) with x = u (x) beta, u a minimal vector of A2 and beta a root of D4 (u chosen
    with first non-zero coordinate positive); None if x is not of that form."""
    m = sp.Matrix(2, 4, list(x))
    if m.rank() != 1:
        return None
    for u in a2_minimal():
        if next(c for c in u if c) < 0:
            continue
        for beta in d4_roots():
            if sp.Matrix(2, 1, list(u)) * sp.Matrix(1, 4, list(beta)) == m:
                return u, beta
    return None


@cache
def norm4_vectors() -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(int(c) for c in v) for v in _vectors(tensor_gram(), 4))


@cache
def a2_2_planes() -> tuple[tuple[tuple[int, ...], ...], ...]:
    """The planes of N spanned by two norm-4 vectors with inner product +-2 (each is an A2(2));
    a plane is given by its 6 norm-4 vectors (sorted)."""
    g = tensor_gram()
    vs = [sp.Matrix([v]) for v in norm4_vectors()]
    planes = set()
    for x, y in itertools.combinations(vs, 2):
        if abs((x * g * y.T)[0]) == 2:
            six = (x, y, -x, -y, x - y if (x * g * y.T)[0] == 2 else x + y)
            six = (*six, -six[-1])
            planes.add(tuple(sorted(tuple(int(c) for c in v) for v in six)))
    return tuple(sorted(planes))


def plane_kind(plane) -> str:
    """'complex' if the plane is A2 (x) beta (all six vectors share the D4 factor beta up to
    sign), 'real' if it is u (x) B (all share the A2 factor u up to sign)."""
    fac = [pure_tensor_factors(sp.Matrix([v])) for v in plane]
    betas = {min(b, tuple(-c for c in b)) for _, b in fac}
    us = {u for u, _ in fac}
    if len(betas) == 1:
        return "complex"
    if len(us) == 1:
        return "real"
    return "other"


def plane_basis(plane) -> sp.Matrix:
    g = tensor_gram()
    x = sp.Matrix([plane[0]])
    y = next(sp.Matrix([v]) for v in plane if abs((x * g * sp.Matrix([v]).T)[0]) == 2)
    return sp.Matrix.vstack(x, y)


def is_primitive(k: sp.Matrix) -> bool:
    s = smith_normal_form(k, domain=sp.ZZ)
    return all(abs(s[i, i]) == 1 for i in range(k.rows))


def d1_of_plane(k: sp.Matrix, gram: sp.Matrix | None = None) -> int:
    """D_1 = [K* : pi_K(N)] (R1262 with D_L = 1): pi_K(e_j) has coordinates (e_j . k_a) in the
    dual basis of K, so pi_K(N) is generated by the rows of G k^T inside K* = Z^2."""
    g = tensor_gram() if gram is None else gram
    p = g * k.T
    s = smith_normal_form(p, domain=sp.ZZ)
    return int(abs(s[0, 0] * s[1, 1]))


def glue_index(k: sp.Matrix, gram: sp.Matrix | None = None) -> int:
    """i = [N : K + K^perp] = [pi_K(N) : K] = det K / D_1 (so D_1 = 12 / i for det K = 12)."""
    g = tensor_gram() if gram is None else gram
    return int((k * g * k.T).det()) // d1_of_plane(k, g)


def glued_part_exponent(k: sp.Matrix, gram: sp.Matrix | None = None) -> int:
    """The exponent of pi_K(N)/K (the part of disc K glued into N): smallest e with
    e pi_K(N) in K. For a complex line it is 2 (only the 2-part is glued; the 3-part
    Z[w]/(1 - w) survives), for a real plane 6 (all of disc K is glued)."""
    g = tensor_gram() if gram is None else gram
    gk = k * g * k.T
    rows = g * k.T                              # pi_K(e_j) in the dual basis of K
    coeff = rows * gk.inv()                     # ... in the basis of K
    return int(sp.ilcm(*[sp.Rational(x).q for x in coeff]))


def omega_stable(k: sp.Matrix) -> bool:
    """Is the plane stable under omega (x) 1 (a complex line of D4 (x) Z[omega])?"""
    om = sp.kronecker_product(A2_ROTATION, sp.eye(4))
    return sp.Matrix.vstack(k, k * om).rank() == 2


@cache
def tensor_automorphisms() -> tuple[np.ndarray, ...]:
    """O(A2 (x) D4) (order 6912) as integer matrices acting on rows."""
    from strings4d.front_b15 import fixed_automorphisms
    g = [[int(x) for x in r] for r in tensor_gram().tolist()]
    return tuple(fixed_automorphisms(g))


def plane_orbits() -> list[tuple[str, int]]:
    """Orbits of O(A2 (x) D4) on the 60 planes: [(kind, size)]."""
    planes = a2_2_planes()
    idx = {p: i for i, p in enumerate(planes)}
    gens = _generators(tensor_automorphisms())
    seen, out = set(), []
    for p in planes:
        if p in seen:
            continue
        orb, front = {p}, [p]
        while front:
            new = []
            for q in front:
                for a in gens:
                    img = tuple(sorted(tuple(int(c) for c in np.array(v) @ a) for v in q))
                    assert img in idx
                    if img not in orb:
                        orb.add(img)
                        new.append(img)
            front = new
        seen |= orb
        out.append((plane_kind(p), len(orb)))
    return out


def _generators(auts) -> list[np.ndarray]:
    from strings4d.front_b15 import generating_set
    return generating_set(list(auts))


def complex_line_d1(v: tuple[int, ...]) -> int:
    """D_1 of the complex line A2 (x) v for a primitive v in D4: 3 c(v)^2, c(v) = gcd(v . D4)."""
    k = sp.Matrix([[*[c for c in v], 0, 0, 0, 0], [0, 0, 0, 0, *v]])
    return d1_of_plane(k)


# ================================================================ 2. the 27 charges

def charge_planes() -> dict:
    """In the chiral Leech model (front_b12), split the invariant lattice I = A2(2)^3 into the
    three planes spanned by its norm-4 vectors, and project the 27 family charges on them.
    Returns the labels per plane, the number of distinct triples, the projected norms and the
    Gram of the three projections in each plane."""
    from strings4d import front_b12 as b12
    from strings4d import leech as lch
    from strings4d import z6ii_chirality as zc
    m = b12.leech_model(b12.CHIRAL)
    charges = b12.family_charges()
    _, g = zc.invariant_basis(m, 1)
    t, red = lch.lll_gram([[int(x) for x in r] for r in g.tolist()])
    t, gr = sp.Matrix(t), sp.Matrix(red)
    assert t * g * t.T == gr
    cs = [sp.Matrix([c]) * t.T for c in charges]               # p . b'_j in the reduced basis
    v4 = _vectors(gr, 4)
    planes: list[list[sp.Matrix]] = []
    for v in v4:
        for p in planes:
            if (v * gr * p[0].T)[0] != 0:
                p.append(v)
                break
        else:
            planes.append([v])
    gi = gr.inv()
    labels, proj_norms, tri_grams = [], set(), []
    bases = []
    for p in planes:
        x = p[0]
        y = next(q for q in p if abs((q * gr * x.T)[0]) == 2)
        bases.append(sp.Matrix.vstack(x, y))
    for c in cs:
        lab = []
        for b in bases:
            pg = b * gr * b.T
            pair = c * b.T                                       # (p.x, p.y)
            lab.append(tuple(pair))
            proj_norms.add((pair * pg.inv() * pair.T)[0])
        labels.append(tuple(lab))
    for i, b in enumerate(bases):
        vals = sorted({lab[i] for lab in labels})
        pg = b * gr * b.T
        vm = sp.Matrix(vals)
        tri_grams.append(vm * pg.inv() * vm.T)
    total = {(c * gi * c.T)[0] for c in cs}
    orth = all((bases[i] * gr * bases[j].T).is_zero_matrix
               for i, j in itertools.combinations(range(3), 2))
    return {"plane_sizes": [len(p) for p in planes],
            "per_plane": [len({lab[i] for lab in labels}) for i in range(3)],
            "triples": len(set(labels)), "proj_norms": proj_norms, "triangle_grams": tri_grams,
            "total_norms": total, "orthogonal": orth}


def tensor_internal_lattice(alpha: tuple[int, ...]) -> dict:
    """For K = A2 (x) alpha: I = K^perp in A2 (x) D4 is A2 (x) <beta1, beta2, beta3>, with Gram
    A2(2)^3 (det 1728); its norm-4 vectors are the 18 u (x) beta_i."""
    g = tensor_gram()
    k = sp.Matrix([[*alpha, 0, 0, 0, 0], [0, 0, 0, 0, *alpha]])
    perp = []
    for v in norm4_vectors():
        if (k * g * sp.Matrix([v]).T).is_zero_matrix:
            perp.append(v)
    betas = {min(b, tuple(-c for c in b)) for _, b in (pure_tensor_factors(sp.Matrix([v]))
                                                         for v in perp)}
    d4 = D4
    orth = all((sp.Matrix([a]) * d4 * sp.Matrix([b]).T)[0] == 0
               for a, b in itertools.combinations([*betas, alpha], 2))
    return {"norm4": len(perp), "betas": len(betas), "frame": orth}


# ================================================================ 3. the right twist

def _phi_of_xl_minus_1(ell: int) -> Counter:
    return Counter({d: 1 for d in sp.divisors(ell)})


def _phi_of_xl_plus_1(ell: int) -> Counter:
    return Counter({d: 1 for d in sp.divisors(2 * ell) if ell % d != 0})


def _partitions(n: int, maxpart: int | None = None):
    maxpart = n if maxpart is None else maxpart
    if n == 0:
        yield ()
        return
    for p in range(min(n, maxpart), 0, -1):
        for rest in _partitions(n - p, p):
            yield (p, *rest)


def weyl_charpolys(kind: str, n: int) -> set[tuple[tuple[int, int], ...]]:
    """Characteristic polynomials (as sorted cyclotomic multiplicities) of the elements of
    W(X_n): A_n by cycle types of S_{n+1} (prod (t^l - 1)/(t - 1)); D_n by signed cycle types with
    an even number of negative cycles (prod (t^l - 1) prod (t^m + 1)); E_6 by generating W(E6)."""
    out = set()
    if kind == "A":
        for lam in _partitions(n + 1):
            c = Counter()
            for ell in lam:
                c += _phi_of_xl_minus_1(ell)
            c[1] -= 1
            out.add(tuple(sorted((k, v) for k, v in c.items() if v)))
    elif kind == "D":
        for npos in range(n + 1):
            for pos in _partitions(npos):
                for neg in _partitions(n - npos):
                    if len(neg) % 2:
                        continue
                    c = Counter()
                    for ell in pos:
                        c += _phi_of_xl_minus_1(ell)
                    for ell in neg:
                        c += _phi_of_xl_plus_1(ell)
                    out.add(tuple(sorted(c.items())))
    elif kind == "E" and n == 6:
        out = e6_charpolys()
    else:
        raise ValueError(kind)
    return out


E6_CARTAN = [[2, -1, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0], [0, -1, 2, -1, 0, -1],
             [0, 0, -1, 2, -1, 0], [0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 2]]


@cache
def e6_charpolys() -> set[tuple[tuple[int, int], ...]]:
    c = np.array(E6_CARTAN, dtype=np.int64)
    gens = []
    for i in range(6):
        s = np.eye(6, dtype=np.int64)
        s[:, i] -= c[:, i]                     # row action: v -> v - (v . a_i) e_i (root coords)
        gens.append(s)
    seen = {np.eye(6, dtype=np.int64).tobytes()}
    front = [np.eye(6, dtype=np.int64)]
    elems = [front[0]]
    while front:
        new = []
        for x in front:
            for s in gens:
                y = x @ s
                k = y.tobytes()
                if k not in seen:
                    seen.add(k)
                    new.append(y)
                    elems.append(y)
        front = new
    assert len(elems) == 51840
    t = sp.symbols("t")
    out = set()
    polys = {tuple(np.rint(np.poly(e.astype(float))).astype(int)) for e in elems}
    for co in polys:
        p = sp.Poly(list(co), t)
        mult = Counter()
        for d in range(1, 13):
            phi = sp.Poly(sp.cyclotomic_poly(d, t), t)
            while True:
                q, r = sp.div(p, phi)
                if r.is_zero and p.degree() > 0:
                    p, mult[d] = q, mult[d] + 1
                else:
                    break
        assert p.degree() == 0
        out.add(tuple(sorted(mult.items())))
    return out


Z6_I = ((3, 1), (6, 2))                 # (1, 1, 2)/6: Phi_6^2 Phi_3
Z6_II = ((2, 2), (3, 1), (6, 1))        # (1, 2, 3)/6: Phi_2^2 Phi_3 Phi_6

COMPONENTS = [*[("A", n, n + 1) for n in range(1, 7)], *[("D", n, 4) for n in range(4, 7)],
              ("E", 6, 3)]


def rank6_systems() -> list[tuple[tuple[tuple[str, int], ...], int]]:
    """All simply-laced root systems of rank 6 with their determinants."""
    out = []

    def rec(start, rank, chosen):
        if rank == 6:
            out.append((tuple((c[0], c[1]) for c in chosen), int(np.prod([c[2] for c in chosen]))))
            return
        for i in range(start, len(COMPONENTS)):
            if rank + COMPONENTS[i][1] <= 6:
                rec(i, rank + COMPONENTS[i][1], [*chosen, COMPONENTS[i]])

    rec(0, 0, [])
    return out


def z6_types(system) -> set[str]:
    """Which of Z6-I, Z6-II occur as characteristic polynomials of elements of W(system)."""
    found = set()
    for combo in itertools.product(*[weyl_charpolys(k, n) for k, n in system]):
        c = Counter()
        for part in combo:
            c += Counter(dict(part))
        key = tuple(sorted((k, v) for k, v in c.items() if v))
        if key == Z6_I:
            found.add("Z6-I")
        if key == Z6_II:
            found.add("Z6-II")
    return found


def right_twist_census(min_det: int = 12) -> list[dict]:
    """Every rank-6 root system with a Weyl element of type Z6-I or Z6-II, its det and whether
    det >= min_det (= the smallest det of a rootless even binary lattice, front_b15)."""
    out = []
    for sysm, det in rank6_systems():
        ty = z6_types(sysm)
        if ty:
            out.append({"system": sysm, "det": det, "types": ty, "leech_ok": det >= min_det})
    return out


def cartan(system) -> sp.Matrix:
    blocks = []
    for k, n in system:
        if k == "A":
            m = 2 * sp.eye(n)
            for i in range(n - 1):
                m[i, i + 1] = m[i + 1, i] = -1
            blocks.append(m)
        elif k == "D":
            m = 2 * sp.eye(n)
            for i in range(n - 2):
                m[i, i + 1] = m[i + 1, i] = -1
            m[n - 3, n - 1] = m[n - 1, n - 3] = -1
            blocks.append(m)
        else:
            blocks.append(sp.Matrix(E6_CARTAN))
    return sp.diag(*blocks)


def anti_isometric_to_a2_2(system) -> bool:
    """Does the discriminant form of the root lattice equal minus that of K = A2(2)?"""
    from strings4d.leech_plane import find_anti_isometry
    k = sp.Matrix([[4, -2], [-2, 4]])
    return find_anti_isometry(k, cartan(system)) is not None


@cache
def e8_vectors() -> tuple[np.ndarray, np.ndarray]:
    """Roots (240) and norm-4 vectors (2160) of E8, in doubled coordinates (x.x = 4 norm)."""
    vs = []
    for v in itertools.product(range(-4, 5, 2), repeat=8):
        a = np.array(v)
        if (a @ a) in (8, 16) and (a.sum() // 2) % 2 == 0:
            vs.append(a)
    for s in itertools.product((-1, 1, -3, 3), repeat=8):
        a = np.array(s)
        if (a @ a) in (8, 16) and (a.sum() // 2) % 2 == 0:
            vs.append(a)
    vs = np.array(vs)
    n = (vs * vs).sum(1)
    return vs[n == 8], vs[n == 16]


def e8_complements() -> Counter:
    """For u a fixed norm-4 vector of E8 and every norm-4 v with u.v = 2 (so <u, v> = A2(2)):
    the number of E8 roots orthogonal to both (30 = |A2 + D4|), counted over v."""
    roots, n4 = e8_vectors()
    assert len(roots) == 240 and len(n4) == 2160
    u = n4[0]
    out = Counter()
    for v in n4[(n4 @ u) == 8]:
        out[int(((roots @ u == 0) & (roots @ v == 0)).sum())] += 1
    return out


def complement_type(u: np.ndarray, v: np.ndarray) -> tuple[int, int]:
    """(number of roots, det of the root lattice) of the roots of E8 orthogonal to u and v."""
    roots, _ = e8_vectors()
    r = roots[(roots @ u == 0) & (roots @ v == 0)]
    g = sp.Matrix((r @ r.T) // 4)
    rk = g.rank()
    # a Z-basis of the root lattice via HNF of the root coordinates
    from strings4d.leech import _int_row_reduce
    hh, _, rr = _int_row_reduce(np.array(r.tolist(), dtype=object))
    b = sp.Matrix(hh[:rr])
    assert rr == rk == 6
    return len(r), int((b * b.T / 4).det())


# ---------------------------------------------------------------- the Hurwitz alternative

def hurwitz_basis() -> sp.Matrix:
    """A Z-basis of the Hurwitz order (rows in the coordinates 1, i, j, k)."""
    h = sp.Rational(1, 2)
    return sp.Matrix([[h, h, h, h], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])


def _left_mult(q) -> sp.Matrix:
    a, b, c, d = q
    # (a + b i + c j + d k) * (x + y i + z j + w k), as a row action on (x, y, z, w)
    return sp.Matrix([[a, b, c, d], [-b, a, d, -c], [-c, -d, a, b], [-d, c, -b, a]])


def hurwitz_order6_rotation() -> dict:
    """Left multiplication by the unit (1 + i + j + k)/2 on the Hurwitz order H (= D4 with norm
    2 N(q)): order 6, characteristic polynomial Phi_6^2 (isoclinic angles 1/6, 1/6), an
    automorphism of D4 but not an element of W(D4) (generated by the 24 unit reflections)."""
    hb = hurwitz_basis()
    h = sp.Rational(1, 2)
    lm = _left_mult((h, h, h, h))
    a = hb * lm * hb.inv()
    assert all(x.is_integer for x in a)
    gram = 2 * hb * hb.T
    assert a * gram * a.T == gram
    t = sp.symbols("t")
    cp = sp.factor(a.charpoly(t).as_expr())
    order = next(n for n in range(1, 13) if a ** n == sp.eye(4))
    # W(D4) generated by the reflections in the 24 units (norm 2 in the form 2N)
    units = [v for v in itertools.product(range(-2, 3), repeat=4)
             if (sp.Matrix([v]) * gram * sp.Matrix([v]).T)[0] == 2]
    refl = []
    for r in units:
        rv = sp.Matrix([r])
        refl.append(np.array((sp.eye(4) - gram * rv.T * rv).tolist(), dtype=np.int64))
    seen = {np.eye(4, dtype=np.int64).tobytes()}
    front = [np.eye(4, dtype=np.int64)]
    while front:
        new = []
        for x in front:
            for s in refl:
                y = x @ s
                k = y.tobytes()
                if k not in seen:
                    seen.add(k)
                    new.append(y)
        front = new
    am = np.array(a.tolist(), dtype=np.int64)
    return {"order": order, "charpoly": cp, "units": len(units), "weyl_order": len(seen),
            "in_weyl": am.tobytes() in seen, "preserves_d4": True}
