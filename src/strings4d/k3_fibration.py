"""R288–R289: are the Calabi–Yau threefolds with (h11, h21) = (7, 31), (31, 7), (7, 79) K3-fibred?

Backs notes/k3-fibration.md (author opus-5.5-high, 2026-12-16).  Continues R270–R274
(notes/novelty-check.md).

Two tools, both exact (integers / sympy):

* ``weighted_k3_fibres``: the Klemm–Lerche–Mayr criterion for a hypersurface X_d in P(w1..w5)
  (arXiv:hep-th/9506112).  Pick two weights wi, wj, g = gcd(wi, wj).  The pencil
  [xi^(wj/g) : xj^(wi/g)] maps X to P^1; on the fibre the pair (xi, xj) is replaced by one
  coordinate s of weight g, so the fibre is a degree-d surface in P(g, wk, wl, wm).  It is a
  K3 surface (c1 = 0) exactly when, after dividing out the common factor k of (wk, wl, wm, d)
  (allowed because gcd(g, k) = 1 then makes P(g, k a, k b, k c) = P(g, a, b, c)), the weights
  add up to the degree: g + (wk + wl + wm)/k = d/k, i.e. wi + wj = k g.
* ``cicy_fibre_lattice``: for a complete intersection in a product of projective spaces with a
  P^1 factor, the projection onto that P^1 has as fibre the complete intersection of the same
  columns in the other factors, a Calabi–Yau surface, hence a K3 (a complete intersection
  surface is simply connected).  The hyperplane classes J_a of the other factors restrict to
  the fibre with intersection numbers  J_a . J_b = coefficient of prod_c J_c^{n_c} in
  J_a J_b prod_cols (sum_c q_{c,col} J_c).  That Gram matrix is the lattice spanned by the
  restricted ambient classes (monodromy invariant by construction).

The comparison target is the invariant lattice of the 6A model R195/R196:
G1 = U + U + D4(3) of signature (2, 6) (or (6, 2) in the other sign), so a heterotic/IIA dual
needs the fibre lattice M with U + M = G1, i.e. M = U + D4(-3) in the K3 sign: rank 6,
signature (1, 5), det -324,
discriminant group (Z/2)^2 x (Z/3)^4 (Smith form 1, 1, 3, 3, 6, 6).
"""

from __future__ import annotations

from itertools import combinations
from math import gcd

import numpy as np
import sympy as sp

# CICY no. 5100 of the Candelas–Dale–Lütken–Schimmrigk list (rows = factors P^{n},
# n = row sum - 1; columns = the 6 equations), copied from cicylist.txt (SHA-256 c443a8b4…).
CICY_5100 = (
    (1, 1, 0, 0, 0, 0),
    (1, 0, 1, 0, 0, 0),
    (1, 0, 0, 1, 0, 0),
    (1, 0, 0, 0, 1, 0),
    (0, 0, 0, 0, 0, 2),
    (0, 0, 0, 1, 1, 1),
    (0, 1, 1, 0, 0, 1),
)

D4_CARTAN = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]])


def target_lattice() -> sp.Matrix:
    """M = U + D4(-3), the fibre lattice a dual of R195 would need (K3 sign: (1, 5))."""
    u = sp.Matrix([[0, 1], [1, 0]])
    return sp.diag(u, -3 * D4_CARTAN)


# ---------------------------------------------------------------- weighted hypersurfaces
def weighted_k3_fibres(weights: tuple[int, ...]) -> list[dict]:
    """All pencils (i, j) with a K3 fibre, for X_d in P(weights), d = sum(weights)."""
    d = sum(weights)
    out = []
    for i, j in combinations(range(5), 2):
        wi, wj = weights[i], weights[j]
        g = gcd(wi, wj)
        rest = [weights[m] for m in range(5) if m not in (i, j)]
        k = gcd(gcd(rest[0], rest[1]), gcd(rest[2], d))
        if wi + wj == k * g:
            fibre = tuple(sorted([g] + [r // k for r in rest]))
            out.append({"pair": (wi, wj), "k": k, "fibre": fibre, "degree": d // k})
    return out


# ---------------------------------------------------------------- CICY
def parse_cicylist(text: str) -> list[dict]:
    """Parse the Oxford cicylist.txt: number, h11, h21 and configuration matrix."""
    out, cur = [], None
    for line in text.splitlines():
        s = line.strip()
        if s.startswith("Num "):
            cur = {"num": int(s.split(":")[1]), "rows": []}
            out.append(cur)
        elif s.startswith("H11") and cur is not None:
            cur["h11"] = int(s.split(":")[1])
        elif s.startswith("H21") and cur is not None:
            cur["h21"] = int(s.split(":")[1])
        elif s.startswith("{") and cur is not None and ":" not in s:
            cur["rows"].append(tuple(int(x) for x in s.strip("{}").split(",")))
    return out


def _top_coefficient(conf: tuple[tuple[int, ...], ...], extra: dict[int, int]) -> int:
    """Coefficient of prod J_c^{n_c} in prod_c J_c^{extra_c} * prod_cols sum_c q J_c.

    Truncated polynomial product: monomials with some exponent above n_c vanish (J^{n+1} = 0)."""
    dims = tuple(sum(r) - 1 for r in conf)
    start = tuple(extra.get(c, 0) for c in range(len(conf)))
    if any(e > n for e, n in zip(start, dims, strict=False)):
        return 0
    poly = {start: 1}
    for col in range(len(conf[0])):
        new: dict[tuple[int, ...], int] = {}
        for mono, coeff in poly.items():
            for c in range(len(conf)):
                q = conf[c][col]
                if q and mono[c] < dims[c]:
                    m2 = mono[:c] + (mono[c] + 1,) + mono[c + 1 :]
                    new[m2] = new.get(m2, 0) + coeff * q
        poly = new
    return poly.get(dims, 0)


def triple_intersections(conf) -> dict[tuple[int, int, int], int]:
    """d_abc = J_a J_b J_c on the threefold (nonzero ones)."""
    n = len(conf)
    out = {}
    for a in range(n):
        for b in range(a, n):
            for c in range(b, n):
                extra: dict[int, int] = {}
                for x in (a, b, c):
                    extra[x] = extra.get(x, 0) + 1
                v = _top_coefficient(conf, extra)
                if v:
                    out[(a, b, c)] = v
    return out


def cicy_fibre_lattice(conf, base: int) -> sp.Matrix:
    """Gram matrix of the restricted classes J_a (a != base) on the K3 fibre over P^1_base.

    On X, J_base is the class of a fibre, so J_a . J_b |_fibre = J_base J_a J_b on X."""
    assert sum(conf[base]) == 2, "base factor must be a P^1"
    others = [a for a in range(len(conf)) if a != base]
    gram = sp.zeros(len(others))
    for i, a in enumerate(others):
        for j, b in enumerate(others):
            extra: dict[int, int] = {base: 1}
            for x in (a, b):
                extra[x] = extra.get(x, 0) + 1
            gram[i, j] = _top_coefficient(conf, extra)
    return gram


def lattice_invariants(gram: sp.Matrix) -> dict:
    """Rank, signature, determinant of the nondegenerate quotient, Smith form, parity."""
    # quotient by the kernel: use an integral basis of the row space via Smith/HNF
    rank = gram.rank()
    eig = list(np.linalg.eigvalsh(np.array(gram.tolist(), dtype=float)))
    pos = sum(1 for e in eig if e > 1e-9)
    neg = sum(1 for e in eig if e < -1e-9)
    # nondegenerate quotient: kernel is saturated, take a complementary integral basis
    ker = gram.nullspace()
    if ker:
        kmat = sp.Matrix.hstack(*[v * sp.lcm([x.q for x in v]) for v in ker]).T
        # integral complement: extend kernel basis to a basis of Z^n via Smith decomposition
        from sympy.matrices.normalforms import smith_normal_form  # noqa: F401

        n = gram.shape[0]
        # brute force: pick coordinate vectors making the full set unimodular
        basis = list(kmat.tolist())
        comp = []
        for e in range(n):
            v = [1 if t == e else 0 for t in range(n)]
            trial = sp.Matrix(basis + comp + [v])
            if trial.rank() > len(basis) + len(comp):
                comp.append(v)
        c = sp.Matrix(comp)
        q = c * gram * c.T
    else:
        q = gram
    from sympy.matrices.normalforms import smith_normal_form

    snf = smith_normal_form(q, domain=sp.ZZ)
    invs = sorted(abs(int(snf[i, i])) for i in range(q.shape[0]))
    return {
        "rank": rank,
        "signature": (pos, neg),
        "det": int(q.det()),
        "smith": invs,
        "even": all(int(gram[i, i]) % 2 == 0 for i in range(gram.shape[0])),
    }


def p1_rows(conf) -> list[int]:
    return [a for a, r in enumerate(conf) if sum(r) == 2]


# ---------------------------------------------------------------- toric K3 fibrations
# A toric Calabi–Yau hypersurface built from a reflexive 4-polytope P (its divisors are the
# lattice points of P) is K3-fibred in the toric sense when a hyperplane f = 0 through the
# origin cuts P in a reflexive 3-polytope Q (Avram–Kreuzer–Mandelberg–Skarke).  The generic
# K3 in the family of Q has Picard rank (Batyrev's formula for surfaces)
#     rho = l(Q) - 4 - sum_facets l*(F) + sum_edges l*(e) l*(e^dual),
# and points of P off the hyperplane are components of fibres: the fibre over the point of P^1
# where f > 0 is sum_p f(p) D_p over the rays p with f(p) > 0, so more than one such ray means a
# reducible fibre (its extra components are extra classes in h11 not seen by the generic fibre).


def kernel_basis(rows: list[list[int]]) -> sp.Matrix:
    """Integral basis (columns) of {x in Z^n : rows . x = 0}."""
    from sympy.matrices.normalforms import smith_normal_decomp

    a = sp.Matrix(rows)
    _, _, v = smith_normal_decomp(a, domain=sp.ZZ)
    r = a.rank()
    return v[:, r:]


def newton_points(weights: tuple[int, ...]) -> list[tuple[int, ...]]:
    """Lattice points of the Newton polytope of X_d in P(w), d = sum w, in an integral basis
    of M = {m in Z^5 : w.m = 0} (shifted exponents m = a - 1).  Includes the origin."""
    from itertools import product as iprod

    d = sum(weights)
    k = kernel_basis([list(weights)])
    kinv = (k.T * k).inv() * k.T  # exact left inverse on the image
    pts = []
    for a in iprod(*[range(d // w + 1) for w in weights]):
        if sum(x * w for x, w in zip(a, weights, strict=False)) == d:
            m = sp.Matrix([x - 1 for x in a])
            c = kinv * m
            assert all(x.is_integer for x in c) and k * c == m
            pts.append(tuple(int(x) for x in c))
    return pts


def dual_points_w1(weights: tuple[int, ...], box: int = 8) -> list[tuple[int, ...]]:
    """Lattice points of the polar polytope (rays side) for weights with w1 = 1, in the basis
    x = (x2, .., x5) of N = Z^5 / Z w (representative with x1 = 0)."""
    from itertools import product as iprod

    assert weights[0] == 1
    d = sum(weights)
    mons = [
        [x - 1 for x in a]
        for a in iprod(*[range(d // w + 1) for w in weights])
        if sum(x * w for x, w in zip(a, weights, strict=False)) == d
    ]
    out = []
    for x in iprod(range(-box, box + 1), repeat=4):
        y = (0,) + x
        if all(sum(m[i] * y[i] for i in range(5)) >= -1 for m in mons):
            out.append(tuple(x))
    return out


def _facets(points: list[tuple[int, ...]]) -> list[tuple[tuple[int, ...], frozenset]]:
    """Facets of conv(points) of a reflexive polytope: (integer normal u with u.p >= -1, set of
    point indices on the facet).  Raises if a facet is not at lattice distance 1."""
    from scipy.spatial import ConvexHull

    arr = np.array(points, dtype=float)
    hull = ConvexHull(arr)
    seen = {}
    for eq in hull.equations:
        normal, off = eq[:-1], eq[-1]
        if abs(off) < 1e-9:
            raise ValueError("origin on the boundary: not reflexive")
        # facet: normal.x + off = 0, interior: < 0 ; reflexive => u = normal / off integral
        u = tuple(int(round(x)) for x in normal / off)
        if not np.allclose(np.array(u, dtype=float), normal / off, atol=1e-7):
            raise ValueError("not reflexive (non-integral facet)")
        if u in seen:
            continue
        on = frozenset(
            i for i, p in enumerate(points) if sum(a * b for a, b in zip(u, p, strict=False)) == -1
        )
        assert all(sum(a * b for a, b in zip(u, p, strict=False)) >= -1 for p in points)
        seen[u] = on
    return list(seen.items())


def k3_picard_rank(points3: list[tuple[int, int, int]]) -> int:
    """Batyrev's Picard rank of the generic K3 in the family given by a reflexive 3-polytope
    (the K3's toric divisors = its lattice points)."""
    facets = _facets(points3)
    nonzero = [i for i, p in enumerate(points3) if any(p)]
    count_f = {i: sum(1 for _, on in facets if i in on) for i in nonzero}
    rho = len(points3) - 4
    rho -= sum(1 for i in nonzero if count_f[i] == 1)  # interior to a facet
    for (u1, on1), (u2, on2) in combinations(facets, 2):
        common = on1 & on2
        if len(common) < 2:
            continue
        sub = np.array([points3[i] for i in common], dtype=float)
        if np.linalg.matrix_rank(sub[1:] - sub[0]) != 1:
            continue  # not an edge
        interior = sum(1 for i in common if count_f[i] == 2)
        dual_len = gcd(*[abs(a - b) for a, b in zip(u1, u2, strict=False)]) - 1
        rho += interior * dual_len
    return rho


def toric_k3_fibrations(points4: list[tuple[int, int, int, int]]) -> list[dict]:
    """Hyperplanes through 0 cutting the reflexive 4-polytope in a reflexive 3-polytope."""
    pts = [p for p in points4 if any(p)]
    forms = set()
    for tri in combinations(pts, 3):
        s = sp.Matrix(tri)
        if s.rank() < 3:
            continue
        n = s.nullspace()[0]
        n = n * sp.lcm([x.q for x in n])
        g = sp.gcd(list(n))
        f = tuple(int(x / g) for x in n)
        if next(x for x in f if x) < 0:
            f = tuple(-x for x in f)
        forms.add(f)
    out = []
    for f in sorted(forms):
        val = {p: sum(a * b for a, b in zip(f, p, strict=False)) for p in points4}
        sl = [p for p in points4 if val[p] == 0]
        if sp.Matrix([list(p) for p in sl if any(p)]).rank() < 3:
            continue
        k = kernel_basis([list(f)])
        kinv = (k.T * k).inv() * k.T
        q = [tuple(int(x) for x in kinv * sp.Matrix(p)) for p in sl]
        try:
            rho = k3_picard_rank(q)
        except Exception:  # noqa: BLE001  (origin not interior, or not reflexive)
            continue
        # origin must be interior: every facet at distance 1 already implies it
        off = sorted(val[p] for p in points4 if val[p] != 0)
        out.append({"form": f, "slice_points": len(sl), "rho": rho, "off_values": off})
    return out


def k3_toric_gram(points3: list[tuple[int, int, int]]) -> sp.Matrix:
    """Intersection matrix, on the anticanonical K3, of the toric divisors D_p of a reflexive
    3-polytope (all nonzero lattice points not interior to a facet), using a fine star
    triangulation (Delaunay on each facet).  D_a.D_b|K3 = -K.C_ab for a 2-cone (a, b),
    0 if (a, b) is not a cone; D_a^2 from the linear relations sum <m, v> D = 0."""
    from scipy.spatial import Delaunay

    facets = _facets(points3)
    nonzero = [i for i, p in enumerate(points3) if any(p)]
    count_f = {i: sum(1 for _, on in facets if i in on) for i in nonzero}
    rays = [i for i in nonzero if count_f[i] >= 2]
    v = {i: sp.Matrix(points3[i]) for i in rays}
    cones: set[frozenset] = set()
    for _u, on in facets:
        idx = [i for i in on if i in v]
        arr = np.array([points3[i] for i in idx], dtype=float)
        # 2D coordinates in the facet plane
        base = arr[0]
        span = arr[1:] - base
        _, _, vt = np.linalg.svd(span)
        coords = (arr - base) @ vt[:2].T
        tri = Delaunay(coords)
        for s in tri.simplices:
            cones.add(frozenset(idx[t] for t in s))
    walls: dict[frozenset, list[int]] = {}
    for c in cones:
        for a, b in combinations(sorted(c), 2):
            walls.setdefault(frozenset((a, b)), []).append(next(iter(c - {a, b})))
    n = len(rays)
    pos = {r: k for k, r in enumerate(rays)}
    gram = sp.zeros(n)

    def mult(*ids):
        return abs(sp.Matrix.hstack(*[v[i] for i in ids]).det())

    for wall, (c, d) in walls.items():
        a, b = sorted(wall)
        m2 = sp.gcd(list(v[a].cross(v[b])))  # index of the 2-cone (a, b)
        xc = m2 / mult(a, b, c)
        xd = m2 / mult(a, b, d)
        # solve xa v_a + xb v_b = -(xc v_c + xd v_d)
        rhs = -(xc * v[c] + xd * v[d])
        sol = sp.Matrix.hstack(v[a], v[b]).solve_least_squares(rhs)
        assert sp.Matrix.hstack(v[a], v[b]) * sol == rhs
        gram[pos[a], pos[b]] = gram[pos[b], pos[a]] = xa_xb_sum = xc + xd + sol[0] + sol[1]
        del xa_xb_sum
    for a in rays:
        # choose m with <m, v_a> != 0: coordinate direction
        j = next(t for t in range(3) if v[a][t] != 0)
        s = 0
        for k in rays:
            if k != a:
                s += v[k][j] * gram[pos[k], pos[a]]
        gram[pos[a], pos[a]] = -s / v[a][j]
    return gram


def saturated_quotient_gram(gram: sp.Matrix) -> sp.Matrix:
    """Gram matrix of Z^n / (kernel), i.e. of the lattice spanned by the generators."""
    from sympy.matrices.normalforms import smith_normal_decomp

    ker = kernel_basis(gram.tolist())
    n = gram.shape[0]
    if ker.shape[1] == 0:
        return gram
    _, u, _ = smith_normal_decomp(ker, domain=sp.ZZ)
    c = u.inv()[:, ker.shape[1] :]
    assert all(x.is_integer for x in c)
    q = c.T * gram * c
    assert q.shape == (n - ker.shape[1],) * 2
    return q
