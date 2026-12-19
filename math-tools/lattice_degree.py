"""Arakelov (Bost) degree of the lattices of the 4D-strings line, and the `star` inequality on them.

Part 3 of the one-definition notes (``notes/math/one-definition-part3.md`` §4). A positive definite
lattice (L, G), with G its integer or rational Gram matrix, is a *Euclidean lattice*: a hermitian
vector bundle over Spec Z. Its Arakelov degree and slope are

    deg(L) = -1/2 log det G,        mu(L) = deg(L) / rank L,

(J.-B. Bost, *Périodes et isogénies...*, Sém. Bourbaki 795 (1996); É. Gaudron, *Pentes des fibrés
vectoriels adéliques*, Rend. Sem. Mat. Univ. Padova 119 (2008)). Everything here is exact: degrees
are returned as the rational number det G (deg = -log(det G)/2), and inequalities between logs of
integers are checked as divisibility or as inequalities between integers.

The `star` axiom of the Alpöge model (``w988133``, part 2 §1.2) read with the true rank
functionals J = rank over Q and Delta_l = rank over F_l of an integer square matrix v is

    sum_l log l * (rank_Q v - rank_{F_l} v)  <=  log |det v|  <=  max_w [sum w log|v| - sum w log w]

(left: product formula; right: Gibbs bound for the permanent). In multiplicative form the left
inequality is the exact statement ``prod_l l^{corank_l(v)}`` divides ``det v``. Its *slack*
``det v / prod_l l^{corank_l}`` is 1 exactly when every invariant factor of v is squarefree; for a
1 x 1 matrix (d) the product is rad(d), the abc radical.

Usage::

    python math-tools/lattice_degree.py            # the table of the note (needs src/ on the path)
    python math-tools/lattice_degree.py --twists   # part 4 §3: twisted sectors of Z3 ... Z12-II
    python math-tools/lattice_degree.py --hn       # part 4 §4: HN polygons of the rigid I's
"""

from __future__ import annotations

import math
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

# ------------------------------------------------------------------ exact degree data


def as_matrix(g) -> sp.Matrix:
    """A sympy Matrix with exact (integer or rational) entries."""
    return sp.Matrix([[sp.Rational(str(x)) if isinstance(x, float) else sp.Rational(x)
                       for x in row] for row in (g.tolist() if hasattr(g, "tolist") else g)])


def determinant(g) -> sp.Rational:
    """det G (exact). The degree is -log(det G)/2."""
    return sp.Rational(as_matrix(g).det())


def degree(g) -> sp.Expr:
    """Arakelov degree -1/2 log det G as an exact sympy expression."""
    return -sp.log(determinant(g)) / 2


def slope(g) -> sp.Expr:
    m = as_matrix(g)
    return degree(m) / m.shape[0]


def invariant_factors(g) -> list[int]:
    """Smith invariants of an integer matrix (|d_1| | |d_2| | ...), zeros included."""
    m = as_matrix(g)
    s = smith_normal_form(m, domain=sp.ZZ)
    return [abs(int(s[i, i])) for i in range(min(s.shape))]


def discriminant_group(g) -> list[int]:
    """The nontrivial invariant factors of an integral nondegenerate Gram: L*/L = ⊕ Z/d_i."""
    return [d for d in invariant_factors(g) if d != 1]


def rank_mod(g, ell: int) -> int:
    """Rank of an integer matrix over F_ell (Gaussian elimination mod ell)."""
    m = [[int(x) % ell for x in row] for row in as_matrix(g).tolist()]
    rows, cols, r = len(m), len(m[0]), 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if m[i][c]), None)
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        inv = pow(m[r][c], -1, ell)
        m[r] = [(x * inv) % ell for x in m[r]]
        for i in range(rows):
            if i != r and m[i][c]:
                f = m[i][c]
                m[i] = [(a - f * b) % ell for a, b in zip(m[i], m[r], strict=True)]
        r += 1
        if r == rows:
            break
    return r


def star_data(g) -> dict:
    """The `star` inequality for the true rank functionals on an integer matrix of full rank.

    Returns det, the coranks mod each prime l | det, the product P = prod l^corank_l (the left
    side, exponentiated), and slack = det / P (an integer: the left inequality holds exactly when
    it is one). ``tight`` means slack == 1."""
    m = as_matrix(g)
    n = m.shape[0]
    d = abs(int(m.det()))
    assert d != 0, "star_data needs a nonsingular integer matrix"
    cor = {int(ell): n - rank_mod(m, int(ell)) for ell in sp.primefactors(d)}
    p = math.prod(ell ** c for ell, c in cor.items())
    assert d % p == 0
    return {"det": d, "corank": cor, "P": p, "slack": d // p, "tight": d == p,
            "log_sum": sum(c * sp.log(ell) for ell, c in cor.items())}


def gibbs_bound(v, iters: int = 5000, tol: float = 1e-13) -> float:
    """max over doubly stochastic w supported on v != 0 of sum w log|v| - sum w log w.

    By Lagrange duality the maximiser is the Sinkhorn scaling w = diag(x)|v|diag(y) and the value
    is -sum log x - sum log y. It bounds log perm|v| >= log|det v| (Gibbs variational principle plus
    subadditivity of entropy). Numerical (float64, Sinkhorn); returns inf if |v| has no
    doubly stochastic pattern (then perm|v| = 0 too)."""
    a = np.abs(np.array([[float(x) for x in row] for row in as_matrix(v).tolist()]))
    n = a.shape[0]
    x, y = np.ones(n), np.ones(n)
    for _ in range(iters):
        x = 1.0 / (a @ y)
        y = 1.0 / (a.T @ x)
        w = x[:, None] * a * y[None, :]
        if np.max(np.abs(w.sum(axis=1) - 1)) < tol:
            break
    return float(-np.log(x).sum() - np.log(y).sum())


def hadamard_bound(v) -> float:
    """sum_i log ||row_i||_2 >= log |det v| (Hadamard)."""
    a = np.array([[float(x) for x in row] for row in as_matrix(v).tolist()])
    return float(np.log(np.linalg.norm(a, axis=1)).sum())


# ------------------------------------------------------------------ minima and Minkowski


def unit_ball_volume_log(n: int) -> float:
    return n / 2 * math.log(math.pi) - math.lgamma(n / 2 + 1)


def minkowski_window(g, minima_sq: list[int | Fraction]) -> tuple[float, float, float]:
    """(lower, sum log lambda_i, upper) of Minkowski's second theorem in Arakelov form:

        log(2^n / n!) - log V_n - deg  <=  sum log lambda_i  <=  n log 2 - log V_n - deg."""
    m = as_matrix(g)
    n = m.shape[0]
    deg = float(degree(m))
    s = sum(math.log(float(q)) / 2 for q in minima_sq)
    lv = unit_ball_volume_log(n)
    return (n * math.log(2) - math.lgamma(n + 1) - lv - deg, s, n * math.log(2) - lv - deg)


class _Echelon:
    """Exact incremental row echelon form over Q: add(v) is True iff v is independent."""

    def __init__(self) -> None:
        self.rows: list[tuple[int, list[Fraction]]] = []

    def add(self, v) -> bool:
        w = [Fraction(x) for x in v]
        for piv, r in self.rows:
            if w[piv]:
                f = w[piv]
                w = [a - f * b for a, b in zip(w, r, strict=True)]
        piv = next((i for i, x in enumerate(w) if x), None)
        if piv is None:
            return False
        w = [x / w[piv] for x in w]
        self.rows = [(p, [a - r[piv] * b for a, b in zip(r, w, strict=True)]) for p, r in self.rows]
        self.rows.append((piv, w))
        return True


def minima_from_vectors(n: int, vectors_by_norm: dict) -> list:
    """Successive minima (as squared norms) from a complete list of short vectors grouped by
    norm (all vectors of each norm up to the largest key): greedy independent selection, exact.
    Returns fewer than n values if the list does not reach lambda_n."""
    ech, out = _Echelon(), []
    for q in sorted(vectors_by_norm):
        for v in vectors_by_norm[q]:
            if len(out) == n:
                return out
            if ech.add(v):
                out.append(q)
    return out


def short_vectors_by_norm(g, bound: int) -> dict:
    """{norm: [vectors]} for all nonzero vectors of norm <= bound (exact norms, LLL first)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
    from strings4d.leech import lll_gram, short_vectors
    m = as_matrix(g)
    gq = [[Fraction(int(x.p), int(x.q)) for x in row] for row in m.tolist()]
    t, _ = lll_gram(gq)
    tm = sp.Matrix(t)
    gr = tm * m * tm.T
    zs = short_vectors([[Fraction(int(x.p), int(x.q)) for x in row] for row in gr.tolist()],
                       float(bound))
    out: dict = {}
    for z in zs:
        if not any(z):
            continue
        zz = sp.Matrix([z])
        q = (zz * gr * zz.T)[0, 0]
        if q <= bound:
            out.setdefault(q, []).append(list(zz * tm))
    return out


def min_norm_off_span(g, span_vectors, bound: int, kmax: int = 3) -> int | None:
    """Exact min norm of a lattice vector outside the rational span of `span_vectors` (lattice
    coordinates), when that span has corank 1. Writes v = k e + y with y in S = lattice ∩ span and
    solves a shifted enumeration (closest-vector problem) in S for k = 1..kmax. None if no such
    vector has norm <= bound. lambda_n^2 equals this value when the span vectors give the first
    n - 1 minima."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
    from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
    m = as_matrix(g)
    n = m.shape[0]
    r = sp.Matrix(span_vectors)
    ns = (r * m).nullspace()
    assert len(ns) == 1, "span must have corank 1"
    f = ns[0]
    t = [sp.Rational((sp.eye(n).row(i) * m * f)[0, 0]) for i in range(n)]
    den = sp.ilcm(*[x.q for x in t])
    ti = [int(x * den) for x in t]                       # t(v) = v · ti / den, integer row
    gcd = math.gcd(*ti)
    ti = [x // gcd for x in ti]
    # basis of S = ker(ti) and a vector e with ti(e) = 1
    h, u, rk = _int_row_reduce(np.array([[x] for x in ti], dtype=object))
    umat = sp.Matrix(u)
    e = umat.row(0)
    assert (e * sp.Matrix(ti))[0, 0] in (1, -1)
    bs = umat[1:, :]
    gs = bs * m * bs.T
    t_l, _ = lll_gram([[Fraction(int(x.p), int(x.q)) for x in row] for row in gs.tolist()])
    tl = sp.Matrix(t_l)
    bs, gs = tl * bs, tl * gs * tl.T
    gsi = gs.inv()
    best = None
    for k in range(1, kmax + 1):
        ek = k * e
        a = (ek * m * bs.T) * gsi                        # coordinates of the S-span part of ek
        par = (a * gs * a.T)[0, 0]
        perp = (ek * m * ek.T)[0, 0] - par
        if perp > bound:
            break
        # float Fincke-Pohst with margin (+1e-6), then exact norms: candidates are re-checked
        cand = short_vectors([[float(x) for x in row] for row in gs.tolist()],
                             float(bound - perp) + 1e-6, center=[-float(x) for x in a])
        for z in cand:
            v = ek + sp.Matrix([z]) * bs
            q = (v * m * v.T)[0, 0]
            if q <= bound and (best is None or q < best):
                best = q
    return None if best is None else int(best)


def lll_diagonal(g) -> list:
    """Diagonal of the LLL-reduced Gram (exact): norms of an LLL basis."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
    from strings4d.leech import lll_gram
    m = as_matrix(g)
    t, _ = lll_gram([[Fraction(int(x.p), int(x.q)) for x in row] for row in m.tolist()])
    tm = sp.Matrix(t)
    gr = tm * m * tm.T
    return [gr[i, i] for i in range(m.shape[0])]


# ------------------------------------------------- gluing = equality in the slope inequality


def glue_equality(det_i, det_n, index: int, det_total: int = 1) -> bool:
    """deg(I ⊕ N) + log[Γ : I ⊕ N] = deg Γ, exactly: det I · det N = index^2 · det Γ.

    This is the equality case of the slope inequality for the inclusion I ⊕ N -> Γ (h(φ) = 0,
    local terms = log of the index), i.e. Nikulin's gluing written in Arakelov language."""
    return abs(int(det_i) * int(det_n)) == index ** 2 * abs(int(det_total))


def lefschetz(theta: sp.Matrix, k: int = 1) -> int:
    """det'(1 - theta^k): the product of the nonzero eigenvalues of 1 - theta^k (theta of finite
    order, so the eigenvalue 0 is semisimple and det' is the lowest nonzero coefficient of the
    characteristic polynomial, up to sign). For a twist of a torus lattice it is the number of
    fixed points (fixed tori) of theta^k (Lefschetz)."""
    a = sp.eye(theta.shape[0]) - theta ** k
    coeffs = sp.Poly(a.charpoly(sp.Symbol("t")).as_expr(), sp.Symbol("t")).all_coeffs()[::-1]
    return abs(int(next(c for c in coeffs if c != 0)))


def nsv_degeneracy(lef: int, disc_order: int) -> Fraction:
    """Narain-Sarmadi-Vafa twisted-sector degeneracy squared, det'(1 - theta^k) / |I_k*/I_k|
    (Nucl. Phys. B288 (1987) 551). In Arakelov form: log of it = log det'(1 - theta^k)
    + 2 deg(I_k), the slack of the slope inequality for 1 - theta^k (part 3, §4.3)."""
    return Fraction(lef, disc_order)


# ------------------------------------------------- twisted sectors of a general twist (part 4)


def cartan_gram(kind: str, n: int) -> sp.Matrix:
    """Gram matrix of the simple roots (integral normalisation) of a root system.

    Simply laced: norm 2. B_n: long norm 2, short norm 1 (lattice Z^n). G2: short norm 2, long
    norm 6 (lattice A2). F4: long norm 2, short norm 1 (lattice D4*, not integral: scale by 2).
    """
    g = sp.zeros(n, n)
    if kind == "A":
        for i in range(n):
            g[i, i] = 2
            if i + 1 < n:
                g[i, i + 1] = g[i + 1, i] = -1
    elif kind == "D":
        g = cartan_gram("A", n)
        g[n - 2, n - 1] = g[n - 1, n - 2] = 0
        g[n - 3, n - 1] = g[n - 1, n - 3] = -1
    elif kind == "E":
        g = cartan_gram("A", n - 1).row_insert(n - 1, sp.zeros(1, n - 1))
        g = g.col_insert(n - 1, sp.zeros(n, 1))
        g[n - 1, n - 1] = 2
        g[2, n - 1] = g[n - 1, 2] = -1                 # branch node at the third node
    elif kind == "B":
        g = cartan_gram("A", n)
        g[n - 1, n - 1] = 1                            # e_{n-1}-e_n, ..., e_n: Z^n
    elif kind == "G":
        g = sp.Matrix([[2, -3], [-3, 6]])
    elif kind == "F":
        g = sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 1, sp.Rational(-1, 2)],
                       [0, 0, sp.Rational(-1, 2), 1]])
    else:
        raise ValueError(kind)
    return g


def coxeter(g: sp.Matrix) -> sp.Matrix:
    """A Coxeter element s_1 ... s_n in simple-root coordinates, row convention (rows = images of
    the simple roots, x -> x θ), for the root system with simple-root Gram g."""
    n = g.shape[0]
    t = sp.eye(n)
    for i in range(n):
        s = sp.eye(n)
        for j in range(n):
            s[j, i] -= 2 * g[j, i] / g[i, i]
        t = t * s
    assert t * g * t.T == g
    return t


def block_twist(*blocks) -> tuple[sp.Matrix, sp.Matrix]:
    """(Gram, θ) of an orthogonal sum of (Gram_i, θ_i) blocks (row convention)."""
    return sp.diag(*[b[0] for b in blocks]), sp.diag(*[b[1] for b in blocks])


def coinvariant(g: sp.Matrix, theta: sp.Matrix, k: int = 1) -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows, Gram) of N_k = N ∩ (invariant subspace of θ^k)^⊥, the coinvariant lattice."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
    from strings4d.leech import _int_row_reduce
    n = g.shape[0]
    a = sp.eye(n) - theta ** k
    inv = a.T.nullspace()                     # x (1 - θ^k) = 0: invariant vectors (as rows)
    if not inv:
        return sp.eye(n), g
    c = sp.Matrix.hstack(*inv).T * g          # x ⟂ invariants  <=>  c x^T = 0
    den = sp.ilcm(*[sp.Rational(x).q for x in c])
    ci = (c * den).applyfunc(int)
    _, u, r = _int_row_reduce(np.array(ci.T.tolist(), dtype=object))
    b = sp.Matrix(u)[r:, :]
    return b, b * g * b.T


def twisted_sector_data(g: sp.Matrix, theta: sp.Matrix, k: int) -> dict:
    """The twisted-sector test of part 3 §4.3 for θ^k on a lattice (N, g), from (N, θ) alone.

    N_k = coinvariant lattice, det'(1 - θ^k) = |det(1 - θ^k) on N_k| (Lefschetz number),
    disc = |N_k*/N_k|. `trivial_on_disc` says whether (1 - θ^k) maps N_k* into N_k (θ^k acts
    trivially on N_k*/N_k); then the index [N_k : (1 - θ^k) N_k*] = det'/disc is the slack of the
    slope inequality for 1 - θ^k (= NSV degeneracy squared in the asymmetric orbifold)."""
    b, gk = coinvariant(g, theta, k)
    r = gk.shape[0]
    t = (b * theta ** k) * g * b.T * gk.inv()  # θ^k on N_k in N_k coordinates (row convention)
    assert all(x.is_integer for x in t)
    a = sp.eye(r) - t
    lef = abs(int(a.det()))
    disc = abs(int(gk.det()))
    phi = gk.inv() * a                         # row i: (1 - θ^k) e_i* in N_k coordinates
    integral = all(x.is_integer for x in phi)
    out = {"k": k, "rank": r, "lefschetz": lef, "disc": disc, "disc_group": discriminant_group(gk),
           "ratio": Fraction(lef, disc), "trivial_on_disc": integral}
    out["square"] = lef % disc == 0 and math.isqrt(lef // disc) ** 2 * disc == lef
    if integral:
        st = star_data(phi)
        out.update(smith=[d for d in invariant_factors(phi) if d != 1] or [1],
                   star_slack=st["slack"])
    return out


def _a2_rot6() -> sp.Matrix:
    """Order-6 rotation of the A2 lattice (the Coxeter element of G2 acting on its short-root
    lattice A2): α1 -> α1 + α2, α2 -> -α1 (rows = images)."""
    return sp.Matrix([[1, 1], [-1, 0]])


def standard_twists() -> dict:
    """(Gram, θ) of the supersymmetric Z_N twists on T^6 in their standard Lie-lattice realisations
    (Coxeter elements; J. Erler, A. Klemm, Commun. Math. Phys. 153 (1993) 579, hep-th/9207111;
    D. Bailin, A. Love, Phys. Rept. 315 (1999) 285). F4 is scaled by 2 to be integral."""
    a2 = cartan_gram("A", 2)
    a1 = cartan_gram("A", 1)
    cox = lambda kind, n, scale=1: (scale * cartan_gram(kind, n), coxeter(cartan_gram(kind, n)))  # noqa: E731
    minus = lambda gr: (gr, -sp.eye(gr.shape[0]))  # noqa: E731
    r6 = (a2, _a2_rot6())
    r3 = (a2, _a2_rot6() ** 2)
    _src()
    from strings4d.leech_plane import right_lattice
    gn, th = right_lattice()
    return {
        "Z3 (A2^3)": block_twist(cox("A", 2), cox("A", 2), cox("A", 2)),
        "Z4 (A3^2)": block_twist(cox("A", 3), cox("A", 3)),
        "Z4 (B2^2 x A1^2)": block_twist(cox("B", 2), cox("B", 2), minus(a1), minus(a1)),
        "Z6-I (G2^2 x A2)": block_twist(r6, r6, r3),
        "Z6-II (A2 x D4, repo)": (gn, th),
        "Z6-II (G2 x A2 x A1^2)": block_twist(r6, r3, minus(a1), minus(a1)),
        "Z7 (A6)": cox("A", 6),
        "Z8-I (B4 x B2)": block_twist(cox("B", 4), cox("B", 2)),
        "Z8-II (B4 x A1^2)": block_twist(cox("B", 4), minus(a1), minus(a1)),
        "Z12-I (E6)": cox("E", 6),
        "Z12-II (F4(2) x A1^2)": block_twist(cox("F", 4, 2), minus(a1), minus(a1)),
    }


def twist_order(theta: sp.Matrix) -> int:
    n = theta.shape[0]
    t, k = theta, 1
    while t != sp.eye(n):
        t, k = t * theta, k + 1
    return k


def twisted_sector_table() -> list[dict]:
    rows = []
    for name, (g, th) in standard_twists().items():
        order = twist_order(th)
        for k in range(1, order // 2 + 1):
            d = twisted_sector_data(g, th, k)
            d["twist"], d["order"] = name, order
            rows.append(d)
    return rows


# ------------------------------------------------- the square theorem (part 5)


def commutator_form_data(g: sp.Matrix, theta: sp.Matrix, k: int) -> dict | None:
    """Part 5 §3: the alternating form behind the square slack.

    On N_k (coinvariant lattice of θ^k, row coordinates, Gram gk, a = 1 - θ^k) put
    B(x, y) = <x, (1 - θ^k)^{-1} y> = x · gk · a^{-T} · y^T. If (1 - θ^k) N_k* ⊆ N_k, B is well
    defined on M = N_k / (1 - θ^k) N_k* with values in Q/Z, B + B^T = gk exactly (so
    B(x, x) = <x, x>/2) and |det B| = 1/|M| (so B is nondegenerate).
    Returns None if θ^k is not trivial on N_k*/N_k."""
    b, gk = coinvariant(g, theta, k)
    r = gk.shape[0]
    t = (b * theta ** k) * g * b.T * gk.inv()
    a = sp.eye(r) - t
    phi = gk.inv() * a                          # rows: generators of (1 - θ^k) N_k*
    if not all(x.is_integer for x in phi):
        return None
    bm = gk * a.inv().T
    order = abs(int(phi.det()))
    inv = [d for d in invariant_factors(phi) if d != 1]
    return {
        "k": k, "rank": r, "m_order": order,
        "invariants": inv,
        "sym_part_is_gram": (bm + bm.T - gk) == sp.zeros(r, r),
        "even": all(gk[i, i] % 2 == 0 for i in range(r)),
        "alternating": all(sp.Rational(bm[i, i]).q == 1 for i in range(r))
        and all(sp.Rational(bm[i, j] + bm[j, i]).q == 1 for i in range(r) for j in range(r)),
        "well_defined": all(x.is_integer for x in phi * bm)
        and all(x.is_integer for x in bm * phi.T),
        "nondegenerate": abs(bm.det()) * order == 1,
        "paired": all(inv.count(d) % 2 == 0 for d in set(inv)),
        "square": math.isqrt(order) ** 2 == order,
    }


def coxeter_family() -> dict:
    """(Gram, Coxeter element) of the irreducible even root lattices A1..A8, D4..D8, E6, E7, E8."""
    out = {f"A{n}": ("A", n) for n in range(1, 9)}
    out.update({f"D{n}": ("D", n) for n in range(4, 9)})
    out.update({f"E{n}": ("E", n) for n in (6, 7, 8)})
    return {name: (cartan_gram(*kn), coxeter(cartan_gram(*kn))) for name, kn in out.items()}


def square_theorem_table() -> list[dict]:
    """Every sector k = 1..order-1 of the standard Z_N twists and of the Coxeter elements of the
    even root lattices where θ^k acts trivially on the discriminant group."""
    rows = []
    families = {**standard_twists(), **{f"Coxeter {n}": v for n, v in coxeter_family().items()}}
    for name, (g, th) in families.items():
        order = twist_order(th)
        for k in range(1, order):
            d = commutator_form_data(g, th, k)
            if d is not None:
                d["twist"], d["order"] = name, order
                rows.append(d)
    return rows


# ------------------------------------------------- Harder-Narasimhan polygon (part 4)


def even_min_det(r: int) -> int:
    """Smallest determinant of a positive definite even lattice of rank r: A1, A2, A3, D4, D5, E6,
    E7, E8 for r = 1..8 (2, 3, 4, 4, 4, 3, 2, 1) and E8 + those above (Conway-Sloane, SPLAG
    ch. 15-16;
    the values for r <= 8 are those of the root lattices with smallest determinant). Used only as
    an upper bound on degrees of sublattices: deg F <= -1/2 log even_min_det(rank F)."""
    if r == 0:
        return 1
    return [1, 2, 3, 4, 4, 4, 3, 2][r % 8]


def concave_hull(points: list[tuple[int, float]]) -> list[tuple[int, float]]:
    """Upper concave envelope of points (rank, degree), from (0, 0) to the last rank."""
    pts = sorted(set(points))
    hull: list[tuple[int, float]] = []
    for p in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (y2 - y1) * (p[0] - x1) <= (p[1] - y1) * (x2 - x1) + 1e-12:
                hull.pop()
            else:
                break
        hull.append(p)
    return hull


def saturation_gram(g: sp.Matrix, rows: sp.Matrix) -> sp.Matrix:
    """Gram of the saturation (Q-span ∩ L) of the sublattice spanned by `rows` (L coordinates)."""
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
    from strings4d.leech import _int_row_reduce
    n = g.shape[0]
    perp = rows.nullspace()                   # x with rows x = 0  (column vectors)
    if not perp:
        return g
    c = sp.Matrix.hstack(*perp).T             # y in span(rows) iff c y^T = 0
    den = sp.ilcm(*[sp.Rational(x).q for x in c])
    ci = (c * den).applyfunc(int)
    _, u, r = _int_row_reduce(np.array(ci.T.tolist(), dtype=object))
    b = sp.Matrix(u)[r:, :]
    assert b.shape[0] == rows.rank() and b.shape[1] == n
    return b * g * b.T


def hn_polygon(g: sp.Matrix, components: list[sp.Matrix]) -> dict:
    """Candidate HN polygon of an even lattice from saturations of sums of the given sublattices
    (e.g. the irreducible root components), plus a certificate.

    Points: (rank, -1/2 log det) of every saturated sum of components, and of L. The envelope is a
    lower bound for the HN polygon. Certificate: if every rank r has -1/2 log even_min_det(r) below
    the envelope, it IS the HN polygon (every sublattice of an even lattice is even). Ranks where
    the
    certificate fails are returned in `uncertified`; for corank 1, the exact maximal degree
    deg L - 1/2 log lambda_1(L*)^2 can be supplied as `corank1` to settle that rank."""
    n = g.shape[0]
    pts = {(0, 0.0), (n, -math.log(float(abs(g.det()))) / 2)}
    dets = {0: 1, n: abs(int(g.det()))}
    for size in range(1, len(components) + 1):
        for sub in __import__("itertools").combinations(components, size):
            rows = sp.Matrix.vstack(*sub)
            gs = saturation_gram(g, rows)
            r, d = gs.shape[0], abs(gs.det())
            pts.add((r, -math.log(float(d)) / 2))
            if r not in dets or d < dets[r]:
                dets[r] = d
    hull = concave_hull(list(pts))

    def env(x: float) -> float:
        for (x1, y1), (x2, y2) in zip(hull, hull[1:], strict=False):
            if x1 <= x <= x2:
                return y1 + (y2 - y1) * (x - x1) / (x2 - x1)
        return hull[-1][1]

    unc = [r for r in range(1, n) if -math.log(even_min_det(r)) / 2 > env(r) + 1e-12]
    return {"hull": hull, "points": sorted(pts), "dets": dict(sorted(dets.items())),
            "uncertified": unc, "envelope": env}


# ------------------------------------------------- small-determinant certificate (part 5 §4)

# Every even lattice F with small det d and rank r is forced, by gluing its discriminant form to
# A1, E7, A2 or E6 into an even unimodular lattice of rank 8, 16 or 24 (E8; E8^2, D16+; Niemeier),
# to contain one of these root systems (part 5 §4.2). Each entry: list of alternatives, each a
# list of irreducible root systems that F's roots must contain. Literature: even unimodular
# lattices (Serre, A Course in Arithmetic, ch. V; Conway-Sloane SPLAG ch. 16-18), gluing of
# discriminant forms (V. V. Nikulin, Math. USSR Izv. 14 (1980) 103).
_NIEMEIER_E_HOSTS = {          # Niemeier root systems with an E-component, and what is left
    "E7": [["E8", "E8"], ["D16"], ["A17"], ["D10", "E7"]],           # complement of E7
    "E6": [["E8", "E8"], ["D16"], ["D10", "E7"], ["A17"], ["E6", "E6", "E6"], ["A11", "D7"]],
}
_FORCED = {
    (1, 8): [["E8"]], (1, 16): [["E8", "E8"], ["D16"]],
    (2, 7): [["E7"]], (2, 9): [["E8", "A1"]], (2, 15): [["E8", "E7"], ["D14"]],
    (2, 17): _NIEMEIER_E_HOSTS["E7"],
    (3, 2): [["A2"]], (3, 6): [["E6"]], (3, 10): [["E8", "A2"]], (3, 14): [["E8", "E6"], ["D13"]],
    (3, 18): _NIEMEIER_E_HOSTS["E6"],
}


def _allowed_signatures(d: int) -> set[int] | None:
    """Signature mod 8 of an even lattice with det d (Milgram), for d = 1, 2, 3; None = unknown."""
    return {1: {0}, 2: {1, 7}, 3: {2, 6}}.get(d)


def _fits(sub: str, host: str) -> bool:
    """Necessary condition for the irreducible root system `sub` to embed in `host`."""
    ks, ns = sub[0], int(sub[1:])
    kh, nh = host[0], int(host[1:])
    if ns > nh:
        return False
    if ks == "E":
        return kh == "E"                       # E_n is not a subsystem of A_m or D_m
    if ks == "D" and kh == "A":
        return ns <= 3                         # D3 = A3; D_n (n >= 4) is not in A_m
    return True


def can_embed(subs: list[str], hosts: list[str]) -> bool:
    """Conservative test: can the root systems `subs` sit in the components `hosts`, each in one
    component, with total rank per component at most its rank? False = certainly impossible."""
    if not subs:
        return True
    first, rest = subs[0], subs[1:]
    for i, h in enumerate(hosts):
        if _fits(first, h):
            room = int(h[1:]) - int(first[1:])  # leftover rank, typed "E" (fits anything): safe
            new = hosts[:i] + hosts[i + 1:] + ([f"E{room}"] if room > 0 else [])
            if can_embed(rest, new):
                return True
    return False


def small_det_certificate(dynkin: list[str], r: int, threshold: float) -> list[int]:
    """Determinants d < threshold of a rank-r even sublattice of a lattice with root system
    `dynkin` that the hand argument of part 5 §4 does NOT exclude ([] = rank r settled)."""
    left = []
    for d in range(1, math.ceil(threshold)):
        if r % 2 == 1 and d % 2 == 1:
            continue                           # odd rank => even det
        sig = _allowed_signatures(d)
        if sig is None:
            left.append(d)
            continue
        if r % 8 not in sig:
            continue
        forced = _FORCED.get((d, r))
        if forced is None or any(can_embed(f, list(dynkin)) for f in forced):
            left.append(d)
    return left


# ------------------------------------------------- the lattices of the strings line


def _src():
    root = Path(__file__).resolve().parent.parent
    for p in (root / "src", root / "tests"):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))


def niemeier_gram(name: str) -> sp.Matrix:
    """Gram of a Niemeier lattice (24 x 24, even unimodular)."""
    _src()
    if name == "Leech":
        from strings4d.leech import gram, leech_basis
        return sp.Matrix(gram(leech_basis()).tolist())
    import strings4d.rigid_wilson_lines as W
    basis, form = W.lattice(name)
    return basis * form * basis.T


def root_lattice_gram(name: str) -> sp.Matrix:
    """Gram of the root sublattice (the Cartan blocks) of a Niemeier lattice in root coordinates."""
    _src()
    import strings4d.rigid_wilson_lines as W
    return W.lattice(name)[1]


def rigid_model_data(name: str, u, w) -> dict:
    """Degree data of a rigid Z6-II model: twist-invariant I, coinvariant N(-1), the gluing."""
    _src()
    import strings4d.rigid_wilson_lines as W
    m = W.model(name, u, w)
    b1, g1 = W.invariant_data(m)
    gn, _ = W.right_lattice()
    coords = m.coords                              # rows: a basis of Γ (30 coordinates)
    n_rows = sp.Matrix([[0] * 24 + list(sp.eye(6).row(j)) for j in range(6)])
    # N(-1) = Γ ∩ (0 + R^6): the right block; it is in Γ (generators of the model)
    sub = sp.Matrix.vstack(b1, n_rows)
    idx = _index_in(sub, coords)
    return {"model": m, "I": g1, "N": gn, "index": idx, "dynkin": W.dynkin(name, m)}


def _index_in(sub: sp.Matrix, lat: sp.Matrix) -> int:
    """[Γ : S] for S ⊆ Γ of full rank (rows in common coordinates): solve sub = c · lat."""
    c = sub * lat.T * (lat * lat.T).inv()
    assert c * lat == sub, "rows of S are not in the span of the lattice rows"
    assert all(x.is_integer for x in c), "not a sublattice"
    return abs(int(c.det()))


def root_components_in_I(name: str, m) -> list[tuple[str, sp.Matrix]]:
    """Irreducible root components of I = Γ^g as (label, rows of a basis in I coordinates)."""
    _src()
    import strings4d.rigid_wilson_lines as W
    b1, g1 = W.invariant_data(m)
    rq = W.root_charges(name, m)                      # roots paired with the basis b1 of I
    coords = rq * g1.inv()                            # roots in I coordinates
    assert all(x.is_integer for x in coords)
    rts = np.array(coords.tolist(), dtype=float)
    ip = np.abs(rts @ np.array(g1.tolist(), dtype=float) @ rts.T) > 1e-9
    n = len(rts)
    comp = [-1] * n
    c = 0
    for i in range(n):
        if comp[i] >= 0:
            continue
        stack, comp[i] = [i], c
        while stack:
            x = stack.pop()
            for y in np.nonzero(ip[x])[0]:
                if comp[y] < 0:
                    comp[y] = c
                    stack.append(int(y))
        c += 1
    out = []
    for j in range(c):
        idx = [i for i in range(n) if comp[i] == j]
        ech, basis = _Echelon(), []
        for i in idx:
            if ech.add(list(coords.row(i))):
                basis.append(coords.row(i))
        r, k = len(basis), len(idx)
        lab = (f"A{r}" if k == r * (r + 1) else f"D{r}" if k == 2 * r * (r - 1)
               else {72: "E6", 126: "E7", 240: "E8"}[k])
        out.append((lab, sp.Matrix.vstack(*basis)))
    return out


def dual_min_norm(g: sp.Matrix) -> Fraction:
    """lambda_1(L*)^2: the minimal norm of the dual lattice (exact; LLL + enumeration)."""
    gi = g.inv()
    diag = lll_diagonal(gi)
    bound = min(diag)
    sv = short_vectors_by_norm(gi, bound)
    q = min(sv)
    return Fraction(int(sp.Rational(q).p), int(sp.Rational(q).q))


def rigid_hn(name: str, u, w) -> dict:
    """HN polygon of I for a rigid Z6-II model, with the certificate of `hn_polygon` and the exact
    corank-1 value deg I - 1/2 log lambda_1(I*)^2 (dual side: rank-21 sublattices of I are the
    orthogonals of primitive vectors of I*)."""
    d = rigid_model_data(name, u, w)
    g = d["I"]
    comps = root_components_in_I(name, d["model"])
    out = hn_polygon(g, [c[1] for c in comps])
    lam = dual_min_norm(g)
    n = g.shape[0]
    corank1 = -math.log(float(abs(g.det()))) / 2 - math.log(float(lam)) / 2
    out.update(dynkin=[c[0] for c in comps], dual_min=lam, corank1=corank1,
               corank1_ok=corank1 <= out["envelope"](n - 1) + 1e-12)
    return out


def _row(label: str, g) -> str:
    st = star_data(g)
    n = as_matrix(g).shape[0]
    return (f"{label:<28} rank {n:>2}  det {st['det']:>6}  mu = -log({st['det']})/{2 * n}"
            f" = {float(slope(g)):+.4f}  L*/L = {discriminant_group(g) or [1]}  "
            f"prod l^corank = {st['P']}  slack {st['slack']}")


def main() -> None:
    _src()
    if "--twists" in sys.argv:                         # part 4 §3
        for d in twisted_sector_table():
            print(f"{d['twist']:<24} k={d['k']} rank {d['rank']} det' {d['lefschetz']:>3}"
                  f" disc {d['disc']:>3} {d['disc_group']} ratio {d['ratio']}"
                  f" trivial-on-disc {d['trivial_on_disc']} square {d['square']}"
                  f" smith {d.get('smith')} star slack {d.get('star_slack')}")
        return
    if "--square" in sys.argv:                         # part 5 §3
        for d in square_theorem_table():
            print(f"{d['twist']:<24} k={d['k']:>2} rank {d['rank']} |M| {d['m_order']:>4}"
                  f" M = {d['invariants'] or [1]} even {d['even']} alternating {d['alternating']}"
                  f" B+B^T=G {d['sym_part_is_gram']} nondeg {d['nondegenerate']}"
                  f" square {d['square']}")
        return
    if "--hn" in sys.argv:                             # part 4 §4
        from test_rigid_wilson_lines import _E6_U, _E6_W, _E8_PLANES
        planes = [("E8^3", *uw) for uw in _E8_PLANES.values()] + [("E6^4", _E6_U, _E6_W)]
        for name, u, w in planes:
            h = rigid_hn(name, u, w)
            print(name, " ".join(h["dynkin"]), "HN vertices",
                  [(r, f"{y:.4f}") for r, y in h["hull"]], "min dets", h["dets"],
                  "uncertified ranks", h["uncertified"], "lambda1(I*)^2", h["dual_min"],
                  "corank-1 settled", h["corank1_ok"])
        return
    from test_rigid_wilson_lines import _E6_U, _E6_W, _E8_PLANES
    print("Niemeier lattices and their root sublattices")
    for name in ("E8^3", "A8^3", "E6^4"):
        print(_row(f"{name} (Niemeier)", niemeier_gram(name)))
        print(_row(f"{name} root lattice R", root_lattice_gram(name)))
    leech = niemeier_gram("Leech")
    print(_row("Leech", leech), " LLL diag", sorted(set(lll_diagonal(leech))))
    print("Rigid Z6-II models: I = Γ^g, N = A2 + D4, [Γ : I ⊕ N(-1)]")
    planes = [("E8^3", *uw) for uw in _E8_PLANES.values()] + [("E6^4", _E6_U, _E6_W)]
    for name, u, w in planes:
        d = rigid_model_data(name, u, w)
        print(_row(f"{name} {' '.join(d['dynkin'])}", d["I"]), " index", d["index"],
              " glue equality", glue_equality(determinant(d["I"]), determinant(d["N"]), d["index"]))
        if "--minima" in sys.argv:
            sv = short_vectors_by_norm(d["I"], 4)
            lam = minima_from_vectors(22, sv)
            if len(lam) == 21:                         # corank 1 left after norm 4: solve a CVP
                lam.append(min_norm_off_span(d["I"], sv[2], 6))
            lo, mid, hi = minkowski_window(d["I"], lam)
            print("   minima^2", dict(sorted(Counter(lam).items())), "#roots", len(sv.get(2, [])),
                  f" Minkowski {lo:.3f} <= {mid:.3f} <= {hi:.3f}")
    print("Twisted sectors: det Γ^(g^k) vs det'(1 - θ^k) (fixed points), NSV degeneracy^2")
    _, th = __import__("strings4d.rigid_wilson_lines", fromlist=["x"]).right_lattice()
    from strings4d.z6ii_chirality import invariant_basis
    m = rigid_model_data("E6^4", _E6_U, _E6_W)["model"]
    for k in (1, 2, 3):
        _, gk = invariant_basis(m, k)
        dk, lef = abs(int(gk.det())), lefschetz(th, k)
        print(f"   k={k}: rank {gk.shape[0]}, |det| {dk}, disc {discriminant_group(gk)},"
              f" det'(1-θ^k) {lef}, NSV^2 {nsv_degeneracy(lef, dk)},"
              f" star slack {star_data(gk)['slack']}")


if __name__ == "__main__":
    main()
