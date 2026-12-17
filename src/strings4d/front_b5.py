"""Front B-5: the twin on the integral lattice, the full asymmetric-orbifold conditions, and the
structure of the 24 families (notes/front-b-5.md, R1240-R1246).

Everything is exact (integers and fractions) except the Mordell-Weil check, which uses mpmath at
50 digits on a seeded random member of the family. Fast (well under a second or two).

1. Integral model (R1240). ``k3_lattice_with_twin`` builds H^2(K3, Z) = U + U^2 + E8(-1)^2 with
       sigma = id_U  +  R  +  beta,   beta(x, y) = (g y, g x),
   where R is an order-3 isometry of U^2 = A2 + A2(-1) (glued) without fixed vectors (it carries
   the Omega-plane) and g = s1 s3 s5 s6 in W(E8) rotates two orthogonal A2's. Then sigma^3 swaps
   the two E8's (a Nikulin involution) and sigma^2 = id + R^2 + (g^2, g^2). ``invariant_lattice``
   returns the saturated invariant sublattice of sigma^k; the model gives U + A2(-2)^2 (sigma),
   U + A2(-1)^4 (sigma^2) and U^3 + E8(-2) (sigma^3): the lattices of the elliptic surface.
2. Mordell-Weil (R1241). On y^2 = x^3 + q(t)^2 h(t), q = (t^2-a)(t^2-b), h = (t^2-c)(t^2-d), the
   sections P = (r q, q (A t^2 + B)) with r^3 = R exist for the two roots R of a quadratic; their
   heights (Shioda, IV fibres) give MWL = A2*(2)^2, det 16/9, so |disc NS| = 3^4 * 16/9 = 144,
   matching the model's transcendental lattice U^2 + A2(-2)^2.
3. Asymmetric orbifold (R1242). On the Narain lattice Gamma = (U + H^2) + Gamma_{2,2}(hex) of the
   heterotic dual, ``nsv_conditions`` checks the Narain-Sarmadi-Vafa data for every sigma^k:
   N_k p^2/2 in Z on I_k^*, p . sigma^3 p even, and integer degeneracy sqrt(det'(1-theta)/|I*/I|).
4. Families (R1243-R1245). ``family_sectors`` splits h11 - h21 of Z = res (K3 x E)/Z6 by twisted
   sector and by location (bulk or one of the three fixed points of the 1/3-rotation on E), and
   gives the character of the residual Z3 of translations of E; ``stringy_euler`` and
   ``translation_trace`` recompute the totals from the fixed-point data alone.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd, isqrt

import sympy as sp

F = Fraction

# ------------------------------------------------------------------ integer linear algebra


def matmul(a: list[list[int]], b: list[list[int]]) -> list[list[int]]:
    bt = list(zip(*b, strict=True))
    return [[sum(x * y for x, y in zip(row, col, strict=True)) for col in bt] for row in a]


def transpose(a: list[list[int]]) -> list[list[int]]:
    return [list(r) for r in zip(*a, strict=True)]


def identity(n: int) -> list[list[int]]:
    return [[int(i == j) for j in range(n)] for i in range(n)]


def matpow(a: list[list[int]], k: int) -> list[list[int]]:
    out = identity(len(a))
    for _ in range(k):
        out = matmul(out, a)
    return out


def block_diag(*blocks: list[list[int]]) -> list[list[int]]:
    n = sum(len(b) for b in blocks)
    out = [[0] * n for _ in range(n)]
    o = 0
    for b in blocks:
        for i, row in enumerate(b):
            for j, v in enumerate(row):
                out[o + i][o + j] = v
        o += len(b)
    return out


def scale(a: list[list[int]], c: int) -> list[list[int]]:
    return [[c * v for v in row] for row in a]


def integer_kernel(a: list[list[int]]) -> list[list[int]]:
    """Z-basis (rows) of {v in Z^n : a v = 0}; saturated by construction (unimodular row ops)."""
    m, n = len(a), len(a[0])
    # rows: [a^T row | identity row]; reduce the a^T part by unimodular row operations.
    rows = [[a[i][j] for i in range(m)] + [int(k == j) for k in range(n)] for j in range(n)]
    r = 0
    for c in range(m):
        while True:
            piv = [i for i in range(r, n) if rows[i][c] != 0]
            if not piv:
                break
            p = min(piv, key=lambda i: abs(rows[i][c]))
            rows[r], rows[p] = rows[p], rows[r]
            done = True
            for i in range(r + 1, n):
                if rows[i][c]:
                    q = rows[i][c] // rows[r][c]
                    rows[i] = [x - q * y for x, y in zip(rows[i], rows[r], strict=True)]
                    if rows[i][c]:
                        done = False
            if done:
                r += 1
                break
    return [row[m:] for row in rows if all(v == 0 for v in row[:m])]


def gram_of(basis: list[list[int]], g: list[list[int]]) -> list[list[int]]:
    return matmul(matmul(basis, g), transpose(basis))


def positive_index(gram: list[list[int]]) -> int:
    """Number of positive eigenvalues of a symmetric integer matrix (float64 is ample here)."""
    import numpy as np

    return int((np.linalg.eigvalsh(np.array(gram, dtype=float)) > 0).sum()) if gram else 0


def det(a: list[list[int]]) -> int:
    return int(sp.Matrix(a).det()) if a else 1


# ------------------------------------------------------------------ 1. the integral model (R1240)

U = [[0, 1], [1, 0]]
A2 = [[2, -1], [-1, 2]]

# E8 Cartan matrix, Bourbaki labels 1..8 (2 attached to 4; chain 1-3-4-5-6-7-8).
_E8_EDGES = [(1, 3), (3, 4), (2, 4), (4, 5), (5, 6), (6, 7), (7, 8)]
E8 = [[2 if i == j else 0 for j in range(8)] for i in range(8)]
for _i, _j in _E8_EDGES:
    E8[_i - 1][_j - 1] = E8[_j - 1][_i - 1] = -1


def reflection(cartan: list[list[int]], i: int) -> list[list[int]]:
    """Simple reflection s_i in the root basis (on coordinate columns): v -> v - (v.a_i) a_i."""
    n = len(cartan)
    s = identity(n)
    for j in range(n):
        s[i][j] -= cartan[i][j]  # (v . a_i) = sum_j cartan[i][j] v_j
    return s


def e8_order_three() -> list[list[int]]:
    """g = s1 s3 s5 s6: the Coxeter elements of the orthogonal A2's {a1, a3} and {a5, a6}."""
    g = identity(8)
    for i in (1, 3, 5, 6):
        g = matmul(g, reflection(E8, i - 1))
    return g


def u2_with_rotation() -> tuple[list[list[int]], list[list[int]]]:
    """U^2 as the index-3 overlattice of A2 + A2(-1), glued by v = (a1 + 2a2 + b1 + 2b2)/3.

    Z-basis {v, a2, b1, b2} (a1 = 3v - 2a2 - b1 - 2b2). R = the Coxeter rotation a1 -> a2,
    a2 -> -a1 - a2 on both summands; it fixes the discriminant classes, so it preserves the glue.
    Returns (Gram, R) in that basis; R is integral, of order 3, without fixed vectors.
    """
    basis = sp.Matrix([[F(1, 3), F(2, 3), F(1, 3), F(2, 3)], [0, 1, 0, 0], [0, 0, 1, 0],
                       [0, 0, 0, 1]])
    big = sp.Matrix(block_diag(A2, scale(A2, -1)))
    gram = basis * big * basis.T
    rot = sp.Matrix(block_diag([[0, -1], [1, -1]], [[0, -1], [1, -1]]))
    bm = basis.T  # columns = basis vectors in root coordinates
    r = bm.inv() * rot * bm
    return ([[int(gram[i, j]) for j in range(4)] for i in range(4)],
            [[int(r[i, j]) for j in range(4)] for i in range(4)])


def k3_lattice_with_twin() -> tuple[list[list[int]], list[list[int]], dict[str, slice]]:
    """(Gram, sigma, blocks) for H^2(K3, Z) = U + U^2 + E8(-1) + E8(-1), sigma = id + R + beta."""
    g2, rot = u2_with_rotation()
    e8n = scale(E8, -1)
    gram = block_diag(U, g2, e8n, e8n)
    g = e8_order_three()
    beta = [[0] * 16 for _ in range(16)]
    for i in range(8):
        for j in range(8):
            beta[i][8 + j] = g[i][j]  # first copy  <- g (second copy)
            beta[8 + i][j] = g[i][j]  # second copy <- g (first copy)
    sig = block_diag(identity(2), rot, beta)
    blocks = {"U_fib": slice(0, 2), "U2_omega": slice(2, 6), "E8E8": slice(6, 22)}
    return gram, sig, blocks


def mukai_and_narain() -> dict[str, tuple[list[list[int]], list[list[int]]]]:
    """Mukai lattice H* = U + H^2 and the heterotic Narain lattice H* + Gamma_{2,2}(hex)."""
    gram, sig, _ = k3_lattice_with_twin()
    g2, rot = u2_with_rotation()
    muk = (block_diag(U, gram), block_diag(identity(2), sig))
    nar = (block_diag(U, gram, g2), block_diag(identity(2), sig, rot))
    return {"H2": (gram, sig), "mukai": muk, "narain": nar}


def is_isometry(gram: list[list[int]], m: list[list[int]]) -> bool:
    return matmul(matmul(transpose(m), gram), m) == gram


def traces(m: list[list[int]], n: int = 6) -> list[int]:
    return [sum(matpow(m, k)[i][i] for i in range(len(m))) for k in range(n)]


def invariant_lattice(gram: list[list[int]], m: list[list[int]], k: int) -> dict[str, object]:
    """Saturated sublattice fixed by m^k: rank, Gram, |det|, signature."""
    mk = matpow(m, k)
    n = len(m)
    a = [[mk[i][j] - int(i == j) for j in range(n)] for i in range(n)]
    basis = integer_kernel(a)
    gi = gram_of(basis, gram)
    pos = positive_index(gi)
    return {"basis": basis, "rank": len(basis), "gram": gi, "disc": abs(det(gi)),
            "signature": (pos, len(basis) - pos)}


def det_prime(m: list[list[int]], k: int) -> int:
    """det'(1 - m^k): product of (1 - lambda) over the eigenvalues lambda != 1."""
    x = sp.symbols("x")
    cp = sp.Matrix(matpow(m, k)).charpoly(x).as_expr()
    q = sp.factor(cp)
    while sp.rem(q, x - 1, x) == 0 and sp.degree(q, x) > 0:
        q = sp.quo(q, x - 1, x)
    return abs(int(q.subs(x, 1)))


def rational_class(m: list[list[int]]) -> dict[str, int]:
    """Multiplicities of (trivial, sign, rho3, rho6) from the traces of m, m^2, m^3."""
    t = traces(m, 4)
    a, b, c, d = sp.symbols("a b c d")
    sol = sp.solve([a + b + 2 * c + 2 * d - t[0], a - b - c + d - t[1],
                    a + b - c - d - t[2], a - b + 2 * c - 2 * d - t[3]], [a, b, c, d])
    return {"trivial": int(sol[a]), "sign": int(sol[b]), "rho3": int(sol[c]), "rho6": int(sol[d])}


# ------------------------------------------------------------------ 3. NSV conditions (R1242)


def even_form(a: list[list[int]]) -> bool:
    """p^T a p in 2Z for all integer p."""
    n = len(a)
    return all(a[i][i] % 2 == 0 for i in range(n)) and all(
        (a[i][j] + a[j][i]) % 2 == 0 for i in range(n) for j in range(i + 1, n))


def nsv_conditions(n_order: int = 6) -> list[dict[str, object]]:
    """For each sigma^k on the Narain lattice: invariant lattice, N_k p^2/2 on I*, degeneracy."""
    gram, sig = mukai_and_narain()["narain"]
    out = []
    for k in range(1, n_order):
        nk = n_order // gcd(k, n_order)
        inv = invariant_lattice(gram, sig, k)
        gi = inv["gram"]
        if gi:
            ginv = sp.Matrix(gi).inv()
            m = nk * ginv
            momenta_ok = all(x.is_integer for x in m) and all(int(m[i, i]) % 2 == 0
                                                             for i in range(m.rows))
        else:
            momenta_ok = True
        dp = det_prime(sig, k)
        d2 = F(dp, inv["disc"])
        deg = isqrt(int(d2)) if d2.denominator == 1 else None
        half = matpow(sig, k * nk // 2) if nk % 2 == 0 else None
        out.append({
            "k": k, "N": nk, "rank_I": inv["rank"], "disc_I": inv["disc"], "det_prime": dp,
            "degeneracy_sq": d2, "degeneracy": deg if deg is not None and deg * deg == d2 else None,
            "momenta_ok": momenta_ok,
            "even_ok": True if half is None else even_form(matmul(gram, half)),
        })
    return out


# ------------------------------------------------------------------ 2. Mordell-Weil (R1241)


def mordell_weil_check(seed: int = 1, dps: int = 50) -> dict[str, object]:
    """Sections of y^2 = x^3 + q^2 h and their height Gram matrix (Shioda, four IV fibres).

    Sections P = (r q, q (A t^2 + B)): (A s + B)^2 - (s - c)(s - d) = R (s - a)(s - b) with s = t^2,
    R = r^3. Matching coefficients: A^2 = 1 + R, 2AB = -(c + d) - R(a + b), B^2 = cd + R ab.
    In the chart (X, Y) = (x/q, y/q) of the resolved IV fibre, Y^2 = q X^3 + h, the two
    non-identity components are Y = +-sqrt(h(t0)) and the section sits at X = r. Heights:
    <P, Q> = 2 - (P.Q) - sum_v contr_v with contr = 2/3 (same non-identity component), 1/3
    (different), and P.Q = number of IV fibres where P, Q hit the same point (x_P = x_Q elsewhere
    only if r_P = r_Q).
    """
    import random

    import mpmath as mp

    mp.mp.dps = dps
    rnd = random.Random(seed)

    def rc() -> mp.mpc:
        return mp.mpc(rnd.uniform(-2, 2), rnd.uniform(-2, 2))

    a, b, c, d = rc(), rc(), rc(), rc()
    # (c + d + R(a + b))^2 = 4 (1 + R)(cd + R ab): quadratic in R
    poly = [(a + b) ** 2 - 4 * a * b, 2 * (c + d) * (a + b) - 4 * (c * d + a * b),
            (c + d) ** 2 - 4 * c * d]
    roots = mp.polyroots(poly)
    w = mp.exp(2j * mp.pi / 3)
    sh = {s0: mp.sqrt((s0 - c) * (s0 - d)) for s0 in (a, b)}  # fixed branches of sqrt(h) at IV
    sections = []
    for big_r in roots:
        amp = mp.sqrt(1 + big_r)
        bmp = (-(c + d) - big_r * (a + b)) / (2 * amp)
        r = mp.cbrt(big_r)
        # residual of the identity (As + B)^2 - (s - c)(s - d) - R (s - a)(s - b) at random s
        res = max(abs((amp * s + bmp) ** 2 - (s - c) * (s - d) - big_r * (s - a) * (s - b))
                  for s in (rc(), rc(), rc()))
        for k in range(6):  # zeta^k P with zeta = [-w]: x -> w x, y -> -y
            sign = (-1) ** k
            comps = tuple(int(mp.sign(mp.re(sign * (amp * s0 + bmp) / sh[s0]))) for s0 in (a, b))
            sections.append({"R": big_r, "x": r * w ** k, "comp": comps, "res": res})

    tiny = mp.mpf(10) ** (-20)

    def pair(p: dict, q: dict) -> F:
        if p is q:
            return 4 - 4 * F(2, 3)  # 2 chi - sum contr, P.O = 0, four IV fibres
        same_x = abs(p["x"] - q["x"]) < tiny
        meet = 2 if same_x else 0  # P and -P meet where A t^2 + B = 0 (two fibres)
        total = F(2)
        for i in range(2):  # fibres t = +-sqrt(a) (i = 0) and t = +-sqrt(b) (i = 1)
            same = p["comp"][i] == q["comp"][i]
            total -= 2 * (F(2, 3) if same else F(1, 3))
            if same and same_x:
                meet += 2  # same component and same point X = r
        return total - meet

    basis = [sections[0], sections[1], sections[6], sections[7]]  # P, zeta P, Q, zeta Q
    gram = [[pair(p, q) for q in basis] for p in basis]
    return {
        "residual": max(s["res"] for s in sections),
        "gram": gram,
        "det": sp.Matrix(gram).det(),
        "minus_check": pair(sections[0], sections[3]),  # <P, -P> = -h(P)
        "comp_P": sections[0]["comp"], "comp_Q": sections[6]["comp"],
    }


# ------------------------------------------------------------------ 4. families (R1243-R1245)

# Lefschetz numbers of the twin's powers on K3 (R1232): f(d) = L(sigma^d), d = gcd(k, 6)
LEF = {1: 2, 2: 6, 3: 8, 6: 24}
E_FIXED = 3  # fixed points of the 1/3 rotation rho on the hexagonal E: |1 - w|^2 = 3


def stringy_euler(lef: dict[int, int] = LEF) -> F:
    """chi(Z) = (1/6) sum_{a,b in Z6} chi(Fix_X(sigma^a, sigma^b)) chi(Fix_E(rho^a, rho^b))."""
    tot = F(0)
    for a in range(6):
        for b in range(6):
            d = gcd(gcd(a, b), 6)
            e_part = 0 if (a % 3 == 0 and b % 3 == 0) else E_FIXED
            tot += lef[d] * e_part
    return tot / 6


def translation_trace(lef: dict[int, int] = LEF) -> F:
    """chi(Z^t)/2 for the translation t of E by a rho-fixed point (it commutes with rho).

    Stringy fixed-point count (1/6) sum_{a,b} chi(Fix_X(sigma^a) cap Fix_X(sigma^b)) times the
    number of points of E fixed by rho^a and by rho^b t: zero if rho^a != 1 (t permutes the three
    rho-fixed points), and 3 if rho^a = 1 and rho^b != 1 (z -> w^-b z + c has 3 fixed points).
    """
    tot = F(0)
    for a in range(6):
        for b in range(6):
            if a % 3 != 0 or b % 3 == 0:
                continue
            tot += lef[gcd(gcd(a, b), 6)] * E_FIXED
    return tot / 6 / 2


def family_sectors() -> dict[str, dict[str, int]]:
    """h11, h21 of Z by twisted sector of X x E (Batyrev/DHVW: shift by the age), and location.

    untwisted: H^{1,1}(X)^sigma (6) + H^{1,1}(E) (1); H^{2,1} from omega-eigenclasses of H^{1,1}(X)
      times dz (3: four rho3 blocks minus the Omega block).
    sigma^3 (age 1, Fix = 8 points x E): sigma permutes the 8 Nikulin points in orbits 1,3,1,3;
      size-1 orbits keep only H^{0,0}, H^{1,1}(E) (dz -> w^-1 dz); size-3 orbits keep all H*(E).
    sigma, sigma^5 (ages 2, 1): 2 points x 3 points of E.
    sigma^2, sigma^4: Fix_X = C0 (P^1) + C1 (genus 1, dt/y' invariant) + 4 points (two
      sigma-orbits), times 3 points of E; ages 1 for the curves, (1, 2) for the isolated points.
    """
    sec = {
        "untwisted": {"h11": 6 + 1, "h21": 3, "where": 0},
        "sigma3": {"h11": 2 + 2, "h21": 2, "where": 0},
        "sigma5": {"h11": 2 * E_FIXED, "h21": 0, "where": 1},
        "sigma1": {"h11": 0, "h21": 0, "where": 1},
        "sigma2_4_C0": {"h11": 2 * E_FIXED, "h21": 0, "where": 1},
        "sigma2_4_C1": {"h11": 2 * E_FIXED, "h21": 2 * E_FIXED, "where": 1},
        "sigma2_4_points": {"h11": 2 * E_FIXED, "h21": 0, "where": 1},
    }
    h11 = sum(s["h11"] for s in sec.values())
    h21 = sum(s["h21"] for s in sec.values())
    bulk = sum(s["h11"] - s["h21"] for s in sec.values() if s["where"] == 0)
    local = sum(s["h11"] - s["h21"] for s in sec.values() if s["where"] == 1)
    return {"sectors": sec, "totals": {"h11": h11, "h21": h21, "net": h11 - h21, "bulk": bulk,
                                       "localized": local, "per_point": local // E_FIXED}}


def z3_multiplicities(dim: int, tr: int) -> dict[str, F]:
    """Multiplicities of (1, w, w-bar) in a Z3 representation with character (dim, tr, tr)."""
    return {"1": F(dim + 2 * tr, 3), "w": F(dim - tr, 3), "wbar": F(dim - tr, 3)}


def special_fibre_euler() -> dict[str, int]:
    """chi of the fibre of Z -> E/Z3 = P^1 over a fixed point e of rho (Y = res K3/sigma^3,
    Z3 fixing C0, C1 and 4 points, chi(Fix) = 6): (24 - 6)/3 free part + 3 chi(C0) + 3 chi(C1)
    (A2 chains over the curves) + 3 * 4 (a P^2 over each point)."""
    free = (24 - 6) // 3
    return {"free": free, "C0": 3 * 2, "C1": 3 * 0, "points": 3 * 4,
            "total": free + 3 * 2 + 3 * 0 + 3 * 4}


def fibration_euler() -> int:
    """chi(Z) = chi(P^1) chi(K3) + sum over the 3 special fibres (chi(F_e) - 24)."""
    return 2 * 24 + E_FIXED * (special_fibre_euler()["total"] - 24)


def transcendental_part(gram: list[list[int]], m: list[list[int]]) -> dict[str, object]:
    """Saturated rho3-part ker(m^2 + m + 1) (where Omega lives) and its orthogonal complement."""
    n = len(m)
    m2 = matmul(m, m)
    a = [[m2[i][j] + m[i][j] + int(i == j) for j in range(n)] for i in range(n)]
    t_basis = integer_kernel(a)
    gt = gram_of(t_basis, gram)
    perp = integer_kernel(matmul(t_basis, gram))
    gp = gram_of(perp, gram)
    sig_t = positive_index(gt)
    return {"rank_T": len(t_basis), "disc_T": abs(det(gt)), "positive_T": sig_t,
            "rank_NS": len(perp), "disc_NS": abs(det(gp))}


def cycles_vs_families(f1: int, f2: int) -> tuple[F, F]:
    """(number of cycles of the frame with traces 24, f1, f2, 8, f2, f1; net families / 3).

    With f(3) = 8 (Nikulin) and f(6) = 24 fixed: cycles = (32 + 2 f1 + 2 f2)/6 and
    chi(Z)/6 = (24 f1 + 8 f2)/12. Both are 8 only because (f1, f2) = (2, 6); the physical split of
    the families is 6 (bulk) + 3 x 6 (fixed points of E), not 3 x 8.
    """
    cycles = F(24 + 2 * f1 + 2 * f2 + 8, 6)
    third = F(24 * f1 + 8 * f2, 12)
    return cycles, third
