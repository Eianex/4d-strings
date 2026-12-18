"""Front B-6: can a bundle on Z give 3 families as one triplet of the three fixed points?
(notes/front-b-6.md, R1250-R1256).

Z = res (Y x E)/Z3 with Y the K3 (resolved X/sigma^3), tau = sigma mod sigma^3 of order 3 on Y and
rho the 1/3-rotation of the hexagonal E. Fix(tau) = C0 (P^1) + C1 (elliptic) + 4 points;
d tau = (z, z) at the points, normal eigenvalue z^-1 on the curves, rho acts on T E by z,
z = exp(2 pi i/3). Everything is exact (sympy cyclotomic numbers, Fractions, integers).

1. Holomorphic Lefschetz (Atiyah-Bott) on Y and E, ``lefschetz_y``/``lefschetz_e``, with the
   convention L(g, W) = sum_F int_F ch_g(W) td(F) / prod (1 - lambda^-1 e^-x) (checked on P^1).
   ``untwisted_index`` = (1/3) sum_k L_Y(tau^k, W) L_E(rho^k, O): the invariant (bulk) index of
   a tau-equivariant bundle W on Y pulled back to Y x E. It equals the trace of the translation
   Z3 (its fixed set lies in the smooth part of Z), so it counts the bulk singlets (R1251).
2. Local modular invariance (R1252): 3 v^2 = 3 phi^2 mod 2 at each fixed locus, with
   3 phi^2 = 2 at the isolated C^3/Z3 points and 2/3 along the A2 curves. ``three_v2``.
3. Twisted states (R1253): E8 lattice enumeration of the massless twisted states at an isolated
   point (E0 = -2/3) and along a curve (6D-like, E0 = -7/9); ``point_families`` counts
   (#R - #Rbar)/dim R for the family representation R = 27, 16, 10; ``curve_flux_term`` gives the
   flux-weighted count whose sign is fixed by the standard embedding (C0 gives 2).
4. The asymmetric-orbifold gap (R1250): ``twisted_ground_group`` = K/(1 - theta)Gamma with
   K = I_theta^perp, of order D^2, and ``fixed_rank_mod3`` the rank of the sigma^b-fixed part.
"""

from __future__ import annotations

import itertools
from fractions import Fraction as F
from functools import lru_cache

import sympy as sp

Z3 = sp.exp(2 * sp.pi * sp.I / 3)

# ------------------------------------------------------------------ 1. Lefschetz numbers

CURVES = {0: -2, 1: 0}  # genus h -> normal degree 2h - 2 in Y
N_POINTS = 4


def simp(x: sp.Expr) -> sp.Expr:
    return sp.nsimplify(sp.simplify(sp.expand_complex(x)))


def lefschetz_p1(a: sp.Expr, n: int) -> sp.Expr:
    """Check of the convention on P^1, g(z) = a z, W = O(n): fixed points 0 and infinity."""
    # linearisation with sections z^j of weight a^-j: fibre weight 1 at 0 and a^-n at infinity;
    # the answer must be sum_{j=0}^{n} a^-j (for T P^1 = O(2) up to the factor a: a + 1 + 1/a)
    return simp(1 / (1 - 1 / a) + a ** (-n) / (1 - a))


def lefschetz_y(k: int, points: list[list[int]], curves: dict[int, list[tuple[int, int, int]]]
                ) -> sp.Expr:
    """L_Y(tau^k, W). points: character exponents of W at each isolated point; curves[h]: list
    of (exponent, rank, degree) eigen-subbundles of W on the fixed curve of genus h."""
    lam = Z3**-1
    tot = sp.Integer(0)
    for chars in points:
        tot += sum(Z3 ** (k * e) for e in chars) / (1 - Z3 ** (-k)) ** 2
    for h, nd in CURVES.items():
        for e, r, d in curves[h]:
            mu = Z3 ** (k * e)
            tot += mu * (d + r * (1 - h)) / (1 - lam ** (-k)) - mu * r * lam ** (-k) * nd / (
                1 - lam ** (-k)) ** 2
    return simp(tot)


def lefschetz_e(k: int) -> sp.Expr:
    """L_E(rho^k, O) over the three fixed points of the 1/3-rotation."""
    return simp(3 / (1 - Z3 ** (-k)))


def untwisted_index(points: list[list[int]], curves: dict[int, list[tuple[int, int, int]]]
                    ) -> sp.Expr:
    """Invariant index on Y x E of W (x) O_E: the bulk singlets (the k = 0 term vanishes)."""
    return simp(sum(lefschetz_y(k, points, curves) * lefschetz_e(k) for k in (1, 2)) / 3)


def eigen_euler(points, curves, chi_total: int) -> list[sp.Expr]:
    """chi_c(Y, W) for the three characters c; integrality is a consistency condition."""
    ls = {k: lefschetz_y(k, points, curves) for k in (1, 2)}
    return [simp((chi_total + sum(Z3 ** (-c * k) * ls[k] for k in (1, 2))) / 3) for c in range(3)]


def twisted_tangent(c: int, lines: tuple[int, ...] = ()) -> tuple[list[list[int]], dict]:
    """Local data of W = TY (x) z^c  +  O(z^{1 - 2c})  +  sum of flat lines O(z^l).

    c = 0 is the standard embedding (TZ = TY + TE, with T E = O_E (x) z). The default extra line
    keeps det W trivial; extra ``lines`` must have exponents summing to 0 mod 3 (with the TY part).
    """
    extra = list(lines) if lines else [(1 - 2 * c) % 3]
    pts = [[(1 + c) % 3, (1 + c) % 3] + extra for _ in range(N_POINTS)]
    cur = {h: [(c % 3, 1, 2 - 2 * h), ((2 + c) % 3, 1, 2 * h - 2)] + [(x, 1, 0) for x in extra]
           for h in CURVES}
    return pts, cur


def su3_local(es: tuple[int, ...], a: tuple[int, int, int], b: tuple[int, int, int]):
    """General SU(3) local data allowed by R1252: scalar z^e at the 4 points, the regular
    characters (1, z, z^2) on C0, C1 with eigen-line degrees a (on C0) and b (on C1)."""
    pts = [[e, e, e] for e in es]
    cur = {0: [(i, 1, a[i]) for i in range(3)], 1: [(i, 1, b[i]) for i in range(3)]}
    return pts, cur


# ------------------------------------------------------------------ 2. local modular invariance

THREE_PHI2 = {"point": F(2), "curve": F(2, 3)}  # phi = (1,1,-2)/3 and (0,1,-1)/3


def three_v2(exps: list[int] | tuple[int, ...]) -> F:
    """3 v^2 mod 2 for the SU(n) shift v = e/3 with characters z^e (sum e = 0 mod 3)."""
    e = list(exps)
    s = sum(e)
    if s % 3:
        raise ValueError("det must be trivial")
    e[-1] -= s
    return F(sum(x * x for x in e), 3) % 2


def locally_consistent(point_exps, curve_exps, hidden: bool = True) -> bool:
    """Level matching at the points and the curves. With a flat hidden-E8 shift v' (the same
    everywhere) only the difference matters: 3(v_P^2 - v_C^2) = 4/3 mod 2."""
    dp, dc = three_v2(point_exps), three_v2(curve_exps)
    if hidden:
        return (dp - dc) % 2 == (THREE_PHI2["point"] - THREE_PHI2["curve"]) % 2
    return dp == THREE_PHI2["point"] % 2 and dc == THREE_PHI2["curve"] % 2


def flat_shift_obstruction() -> bool:
    """A flat orbifold bundle has the same shift at the points and at the curves (Y is simply
    connected): then 3 v^2 = 0 and 3 v^2 = 2/3 mod 2 at once, impossible for every v."""
    return (THREE_PHI2["point"] - THREE_PHI2["curve"]) % 2 != 0


# ------------------------------------------------------------------ 3. twisted massless states

SCALE = 6  # E8 vectors stored as integer multiples of 1/6 (shifts are in Z/3)


@lru_cache(maxsize=1)
def e8_vectors(maxnorm: int = 6) -> tuple[tuple[int, ...], ...]:
    """E8 lattice vectors (even coordinate system) of norm <= maxnorm, scaled by 6."""
    out = []
    for v in itertools.product(range(-2, 3), repeat=8):
        if sum(v) % 2 == 0 and sum(x * x for x in v) <= maxnorm:
            out.append(tuple(SCALE * x for x in v))
    for v in itertools.product((-3, -1, 1, 3), repeat=8):
        if (sum(v) // 2) % 2 == 0 and sum(x * x for x in v) <= 4 * maxnorm:
            out.append(tuple(3 * x for x in v))
    return tuple(out)


def _shift(exps: tuple[int, ...]) -> tuple[int, ...]:
    e = list(exps)
    e[-1] -= sum(e)
    return tuple([2 * x for x in e] + [0] * (8 - len(e)))  # e/3 in units of 1/6


@lru_cache(maxsize=8)
def family_weights(n: int) -> tuple[frozenset, frozenset]:
    """Weights of the commutant G (E6, SO(10), SU(5)) paired with the fundamental of SU(n)."""
    fam, anti = set(), set()
    mu = tuple([SCALE * n - SCALE] + [-SCALE] * (n - 1))  # n * (e1 - (1/n)(1,..,1)), scaled
    for r in e8_vectors():
        if sum(x * x for x in r) != 2 * SCALE * SCALE:
            continue
        s = sum(r[:n])
        proj = tuple(n * x - s for x in r[:n])
        g = (s,) + tuple(n * x for x in r[n:])
        if proj == mu:
            fam.add(g)
        elif proj == tuple(-x for x in mu):
            anti.add(g)
    return frozenset(fam), frozenset(anti)


def _states(exps: tuple[int, ...], norms36: set[int]):
    v = _shift(exps)
    for p in e8_vectors():
        big = tuple(a + b for a, b in zip(p, v, strict=True))
        nn = sum(x * x for x in big)
        if nn in norms36:
            yield big, nn


def point_families(exps: tuple[int, ...]) -> F:
    """(#R - #Rbar)/dim R among the massless theta-twisted states at a C^3/Z3 point (no hidden
    shift). Left: P^2/2 + N = 2/3; oscillator multiplicities 1, 3, 9 at N = 0, 1/3, 2/3."""
    n = len(exps)
    fam, anti = family_weights(n)
    osc = {0: 1, 1: 3, 2: 9}  # key: 3N
    tot = 0
    for big, nn in _states(exps, {48, 24, 0}):  # P^2 = 4/3, 2/3, 0 (times 36)
        three_n = 2 - nn // 24  # 3N = 2 - 3 P^2 / 2, P^2 = nn/36
        s = sum(big[:n])
        g = (s,) + tuple(n * x for x in big[n:])
        tot += osc[three_n] * ((g in fam) - (g in anti))
    return F(tot, len(fam))


# curve oscillators: (3N, N-plane charge) for the two twisted planes (N with 2/3, E with 1/3)
CURVE_OSC = [(0, 0), (1, -1), (1, 0), (2, 1), (2, 0), (2, -2), (2, -1), (2, 0)]


def curve_flux_term(exps: tuple[int, ...], degrees: tuple[int, ...]) -> dict[str, F]:
    """Along a fixed curve: theta-twisted states with P^2/2 + N = 7/9. Returns the flux-weighted
    count A = sum sign (P . D), the N-oscillator charge sum B and the plain count C (all / dim R).
    The localised families of the curve are -A + (B, C terms); B = C = 0 in all SU(3) cases."""
    n = len(exps)
    fam, anti = family_weights(n)
    a = b = c = 0
    for big, nn in _states(exps, {56, 32, 8}):  # P^2 = 14/9, 8/9, 2/9 (times 36)
        three_n = (56 - nn) // 24  # 3N = 3 (7/9 - P^2/2), P^2 = nn/36
        s = sum(big[:n])
        g = (s,) + tuple(n * x for x in big[n:])
        sg = (g in fam) - (g in anti)
        if not sg:
            continue
        flux = F(sum(x * d for x, d in zip(big[:n], degrees, strict=True)), SCALE)
        for t, q in CURVE_OSC:
            if t == three_n:
                a += sg * flux
                b += sg * q
                c += sg
    d = len(fam)
    return {"A": F(a) / d, "B": F(b, d), "C": F(c, d)}


def su3_families(es, a, b) -> dict[str, object]:
    """Bulk singlets s, triplets delta and families s + 3 delta for SU(3) local data."""
    pts, cur = su3_local(es, a, b)
    s = untwisted_index(pts, cur)
    n_pts = sum(point_families((e, e, e)) for e in es)
    n_c0 = -curve_flux_term((0, 1, 2), a)["A"]
    n_c1 = -curve_flux_term((0, 1, 2), b)["A"]
    delta = n_pts + n_c0 + n_c1
    return {"s": s, "delta": delta, "families": s + 3 * delta}


# ------------------------------------------------------------------ 4. asymmetric orbifold gap


def twisted_ground_group(k: int):
    """A_k = K/(1 - sigma^k)Gamma on the Narain lattice of R1242: returns (K basis columns,
    relation matrix R with (1 - theta)Gamma = K R)."""
    from strings4d.front_b5 import identity, integer_kernel, mukai_and_narain

    gram, sig = mukai_and_narain()["narain"]
    n = len(gram)
    s = sp.Matrix(sig)
    th = s**k
    inv = integer_kernel([[int(th[i, j]) - int(i == j) for j in range(n)] for i in range(n)])
    kb = integer_kernel([list(r) for r in (sp.Matrix(inv) * sp.Matrix(gram)).tolist()]) if inv \
        else identity(n)
    kmat = sp.Matrix(kb).T
    rel = kmat.gauss_jordan_solve(sp.eye(n) - th)[0]
    assert all(x.is_integer for x in rel)
    return kmat, rel, s


def _rank_mod(rows: list[list[int]], p: int = 3) -> int:
    m = [[x % p for x in r] for r in rows]
    rk = 0
    for c in range(len(m[0]) if m else 0):
        piv = next((i for i in range(rk, len(m)) if m[i][c]), None)
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        inv = pow(m[rk][c], -1, p)
        m[rk] = [x * inv % p for x in m[rk]]
        for i in range(len(m)):
            if i != rk and m[i][c]:
                f = m[i][c]
                m[i] = [(x - f * y) % p for x, y in zip(m[i], m[rk], strict=True)]
        rk += 1
    return rk


def _kernel_mod(a: list[list[int]], p: int = 3) -> list[list[int]]:
    rows, cols = len(a), len(a[0])
    m = [[x % p for x in r] for r in a]
    piv: list[int] = []
    rk = 0
    for c in range(cols):
        pr = next((i for i in range(rk, rows) if m[i][c]), None)
        if pr is None:
            continue
        m[rk], m[pr] = m[pr], m[rk]
        inv = pow(m[rk][c], -1, p)
        m[rk] = [x * inv % p for x in m[rk]]
        for i in range(rows):
            if i != rk and m[i][c]:
                f = m[i][c]
                m[i] = [(x - f * y) % p for x, y in zip(m[i], m[rk], strict=True)]
        piv.append(c)
        rk += 1
    out = []
    for f in (c for c in range(cols) if c not in piv):
        x = [0] * cols
        x[f] = 1
        for i, c in enumerate(piv):
            x[c] = (-m[i][f]) % p
        out.append(x)
    return out


def fixed_rank_mod3(k: int, b: int) -> tuple[int, int]:
    """(rank of A_k over F_3, rank of its sigma^b-fixed subgroup). Valid because 3 A_k = 0."""
    kmat, rel, s = twisted_ground_group(k)
    r = kmat.shape[1]
    t = kmat.gauss_jordan_solve((s**b) * kmat)[0]
    gens = [[int(rel[i, j]) for i in range(r)] for j in range(rel.shape[1])]
    dim_l = _rank_mod(gens)
    tm = [[int(t[i, j]) - int(i == j) for j in range(r)] for i in range(r)]
    big = [tm[i] + [-gens[j][i] for j in range(len(gens))] for i in range(r)]
    xs = [v[:r] for v in _kernel_mod(big)]
    return r - dim_l, (_rank_mod(xs) if xs else 0) - dim_l
