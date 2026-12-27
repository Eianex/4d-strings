# ruff: noqa: E501
r"""One object for the space side and the matter side of a heterotic string? (task origin-5)

D flat dimensions, n = D/2 - 1 transverse space planes, k = (10 - D)/2 right internal planes, n + k = 4.
Space algebra of the bosonic string map: D_(n+4) = SO(D + 6) at level 1, class map (0, v, s, c) -> (v, 0, -s, -c).
space_table()     modular check of the map, and what a unit of spacetime supersymmetry makes of D_(n+4)
exchange_models() strings with the space algebra copied on the matter side (twist on one side = shift on the other), D = 8, 6, 4
euler(v)          Euler number of the cyclic orbifold of T^2k with twist v, to compare with the net numbers
sums(charges)     charge sums of degree 1, 3, 5, 7: first non-zero one of a spinor of SO(2r) and of a Standard Model family
sides(name)       simple factors and levels of the matter side of M1, T3 and SU(3)^7, after and before the twist
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
import math
from fractions import Fraction as Fr

import numpy as np
import origin4_planes as pl
from origin_review_strings import Model, factors, group, law_residual

A1xE = {(8, 240): "E8", (7, 126): "E7", (6, 72): "E6", (5, 40): "SO(10)"}


# ---------------------------------------------------------------- 1. the space side
def d_matrices(n):
    """S and T of SO(2n) level 1 on the classes (0, v, s, c)."""
    z = (-1j) ** n
    s = 0.5 * np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, z, -z], [1, -1, -z, z]])
    h = np.array([0, 0.5, n / 8, n / 8]) - n / 24
    return s, np.diag(np.exp(2j * np.pi * h))


def map_error(n):
    """Failure of P M_n P^-1 = M_(n+4) for S and for T (T up to one common phase, supplied by E8 and the ghosts)."""
    p = np.array([[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, -1, 0], [0, 0, 0, -1]])
    (s0, t0), (s1, t1) = d_matrices(n), d_matrices(n + 4)
    a, b = p @ t0 @ p.T, t1
    phase = b[0, 0] / a[0, 0]
    return np.abs(p @ s0 @ p.T - s1).max() + np.abs(phase * a - b).max(), phase


def conjugation_swaps_hands(n):
    """S^2 = charge conjugation: True if it exchanges s and c in SO(2n)."""
    s, _ = d_matrices(n)
    c = np.round((s @ s).real).astype(int)
    return bool(c[2, 3])


def enhanced(k):
    """Roots of D_(8-k) plus one free direction, with the supercharges added: spectral flow by m/2 units has charge m sqrt(k)/2.
    m odd goes with a spinor of D_(8-k) (chirality (m+1)/2 mod 2 combined with k), m = 2 mod 4 with the class of the internal parity k."""
    r = 8 - k
    vecs = []
    base = {0: [np.zeros(r)], 1: [], 2: [], 3: []}  # 0, v, s, c
    for i in range(r):
        for a in (1, -1):
            base[1].append(a * np.eye(r)[i])
        for j in range(i):
            base[0] += [a * np.eye(r)[i] + b * np.eye(r)[j] for a in (1, -1) for b in (1, -1)]
    for e in itertools.product((0.5, -0.5), repeat=r):
        base[2 + (e.count(-0.5) % 2)].append(np.array(e))
    if k == 0:  # no internal direction: the supercharge is the spinor itself
        return np.array([v for v in base[0] + base[2] if v @ v > 0.1])
    # simple current J = (s, sqrt(k)/2); its multiples: m J, spinor class of SO(2r): cyclic of order 4 for r odd, 2 for r even
    cls = {0: 0, 1: 2, 2: 1 if r % 2 else 0, 3: 3 if r % 2 else 2}
    for m in range(-8, 9):
        q = m * math.sqrt(k) / 2
        if q * q > 2 + 1e-9:
            continue
        for v in base[cls[m % 4]]:
            if abs(v @ v + q * q - 2) < 1e-9:
                vecs.append(np.r_[v, q])
    return np.array(vecs)


def is_complex(roots):
    """True if -1 is not in the Weyl group, i.e. some representation differs from its conjugate (simple, simply laced)."""
    rng = np.random.default_rng(0)
    x = rng.normal(size=roots.shape[1])
    b = np.linalg.svd(roots)[2][: np.linalg.matrix_rank(roots)]
    x = b.T @ (b @ x)
    y = -x
    while True:  # bring -x to the chamber of x
        neg = [r for r in roots if r @ x > 0 and r @ y < -1e-12]
        if not neg:
            return np.abs(y - x).max() > 1e-9
        y = y - (neg[0] @ y) * neg[0]


def space_table():
    out = []
    for D in (10, 8, 6, 4, 2):
        n, k = D // 2 - 1, (10 - D) // 2
        r = enhanced(k)
        rank = int(np.linalg.matrix_rank(r))
        g = np.abs(r @ r.T)
        assert (np.linalg.matrix_power((g > 0.5).astype(float), 8) > 0).all()  # one simple factor
        out.append((D, f"SO({D + 6})", conjugation_swaps_hands(n + 4), A1xE[rank, len(r)], bool(is_complex(r))))
    return out


# ---------------------------------------------------------------- 2. matter side = copy of the space side
def exchange_model(m):
    return Model({1: [4], 2: [1, -1], 3: [1, 1, -2]}[m] + [0] * (16 - m), m)


def exchange_row(m):
    """(D, group, net number of spinors of SO(D + 6) per space polarisation, number per hand, tachyons, relative law residual)."""
    M = exchange_model(m)
    net = [0, 0]
    pol = 2 ** (3 - m)  # components of one Weyl fermion of definite hand: 4, 2, 1
    dim = 2 ** (7 - m)
    for (P, chi), num in M.both().items():
        tail = P[m:8]
        if all(abs(t) % 6 == 3 for t in tail):
            hand = np.prod(np.sign(tail))
            if hand > 0:
                net[chi < 0] += num
    a, b = (Fr(x, pol * dim) for x in net)
    if m == 2:  # one real class only: number of 56 of E7 in half-hypermultiplets (the other class of SO(12) belongs to the gauginos)
        other = sum(c for (P, chi), c in M.both().items() if all(abs(t) % 6 == 3 for t in P[m:8]) and np.prod(np.sign(P[m:8])) < 0)
        a, b = Fr(other, pol * dim), Fr(0)
    r, s = law_residual(M)
    return M.D, group(factors(M.roots(), 3)), a - b, (a, b), M.tachyons(), abs(r) / s if s > 1e-9 else 0.0


def euler(v):
    """Orbifold Euler number of T^2k / <diag e(v)>: 1/N sum over pairs of the common fixed points (0 when a plane is left fixed)."""
    N = math.lcm(*(Fr(x).denominator for x in v))
    tot = 0.0
    for a in range(N):
        for b in range(N):
            g = math.gcd(math.gcd(a, b), N)
            tot += math.prod(4 * math.sin(math.pi * float(x * g)) ** 2 for x in v)
    return round(tot / N, 6)


TWISTS = {"Z3": (1, 1, -2, 3), "Z4": (1, 1, -2, 4), "Z6-I": (1, 1, -2, 6), "Z6-II": (1, 2, -3, 6), "Z7": (1, 2, -3, 7), "Z8-I": (1, 2, -3, 8), "Z12-I": (1, 4, -5, 12)}


def gepner_three(extra=()):
    """Net number of the (2,2) model x^3 + sum_i (y_i^3 + y_i z_i^3), c = 1 + 3 * 8/3 = 9 (minimal models 1, 16E, 16E, 16E), divided by the
    order 9 phase j = e(charge) and by the extra generators, each (p, x, (a1, a2, a3)): cyclic shift p of the three pairs, then phases e(x/3) on x,
    e(-a_i/3) on y_i, e(a_i/9) on z_i.  Euler number = 1/|G| sum over commuting pairs of prod (1 - 1/q) over the common fixed directions."""
    def mul(g, h):  # (g h): apply h first
        p, x, a = g
        q, u, b = h
        return (p + q) % 3, (x + u) % 3, tuple((a[i] + b[(i + p) % 3]) % 9 for i in range(3))
    one = (0, 0, (0, 0, 0))
    grp, todo = {one}, [one]
    gens = [(0, 1, (2, 2, 2)), *extra]  # q = 1/3 for x, y (-2/3 = 1/3), 2/9 for z
    while todo:
        g = todo.pop()
        for h in gens:
            t = mul(h, g)
            if t not in grp:
                grp.add(t)
                todo.append(t)
    def mats(g):
        p, x, a = g
        out = [np.array([[np.exp(2j * np.pi * x / 3)]])]
        for f in (-3, 1):
            m = np.zeros((3, 3), complex)
            for i in range(3):
                m[i, (i + p) % 3] = np.exp(2j * np.pi * f * a[i] / 9)
            out.append(m)
        return out
    mt = {g: mats(g) for g in grp}
    tot = 0
    for g in grp:
        assert abs(np.prod([np.linalg.det(m) for m in mt[g]]) - 1) < 1e-9  # integral charges
        for h in grp:
            if mul(g, h) != mul(h, g):
                continue
            t = 1.0
            for q, a, b in zip((1 / 3, 1 / 3, 2 / 9), mt[g], mt[h], strict=True):
                n = len(a)
                fixed = n - np.linalg.matrix_rank(np.vstack([a - np.eye(n), b - np.eye(n)]), tol=1e-9)
                t *= (1 - 1 / q) ** fixed
            tot += t
    return len(grp), round(tot / len(grp), 6) / 2


CYCLE, PHASE = (1, 0, (0, 0, 0)), (0, 0, (0, 3, 6))


# ---------------------------------------------------------------- 3. charge sums
def sums(charges, top=9):
    """{odd degree: sum of charge^degree} for one hand; charges are exact numbers with multiplicity."""
    return {d: sum(Fr(q) ** d for q in charges) for d in range(1, top + 1, 2)}


def spinor(r, seed=0):
    """Charges of one spinor of SO(2r) under a generic Cartan direction, and the product of its r components."""
    x = [Fr(int(t), 7) for t in np.random.default_rng(seed).integers(1, 30, r)]
    return [sum(s * a for s, a in zip(e, x, strict=True)) / 2 for e in itertools.product((1, -1), repeat=r) if e.count(-1) % 2 == 0], math.prod(x)


def family(seed=0, nu=False):
    """Charges of one left-handed Standard Model family under a generic direction (colour a, b, -a-b; weak w; Y; B - L if nu)."""
    a, b, w, y = [Fr(int(t), 11) for t in np.random.default_rng(seed).integers(1, 40, 4)]
    col = (a, b, -a - b)
    out = [c + s * w + y / 6 for c in col for s in (1, -1)]
    out += [-c - 2 * y / 3 for c in col] + [-c + y / 3 for c in col] + [s * w - y / 2 for s in (1, -1)] + [y]
    five = (a - y / 3, b - y / 3, -a - b - y / 3, w + y / 2, -w + y / 2)  # the five planes of SO(10)
    return out, math.prod(five)


# ---------------------------------------------------------------- 4. the matter side of our models
def simple_factors(alg, g0, seed=1):
    """(rank, [(rank, number of roots, level)]) of the subalgebra spanned by the columns of g0 inside a level 1 simply laced algebra."""
    rng = np.random.default_rng(seed)
    form = np.zeros((alg.n, alg.n))
    form[: alg.rank, : alg.rank] = np.eye(alg.rank)
    for i, a in enumerate(alg.R):
        form[alg.rank + i, alg.rank + alg.ix[tuple(-a)]] = alg.eps(a, -a)
    x = g0 @ (rng.normal(size=g0.shape[1]) + 1j * rng.normal(size=g0.shape[1]))
    m = g0.conj().T @ alg.ad(x + alg.dag(x)) @ g0
    w, v = np.linalg.eig(m)
    cart = []
    for c in (g0 @ pl.null(m, 1e-7)).T:  # hermitian basis of the Cartan algebra, orthonormal for the invariant form
        for y in (c + alg.dag(c), 1j * (c - alg.dag(c))):
            for h in cart:
                y = y - (h @ form @ y).real * h
            q = (y @ form @ y).real
            if q > 1e-9:
                cart.append(y / q**0.5)
    ads = [g0.conj().T @ alg.ad(h) @ g0 for h in cart]
    r = np.array([[(np.vdot(v[:, j], a @ v[:, j])).real for a in ads] for j in range(len(w)) if abs(w[j]) > 1e-7])
    g = r @ r.T
    left, out = set(range(len(r))), []
    while left:
        comp, todo = set(), [min(left)]
        while todo:
            i = todo.pop()
            if i not in comp:
                comp.add(i)
                todo += [j for j in left if abs(g[i, j]) > 1e-6]
        left -= comp
        ix = sorted(comp)
        out.append((int(np.linalg.matrix_rank(r[ix], tol=1e-6)), len(ix), round(2 / max(g[i, i] for i in ix), 6)))
    return len(cart), sorted(out, reverse=True)


def sides(name):
    alg, maps, _, _ = pl.MODELS[name]()
    after = simple_factors(alg, pl.eigenspace(maps, [0] * len(maps)))
    return after, simple_factors(alg, np.eye(alg.n, dtype=complex))


def holds_space_algebra(facs):
    """Is there a factor with SO(10) at level 1 inside?  Only SO(2r), r >= 5, E6, E7, E8 at level 1: inside SU(N) an SO(10) has level 2 or more."""
    return any(lev == 1 and ((r >= 5 and n == 2 * r * (r - 1)) or (r, n) in A1xE) for r, n, lev in facs)


if __name__ == "__main__":
    print("map error, n = 0..4:", [f"{map_error(n)[0]:.1e}" for n in range(5)])
    print("D, space algebra, conjugation changes the hand, with supersymmetry, has complex representations")
    for row in space_table():
        print("  ", row)
    print("copy of the space side: D, group, net spinors, by hand, tachyons, law")
    for m in (1, 2, 3):
        print("  ", exchange_row(m))
    print("Euler numbers: T2/Z3", euler([Fr(1, 3)]), " T4/ZN", [euler([Fr(1, N), Fr(-1, N)]) for N in (2, 3, 4, 6)])
    print("  T6, half of it:", {k: euler([Fr(x, v[3]) for x in v[:3]]) / 2 for k, v in TWISTS.items()})
    print("  (1, 16E, 16E, 16E), (order, half the Euler number):", [gepner_three(e) for e in ((), (CYCLE,), (PHASE,), (CYCLE, PHASE))])
    for r in (4, 5, 6, 7):
        q, p = spinor(r)
        s = sums(q)
        print(f"spinor of SO({2 * r}):", {d: float(x) for d, x in s.items()}, "r!/2 x product =", float(math.factorial(r) * p / 2))
    q, p = family()
    print("family:", {d: float(x) for d, x in sums(q).items()}, "5!/2 x product =", float(60 * p))
    for name in ("M1", "T3", "SU(3)^7"):
        a, b = sides(name)
        print(name, "after", a, holds_space_algebra(a[1]), "| before", b, holds_space_algebra(b[1]))
