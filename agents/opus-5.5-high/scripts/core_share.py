# ruff: noqa: E501, E741
r"""What is divided when 24 is divided by the ways to close the string  (report core-share.md)

vibration : by exact fractions, the lowest energy of one vibration averaged over the ways to close: -1/24 if the operation leaves it still, 0 if it turns it
planes    : which numbers of planes turned by a half, by a third and by both put every turned class at zero
bill      : 1/24, 1/48, 1/72, 1/144 as the share of one still direction in each class of closed strings
gas       : at any temperature, mean of log(count with phases) over the ways = that of the D - 2 still vibrations; failures = shapes where the count vanishes
forces    : numbers of forces and of zero-energy left states in the 705 stored classes of core-m50, against what the balance gives
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_share.py [vibration|planes|bill|gas|forces|least|spectra]
"""
import itertools
import math
import sys
from collections import Counter
from fractions import Fraction as Q

import numpy as np

gcd = math.gcd


def ways(n):
    """pairs (a, b) modulo n that a single closed torus can have, one of each pair (a, b), (-a, -b); a = power on going round the string"""
    out = set()
    for a, b in itertools.product(range(n), repeat=2):
        if gcd(gcd(a, b), n) == 1:
            out.add(min((a, b), (-a % n, -b % n)))
    return sorted(out)


def psi(n):
    out = Q(n)
    for p in range(2, n + 1):
        if n % p == 0 and all(p % d for d in range(2, p)):
            out *= 1 + Q(1, p)
    return int(out)


def line(x):
    """lowest energy of one vibration turned by a fraction x (half of the plane)"""
    x = Q(x) % 1
    return Q(-1, 24) + x * (1 - x) / 4


def vibration():
    print("order: ways; mean over the ways of the lowest energy of a vibration turned k/N by the operation, k = 0 .. N/2")
    for n in range(1, 37):
        w = ways(n)
        mean = [sum(line(Q(a * k, n)) for a, _ in w) / len(w) for k in range(n // 2 + 1)]
        assert mean[0] == Q(-1, 24) and not any(mean[1:])
        if n <= 12:
            assert len(w) == (psi(n) if n < 3 else psi(n) * sum(gcd(k, n) == 1 for k in range(n)) // 2)
            print(f"  {n}: {len(w)} pairs, psi {psi(n)}, means", [str(x) for x in mean])
    print("checked to order 36: -1/24 if still, 0 if turned, for every turn")
    for p in (2, 3, 5, 7):
        print(f"  prime {p}: a plane turned costs on average {Q(1, 12) + Q(1, 12 * p)} above -1/12 in a turned class; planes needed to reach zero: {1 / (Q(1, 12) + Q(1, 12 * p))} of 12, still {12 - 12 * Q(p, p + 1)}")


def planes():
    """12 left planes: s by a half (sign class), t by a third, o by both, rest still; lowest energies of the three turned classes"""
    e = lambda x: 2 * line(x)  # noqa: E731
    sol, bal = [], 0
    for h, t, b in itertools.product(range(13), repeat=3):           # planes turned only by the half, only by the third, by both
        r = 12 - h - t - b
        if r < 0:
            continue
        E1 = r * e(0) + h * e(Q(1, 2)) + t * e(Q(1, 3)) + b * e(Q(5, 6))
        E2 = (r + h) * e(0) + (t + b) * e(Q(1, 3))
        E3 = (r + t) * e(0) + (h + b) * e(Q(1, 2))
        assert 6 * E1 + 3 * E2 + 2 * E3 - 1 == -r                     # the balance: 12 ways x r planes x 1/12
        bal += 1
        if min(E1, E2, E3) >= 0:
            sol.append((h, t, b, r, str(E1), str(E2), str(E3)))
    print("balance 6 E(both) + 3 E(third) + 2 E(half) - 1 = - (still planes): true for", bal, "divisions of 12 planes")
    print("divisions with no turned class below zero (only half, only third, both, still; energies):", sol)
    print("the sign already in both E8 (8 planes), torus by thirds (3 planes), K charge planes also by thirds:")
    for K in range(9):
        E1 = e(0) + 3 * e(Q(1, 3)) + (8 - K) * e(Q(1, 2)) + K * e(Q(5, 6))
        E2 = (9 - K) * e(0) + (3 + K) * e(Q(1, 3))
        print(f"  K = {K}: E(both) {E1}, E(third) {E2}, 2 E(both) + E(third) = {2 * E1 + E2}, levels match {(6 * E1).denominator == 1}")


def bill():
    """share of one still direction in every class of closed strings, divided by the order; the class is a = power on going round"""
    for n, name in ((1, "step 1"), (2, "step 2"), (6, "step 3")):
        c = Counter(gcd(a, n) for a, b in ways(n))
        tot = sum(Q(k, 24 * n) for k in c.values())
        print(f"{name}: order {n}, ways {sum(c.values())}")
        for g, k in sorted(c.items()):
            print(f"    class g^{g % n}: {k} ways, one still direction costs {Q(k, 24)}; divided by {n}: {Q(k, 24 * n)}")
        print(f"    unturned depth 1 / {n} = {Q(1, n)}; divided by {tot} = {Q(1, n) / tot} directions")


# ------------------------------------------------------------------ the same balance at any temperature
def eta(t):
    import core_zero as Z
    return Z.eta(t)


def coset(n):
    import core_tension as T
    return T.coset(n)


def th(t, v, half, alt):
    n = np.arange(-40, 41)
    x = n + half
    return np.exp(1j * np.pi * np.multiply.outer(t, x**2) + 2j * np.pi * v * x) @ ((-1.)**(alt * n))


def e8(t, v):
    return sum(np.prod([th(t, x, h, a) for x in v], 0) for h in (0, .5) for a in (0, 1)) / 2


def e6(t):
    """theta of E6 from three A2: a^3 + 2 c^3 with c = theta of the shifted A2"""
    n = np.arange(-60, 61)
    x, y = np.meshgrid(n, n)
    k = (x * x + x * y + y * y).ravel()
    k = k[k < 900]
    a = np.exp(2j * np.pi * np.multiply.outer(t, k)).sum(-1)
    c = 3 * eta(3 * t)**3 / eta(t)
    return a**3 + 2 * c**3


Y = np.array([-2, -2, -2, 3, 3, 0, 0, 0]) / 6


def left(name):
    """count of left states with g inserted (only the space vibrations as free ones), order, D - 2"""
    import core_m50 as M
    third = lambda t: (eta(t) / eta(3 * t))**3  # noqa: E731
    X = M.V
    half = np.array([1., 0, 0, 0, 0, 0, 0, 0])
    return {
        "bosonic string, D = 26": (1, 24, lambda t: eta(t)**-24.),
        "E8 x E8, D = 10, no operation": (1, 8, lambda t: e8(t, 0 * Y)**2 / eta(t)**24),
        "SO(16) x SO(16), D = 10": (2, 8, lambda t: e8(t, half)**2 / eta(t)**24),
        "M50, D = 4": (6, 2, lambda t: e8(t, X[0]) * e8(t, X[1]) / eta(t)**18 * third(t)),
        "exp(2 pi i Y) string, D = 4": (6, 2, lambda t: e8(t, Y)**2 * e6(t) / eta(t)**24),
    }[name]


def images(f, n, s, t):
    """|count| in each way to close, without the factor of the still directions' momentum: list over the ways of (width, |F(way)|)"""
    out = []
    for a, b, c, d in coset(n):
        u = (a * t + b) / (c * t + d)
        out.append((gcd(c, n), np.abs(f(u)) * np.abs(c * t + d)**(s / 2)))
    return out


def gas():
    t = np.array([.13 + .95j, -.31 + 1.2j, .02 + 1.05j, .45 + .92j, 1j * 1.3, .5 + .8661j])
    for name in ("bosonic string, D = 26", "E8 x E8, D = 10, no operation", "SO(16) x SO(16), D = 10", "M50, D = 4", "exp(2 pi i Y) string, D = 4"):
        n, s, f = left(name)
        im = images(f, n, s, t)
        w = len(im)
        gm = np.exp(sum(np.log(x) for _, x in im) / w) * np.abs(eta(t))**s
        print(f"{name}: {w} ways; geometric mean over the ways x |eta|^(D - 2), at six tori: {np.round(gm, 8)}")
        # lowest energies: slope of log|F| along tau2 in every way
        y = np.array([4., 5.])
        sl = Counter()
        for g, x in images(f, n, s, 1j * y + .0):
            sl[g, round(float(-np.log(x[1] / x[0]) / (2 * np.pi)), 3)] += 1
        print("     (class, first surviving energy per unit of this torus): ways", dict(sorted(sl.items())))
    # where the count of the exp(2 pi i Y) string vanishes: product over the ways as a polynomial of j
    n, s, f = left("exp(2 pi i Y) string, D = 4")
    rng = np.random.default_rng(3)
    t = rng.uniform(-.45, .45, 40) + 1j * rng.uniform(.95, 1.25, 40)
    j = 1728 * e4(t)**3 / (e4(t)**3 - e6m(t)**2)
    p = np.ones(len(t), complex)
    for a, b, c, d in coset(n):
        p = p * f((a * t + b) / (c * t + d)) * (c * t + d)**(s / 2)
    p = (p * eta(t)**(s * len(coset(n))))
    A = (j[:, None] / 1728)**np.arange(4)
    x, *_ = np.linalg.lstsq(A, p, rcond=None)
    print(f"     product over the ways: polynomial of degree 3 in j, misfit {np.abs(A @ x - p).max() / np.abs(p).max():.1e}; divided by its first coefficient, in j/1728:", np.round(x / x[3], 9), "= (j/1728 - 1/4)^3")
    from scipy.optimize import brentq
    a = brentq(lambda a: (1728 * e4(np.exp(1j * a))**3 / (e4(np.exp(1j * a))**3 - e6m(np.exp(1j * a))**2)).real - 432, np.pi / 2, 2 * np.pi / 3)
    print("     j = 432 at tau = exp(i a) with a / pi =", a / np.pi, "; |count| over the ways there:", [float(np.round(x[0], 8)) for _, x in images(f, n, s, np.array([np.exp(1j * a)]))])


def sig(k, n):
    return sum(d**k for d in range(1, n + 1) if n % d == 0)


def e4(t):
    return 1 + 240 * sum(sig(3, n) * np.exp(2j * np.pi * n * t) for n in range(1, 40))


def e6m(t):
    return 1 - 504 * sum(sig(5, n) * np.exp(2j * np.pi * n * t) for n in range(1, 40))


# ------------------------------------------------------------------ forces and matter in the stored list
def forces():
    import core_m50 as M
    import core_one as C
    # step 2
    print("step 2, SO(16) x SO(16): forces", (504 - 8) // 2 - 8, "expected; states of the sign class at zero energy (expected 2^8 = 256):", end=" ")
    v = 3 * M.V                                                        # the pure sign of M50
    print(len(C.left_vectors(v, 1, 2.)), "; forces kept by the pure sign:", int((np.abs(M.R16 @ v.ravel() - np.round(M.R16 @ v.ravel())) < 1e-6).sum()) + 16)
    orb, prs = M.lines()
    out = Counter()
    for i, j in prs:
        w = M.V + np.array([orb[i][0], orb[j][0]]) / 3
        fl = M.floors([w])
        e = tuple(str(Q(x + 0.).limit_denominator(6)) for x in fl.values())
        z = M.R16 @ w.ravel()
        F = int((np.abs(z - np.round(z)) < 1e-6).sum()) + 16
        tr = [round(float(np.cos(2 * np.pi * k * z).sum()), 3) + 24 - 9 * (k % 3 > 0) for k in (1, 2)]     # first left level: roots + 16 + 8 oscillators
        n = [len(C.left_vectors(w, k, 4 / 3)) if min(M.norm8(k * w[0]) + M.norm8(k * w[1]), 9) <= 4 / 3 + 1e-6 else 0 for k in (1, 2)]
        out[e, F, *map(float, tr), *n] += 1
    print("lowest left energy of (both, third) | forces kept by the element | trace on the first level of g, g^2 | lattice states at zero energy per fixed point (both, third): classes")
    for k, m in sorted(out.items()):
        print("  ", k, m)
    st = M.spectrum([])
    vec, fer, sca = M.split(st)
    c = Counter()
    for k, _r, _p, m in fer:
        c["fermions", k] += m
    for k, _r, _p, m in sca:
        c["scalars", k] += m
    print("M50: massless Weyl fermions and complex scalars (each scalar counted with its partner) by class:", dict(sorted(c.items())), "; charged force bosons", len(vec))


def least():
    """in the lists of core-tension (E8 x E8 with shifts, torus turned alike): is 'nothing turned below zero' the same as 'fewest forces kept'?"""
    import core_tension as T
    for n in (2, 3, 4, 6, 7, 8, 9):
        cl = T.classes(n)
        for t in {2: [(0, 0, 0)]}.get(n, T.TURN.get(n)):
            fl = [T.floor_left(n, t, k) for k in range(n)]
            v = next(iter(T.lifts(n, t)), ((n, 0, 0), None))[0] if n > 2 else (n, 0, 0)
            need = Q(sum(x * x for x in v), 2 * n * n)
            rows = []
            for i, a in enumerate(cl):
                for b in cl[i:]:
                    lv = Q(int(a[1] @ a[1] + b[1] @ b[1]), 8 * n * n) - need
                    if (n * lv).denominator != 1:
                        continue
                    rows.append((a[3] + b[3] + 16, min(fl[k] + a[2][k] + b[2][k] for k in range(1, n))))
            if not rows:
                print(f"  order {n}, turn {t}: no pair")
                continue
            m = min(r[0] for r in rows)
            good = sorted({r[0] for r in rows if r[1] >= 0})
            bad = min((r[0] for r in rows if r[1] < 0), default=None)
            print(f"  order {n}, turn {t}/{n}: pairs {len(rows)}; fewest forces {m}; with nothing below zero {good}; fewest with something below {bad}")


def spectra():
    """the massless content of every stored class with nothing below zero, against the numbers of the balance"""
    import core_m50 as M
    orb, prs = M.lines()
    out = Counter()
    keep = M.V
    for i, j in prs:
        w = keep + np.array([orb[i][0], orb[j][0]]) / 3
        fl = M.floors([w])
        M.V = w
        try:
            vec, fer, sca = M.split(M.spectrum([]))
        except AssertionError as e:
            out["other phases needed: " + str(e)] += 1
            continue
        finally:
            M.V = keep
        c = Counter()
        for k, *_, m in fer:
            c[k] += m
        out[min(fl.values()) > -1e-6, len(vec) + 16, sum(c.values()), sum(m for *_, m in sca) // 2, tuple(sorted(c.items()))] += 1
    print("(nothing below zero, forces, Weyl fermions, complex scalars without the 9 of the torus, fermions by class): classes")
    for k, m in sorted(out.items(), key=str):
        print("  ", k, m)


if __name__ == "__main__":
    for k in sys.argv[1:] or ["vibration", "planes", "bill", "gas", "forces", "least", "spectra"]:
        print("==", k, flush=True)
        globals()[k]()
