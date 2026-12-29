# ruff: noqa: E501, E741
r"""Which right turns can reach the ceiling, and can stability demand it at step 3?  (report core-rank.md)

both    : torus turned alike on both sides, charges E8 x E8 shifted (rank 16).  Fixed number = (1/N) sum of the traces that every power has when nothing is below zero, minus the 2 of space
right   : only the right side turns, on a root lattice R (rank 22).  Fixed number from the Eisenstein series of weight 3 of the charge lattice, form R + U(N); exact fraction
floors  : lowest right energy in every class, for every turn: where can a left state below zero be a tachyon?
stable  : stored pairs of elements of E8 without spacetime supersymmetry: tachyon free <=> nothing below zero on the left?
every   : with the primes 2 and 3 no turn of three planes has the right side below zero in every class
moduli  : (2,2,2)/6: the 18 pairs without tachyon at any torus size; tachyon somewhere once the continuous Wilson lines are used?
explicit: M50: an explicit point with a tachyon
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_rank.py [name ...]
"""
import itertools
import math
import sys
from collections import Counter
from fractions import Fraction as Q

import core_tension as T
import numpy as np

gcd = math.gcd
TURN = {2: [(0, 0, 0)], **T.TURN, 12: [(1, 4, 5), (1, 5, 6)]}


# ---------------------------------------------------------------- torus turned on both sides
def trace(n, turned, top=1200):
    """mean over the units b of the trace of g^b on the first left level (504 states without operation), g of order n turning the planes 'turned' (v / n), nothing below zero in any turned class.
    Block (0, b) divided by s_b = product of 2 sin(pi b v / n) is one function on the pairs (a, b) (a whole turn counts as its sign); weight k = 2 + (still vibrations)/2 for the series that is 1 at one unturned cusp.
    T_c = - sum_b (s_c / s_b) h(c / b), h(x) = first coefficient of the part with d = x modulo n"""
    k = 6 - sum(v % n != 0 for v in turned)
    if n == 1:
        return 504.
    s = {b: np.prod([2 * np.sin(np.pi * b * v / n) if v % n else np.cos(np.pi * b * v / n) for v in turned]) for b in range(1, n) if gcd(b, n) == 1}
    h = dict.fromkeys(s, 0j)
    for c in range(n, top + 1, n):
        d = np.arange(1, c)
        d = d[np.gcd(d, c) == 1]
        x = np.exp(2j * np.pi * d / c)
        for r in h:
            h[r] += x[d % n == r].sum() / c**k
    v = (-2j * np.pi)**k / math.factorial(k - 1)
    t = [-v * sum(s[c] / s[b] * h[c * pow(b, -1, n) % n] for b in s) for c in s]
    assert max(abs(x.imag) for x in t) < 1e-3
    return sum(x.real for x in t) / len(t)


def both():
    memo = {}
    best = {}
    for ln in open("../data/core_share.txt"):
        if ln.startswith("  order"):
            a = ln.split(";")
            n, t = a[0].split(":")[0].replace("order", "").split(", turn ")
            best[t.strip()] = int(a[1].split()[-1]), "[]" not in a[2]
    for n, L in TURN.items():
        for t in L:
            sp = [(v, "yes" if 0 in p else "no") for v, p in T.lifts(n, t)]
            if not sp:
                continue                                                  # order 2 n on spinors
            v, tr = sp[0][0], []
            for k in range(n):
                m = n // gcd(n, k) if k else 1
                tu = tuple(x * (k // gcd(n, k)) % (2 * m) for x in v) if k else ()
                if (m, tu) not in memo:
                    memo[m, tu] = trace(m, tu)
                tr.append(memo[m, tu])
            f = sum(tr) / n - s_space(t)
            assert min(tr) > -1e3
            print(f"  {t}/{n}: traces {[float(round(x, 3)) for x in tr]}; fixed number {f:.4f}; stored list (fewest forces, reached with nothing below zero): {best.get(f'{t}/{n}')}; lifts, supersymmetry {sp}")


def s_space(t):
    return 8 if not any(t) else 2


# ---------------------------------------------------------------- only the right side turns
def cartan(name):
    k, n = name[0], int(name[1:])
    a = 2 * np.eye(n, dtype=int)
    ed = [(i, i + 1) for i in range(n - 1)]
    if k == "D":
        ed[-1] = (n - 3, n - 1)
    if k == "E":
        ed = [(i, i + 1) for i in range(n - 2)] + [(2, n - 1)]
    for i, j in ed:
        a[i, j] = a[j, i] = -1
    return a


def histogram(g, m):
    """number of x modulo m with x g x / 2 = r modulo m, integers; g even, by summing one variable after the other"""
    n = len(g)
    x = np.array(list(itertools.product(range(m), repeat=n - 3)), dtype=np.int64) if n > 3 else np.zeros((1, 0), dtype=np.int64)
    y = np.array(list(itertools.product(range(m), repeat=min(3, n))), dtype=np.int64)
    if n <= 3:
        return [int(z) for z in np.bincount(((y @ g * y).sum(1) // 2) % m, minlength=m)]
    a, b, c = g[:n - 3, :n - 3], g[:n - 3, n - 3:], g[n - 3:, n - 3:]
    qy = (y @ c * y).sum(1) // 2
    out = np.zeros(m, dtype=np.int64)
    lin = Counter(map(tuple, np.column_stack([(x @ a * x).sum(1) // 2 % m, x @ b % m]).tolist()))
    for (q0, *l), z in lin.items():
        out += z * np.bincount((q0 + y @ np.array(l) + qy) % m, minlength=m)
    return [int(z) for z in out]


def convolve(a, b, m):
    out = [0] * m
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[(i + j) % m] += x * y
    return out


def solutions(R, n, m):
    """x in (R + U(n)) modulo m with q(x) = -1 modulo m"""
    h = [0] * m
    for a, b in itertools.product(range(m), repeat=2):
        h[n * a * b % m] += 1
    for name in R:
        h = convolve(h, histogram(cartan(name), m), m)
    return h[(-1) % m]


def character(D):
    """Kronecker symbol of the negative fundamental discriminant D"""
    table = {-3: (0, 1, -1), -4: (0, 1, 0, -1), -7: (0, 1, 1, -1, 1, -1, -1), -8: (0, 1, 0, 1, 0, -1, 0, -1)}[D]
    return lambda x: table[x % -D]


LVAL = {-3: Q(4, 243), -4: Q(1, 64), -7: Q(32, 2401), -8: Q(3, 256)}     # L(3, chi) = LVAL sqrt(|D|) pi^3 (checked below)


def fixed_right(R, n):
    """forces of a charge lattice of form R + U(n) with no left state below zero.  Weight 3, model lattice of rank 8.
    coefficient = -(2 pi)^3 / 2 / sqrt(det) x product over primes of sum_e p^(-7 e) (p^e N(p^e) - p^(7 + e) N(p^(e - 1)))"""
    det = round(np.prod([np.linalg.det(cartan(r)) for r in R])) * n * n
    D = {3: -3, 27: -3, 12: -3, 4: -4, 16: -4, 7: -7, 8: -8}[det // n**2]
    chi = character(D)
    assert abs(sum(chi(x) / x**3 for x in range(1, 4000)) - float(LVAL[D]) * abs(D)**.5 * math.pi**3) < 1e-6, D
    val = Q(1) / LVAL[D]
    for p in (2, 3, 5, 7):
        if det * 2 % p and p > 3:
            continue
        N, tot, e, last = {0: 1}, Q(1), 0, None
        while last != 0 or e < 2:
            e += 1
            if p**e > {2: 32, 3: 27, 7: 7}[p]:
                assert p == 7, (R, n, p, "no end of the sum")
                break
            N[e] = solutions(R, n, p**e)
            last = Q(p**e * N[e] - p**(7 + e) * N[e - 1], p**(7 * e))
            tot += last
        val *= tot / (1 - Q(chi(p), p**3))
    rad = Q(det * abs(D))
    root = math.isqrt(int(rad))
    assert root * root == rad
    return 4 * val / root - 2


RIGHT = [(("E6",), 3, "(1,1,1)/3"), (("A2", "A2", "A2"), 3, "(1,1,1)/3"), (("D6",), 4, "(1,1,2)/4"), (("D4", "A1", "A1"), 4, "(1,1,2)/4"), (("A3", "A3"), 4, "(1,1,2)/4"),
         (("E6",), 6, "(1,1,2)/6 and its twins (1,2,3)/6, (1,4,5)/12; (7,1,2)/6; (2,2,2)/6"), (("A5", "A1"), 6, "(1,2,3)/6"), (("D4", "A2"), 6, "(1,2,3)/6"), (("A2", "A2", "A2"), 6, "(2,2,2)/6"),
         (("A6",), 7, "(1,2,4)/7"), (("D6",), 8, "(1,2,3)/8"), (("D5", "A1"), 8, "(1,3,4)/8"), (("E6",), 12, "(1,4,5)/12"), (("E6",), 9, "order 9"), (("E6",), 1, "no turn"), (("E6",), 2, "order 2")]


def right():
    print("only the right side turns: rank 22 (all left Cartan forces stay); possible only if the fixed number is at least 22")
    for R, n, name in RIGHT:
        try:
            f = fixed_right(R, n)
            print(f"  {'+'.join(R)}, shift of order {n}, turn {name}: fixed number {f} = {float(f):.3f}")
        except AssertionError as x:
            print("  ", R, n, name, "failed:", x)
    example()


def example():
    """an order 3 string turned only on the right that reaches its number: left lattice A2^12 (ternary Golay words) without one A2, shift rho/3 on nine of the eleven left"""
    G = np.array([[0, 1, 1, 1, 1, 1], [1, 0, 1, 2, 2, 1], [1, 1, 0, 1, 2, 2], [1, 2, 1, 0, 1, 2], [1, 2, 2, 1, 0, 1], [1, 1, 2, 2, 1, 0]])
    words = np.array(list(itertools.product(range(3), repeat=6))) @ np.hstack([np.eye(6, dtype=int), G]) % 3
    assert min((w != 0).sum() for w in words if w.any()) == 6
    w = words[:, 1:]                                                        # classes of L*/roots after removing one A2
    n0 = min(Q(2, 3) * int((x != 0).sum()) for x in w if x.any())
    a = np.array([[2, -1], [-1, 2]]) / 2                                    # by A2: smallest length^2 in class c moved by rho/3
    glue = np.linalg.inv(2 * a)[0]
    pts = np.array(list(itertools.product(range(-3, 4), repeat=2)), float)
    near = [min((x := p + c * glue + np.array([1, 1]) / 3) @ (2 * a) @ x for p in pts) for c in range(3)]
    n1 = min(sum(near[c] for c in x[:9]) + 2 / 3 * (x[9:] != 0).sum() for x in w)
    print(f"  example of order 3: smallest charge length^2 not zero without turn {n0}, in the turned classes {n1:.6f} (below zero means less than 2); forces 22 + 2 x 6 = 34, SU(3)^2 x U(1)^18")


# ---------------------------------------------------------------- the right side
LAT = [v for v in itertools.product(range(-4, 5), repeat=4) if sum(v) % 4 == 2 and len({x % 2 for x in v}) == 1 and all(x % 2 == 0 for x in v)]
SPI = [v for v in itertools.product((-5, -3, -1, 1, 3, 5), repeat=4) if sum(v) % 4 == 0]


def right_energies(n, v, k, top=Q(0)):
    """energies below top of the right side in class k: (energy, boson/fermion); v integer over n, lattice vectors halved"""
    fl = Q(-1, 2) + sum(Q(k * x % n, n) * (1 - Q(k * x % n, n)) / 2 for x in v)
    osc = oscillators(n, v, k, 1)
    out = set()
    w = [Q(0), *(Q(k * x, n) for x in v)]
    near = [round(x) for x in w]
    if sum(near) % 2:                                                     # subtract a vector of the lattice D4
        near[0] += 1
    w = [x - y for x, y in zip(w, near, strict=True)]
    for kind, L in (("scalar", LAT), ("fermion", SPI)):
        for p in L:
            r = sum((Q(a, 2) + x)**2 for a, x in zip(p, w, strict=True)) / 2 + fl
            if r < top:
                out |= {(r + o, kind) for o in osc if r + o < top}
    return out


def oscillators(n, v, k, top):
    """energies up to top of the vibrations in class k (0 included)"""
    step = {Q(k * x % n, n) for x in v} | {Q(-k * x % n, n) for x in v} | {Q(1)}
    step.discard(Q(0))
    out = {Q(0)}
    while True:
        new = out | {a + b for a in out for b in step if a + b <= top}
        if new == out:
            return out
        out = new


def floors():
    for n, L in TURN.items():
        for t in L:
            for v, plus in T.lifts(n, t):
                low = {k: min((e for e, _ in right_energies(n, v, k)), default=None) for k in range(1, n)}
                below = {k: str(x) for k, x in low.items() if x is not None}
                print(f"  {v}/{n}: supersymmetry {0 in plus}; classes {n - 1}, right side below zero in {len(below)}: {below}")


# ---------------------------------------------------------------- pairs without supersymmetry: tachyon <=> below zero?
def left_energies(n, t, k, v, top=Q(0)):
    """energies below top of the left side in class k at zero torus momentum; v = pair of vectors in units 1/(2n)"""
    fl = T.floor_left(n, t, k)
    osc = oscillators(n, t, k, 1)
    sets = []
    for x in v:
        y = T.reduce(k * x, n)
        z = y[None] + n * np.vstack([np.zeros((1, 8), int), T.ROOT, ROOT4])
        q = np.unique((z * z).sum(1))
        sets.append([Q(int(a), 8 * n * n) for a in q if Q(int(a), 8 * n * n) < 1 - 0])
    return {fl + a + b + o for a in sets[0] for b in sets[1] for o in osc if fl + a + b + o < top}


ROOT4 = np.array([v for v in itertools.product((-2, 0, 2), repeat=8) if sum(map(abs, v)) == 8] + [tuple(4 * s * (i == j) for j in range(8)) for i in range(8) for s in (1, -1)]
                 + [v for v in itertools.product((-3, -1, 1, 3), repeat=8) if sum(x * x for x in v) == 16 and sum(v) % 4 == 0])


def pairs(n, v):
    cl = T.classes(n)
    need = Q(sum(x * x for x in v), 2 * n * n)
    for i, a in enumerate(cl):
        for b in cl[i:]:
            if (n * (Q(int(a[1] @ a[1] + b[1] @ b[1]), 8 * n * n) - need)).denominator == 1:
                yield a, b


def stable():
    """classes k prime to n: every level-matched state survives, so a common energy below zero is a tachyon, at any torus size.
    other classes: listed apart (their projection is not used, only 'can' and 'cannot')"""
    for n, t, v in ((6, (2, 2, 2), (2, 2, 2)), (6, (1, 1, 2), (7, 1, 2)), (6, (2, 3, 3), (2, 3, 3)), (4, (2, 2, 2), (2, 2, 2)), (8, (1, 3, 2), (9, 3, 2)), (9, (1, 2, 4), (10, 2, 4))):
        re = {k: {e for e, _ in right_energies(n, v, k)} for k in range(1, n)}
        tab, ex = Counter(), {}
        for a, b in pairs(n, v):
            le = {k: left_energies(n, t, k, (a[1], b[1])) for k in range(1, n // 2 + 1)}
            sure = any(le[k] & re[k] for k in le if gcd(k, n) == 1)
            may = any(le[k] & re[k] for k in le if gcd(k, n) > 1)
            clean = not any(le.values())
            f = a[3] + b[3] + 16
            key = "tachyon in a class of the generator" if sure else "common energy below zero in another class" if may else "none at any torus size", clean
            tab[key] += 1
            ex.setdefault(key, []).append((f, a[0], b[0], {k: str(min(x)) for k, x in le.items() if x}))
        print(f"  turn {v}/{n}: right side below zero in classes", {k: sorted(map(str, x)) for k, x in re.items() if x})
        for (w, c), m in sorted(tab.items()):
            fs = [x[0] for x in ex[w, c]]
            print(f"     tachyon: {w}; nothing below zero on the left {c}: {m} pairs, forces {min(fs)} to {max(fs)}")
            if w.startswith("none"):
                for x in sorted(ex[w, c], key=str)[:70 if n == 6 else 4]:
                    print("          ", x)


# ---------------------------------------------------------------- (2,2,2)/6 with every untwisted modulus
VEC = [tuple(2 * s * (i == j) for j in range(8)) for i in range(8) for s in (1, -1)] + [v for v in itertools.product((-2, 0, 2), repeat=8) if sum(map(abs, v)) == 6]
COS = [v for v in itertools.product((-1, 1), repeat=8) if v.count(-1) % 2 == 1]


def cycles(m):
    """order 3 turn of the 8 charge coordinates of SO(16) with m cycles of three"""
    p = np.eye(8, dtype=int)
    for c in range(m):
        i = 3 * c
        p[i:i + 3, i:i + 3] = np.roll(np.eye(3, dtype=int), 1, 0)
    return p


def still(m, L):
    """smallest squared length of the part that the cycles leave still, over the vectors L (twice the charges)"""
    w = cycles(m)
    x = np.array(L)
    f = x + x @ w + x @ w @ w
    return min(Q(int(a), 36) for a in np.unique((f * f).sum(1)))


def moduli():
    """third on the SO(16) of one E8: r = number of the 8 charge planes turned by 1/3 (vector: w^r, wbar^r, 1^(16 - 2r)); r = 8 comes in two kinds, 8 and 8'.
    With charged moduli on, the same element is m = min(r // 2, 8 - r) cycles of three plus a shift.  Tachyon of the sign class: p^2 = 1, p_R^2 < 1; possible <=> still part of the charge < 2"""
    kinds = [*range(8), 8, -8]
    n = 0
    for i, a in enumerate(kinds):
        for b in kinds[i:]:
            if (abs(a) + abs(b)) % 3:
                continue
            n += 1
            m = [min(abs(r) // 2, 8 - abs(r)) for r in (a, b)]
            s = min(still(m[0], VEC) + still(m[1], COS), still(m[0], COS) + still(m[1], VEC))
            vs = [np.array(shift(r)) for r in (a, b)]
            E = {}
            for k, (h, mult) in {1: (1, 1), 2: (0, 2)}.items():
                e = Q(-1) + 3 * Q(1, 9)
                for x in vs:                                    # units 1/6 of a charge: sign (1,0..), third x/3
                    z = T.reduce(6 * h * np.eye(8, dtype=int)[0] + 2 * mult * x, 3)
                    e += Q(int(z @ z), 2 * 36)
                E[k] = e
            f = sum(r * r + (16 - 2 * r) * (15 - 2 * r) // 2 for r in (abs(a), abs(b)))
            print(f"  planes turned a third {a, b}: forces {f}, cycles {m}; still part of the charge {s}: tachyon somewhere {s < 2}; lowest left energy: sign x third {E[1]}, third {E[2]}; nothing below zero {min(E.values()) >= 0}")
    print("  pairs", n)


def shift(r):
    v = [1] * abs(r) + [0] * (8 - abs(r))
    if abs(r) % 2:
        v[0] = -2
    if r < 0:
        v[-1] = -1
    return v


def explicit():
    """M50 with charged moduli on: charge planes as two cycles of three plus a shift in each E8.  p = (e_1 ; odd spinor ; torus vector of length^2 -2).
    A boost that commutes with the turn lowers p_R^2 at will; checks: same quadratic form, commutes with the turn, start = torus point"""
    r = np.array([[0, -1], [1, -1]])                                        # turn of a hexagonal torus: momentum n, winding m; form 2 n m
    c = cycles(2)
    W = np.zeros((28, 28))
    F = np.eye(28)
    W[:8, :8], W[8:16, 8:16] = c, c
    F[16:, 16:] = 0
    for i in range(3):
        k = 16 + 4 * i
        W[k:k + 2, k:k + 2], W[k + 2:k + 4, k + 2:k + 4] = np.linalg.inv(r).T, r
        F[k:k + 2, k + 2:k + 4] = F[k + 2:k + 4, k:k + 2] = np.eye(2)
    assert np.allclose(W.T @ F @ W, F) and np.allclose(np.linalg.matrix_power(W, 3), np.eye(28))
    g = np.array([[2., -1], [-1, 2]]) / 2                                   # metric of the torus, turned into itself
    M = np.eye(28)                                                          # majorant p_L^2 + p_R^2 at the starting point
    for i in range(3):
        k = 16 + 4 * i
        M[k:k + 2, k:k + 2], M[k + 2:k + 4, k + 2:k + 4] = np.linalg.inv(g), g
    PR = (np.eye(28) - np.linalg.inv(F) @ M) / 2
    assert np.allclose(PR @ PR, PR) and np.allclose(PR @ W, W @ PR) and round(np.trace(PR)) == 6
    p = np.zeros(28)
    p[0] = 1
    p[8:16] = np.array([1, 1, -1, 1, 1, -1, 1, -1]) / 2                      # three minus signs, one in each cycle and one outside
    p[16], p[18] = 1, -1
    sq = lambda x: float(x @ F @ x)   # noqa: E731
    still_ = (p + W @ p + W @ W @ p) / 3
    move = p - still_
    J = (W - W @ W) / 3**.5
    print("  p^2", round(sq(p), 9), " still part", round(sq(still_), 9), " moving part", round(sq(move), 9), " p_R^2 with only the torus", round(-sq(PR @ p), 6))
    lo = PR @ move
    hi = move - lo
    z = hi - lo
    assert abs(sq(move)) < 1e-9 and abs(sq(z)) < 1e-9
    n0 = float(move @ F @ z)
    for lam in (1., .8, .5, .2):
        B = np.eye(28)
        for u in (move, J @ move):                                           # move -> lam move, z -> z / lam, and their images under J
            y = z if u is move else J @ z
            B += (lam - 1) * np.outer(u, F @ y) / n0 + (1 / lam - 1) * np.outer(y, F @ u) / n0
        assert np.allclose(B.T @ F @ B, F) and np.allclose(B @ W, W @ B)
        x = -sq(PR @ B @ p)
        print(f"  boost {lam}: p_R^2 = {x:.4f}, energy of both sides {-.5 + x / 2:+.4f}")
        if x < 1:
            im = np.array([p, W @ p, W @ W @ p])
            assert np.linalg.matrix_rank(im) == 3
    print("  below zero = tachyon; the three images of p are different, so one combination has the phase the operation asks for")


def every():
    """is there a turn of the three planes with the right side below zero in every class?  orders on spinors with the primes 2 and 3, and 15 as control; no lattice condition used"""
    for n in (3, 4, 6, 8, 9, 12, 16, 18, 24, 15):
        tried, good = 0, []
        for t in itertools.combinations_with_replacement(range(1, n // 2 + 1), 3):
            if gcd(gcd(gcd(*t[:2]), t[2]), n) > 2:
                continue
            for v, _ in T.lifts(n, t):
                tried += 1
                if all(right_energies(n, v, k) for k in range(1, n // 2 + 1)):
                    good.append(v)
        print(f"  order {n}: turns {tried}; right side below zero in every class: {good}", flush=True)


if __name__ == "__main__":
    for k in sys.argv[1:] or ["both", "right", "floors", "stable", "moduli", "explicit", "every"]:
        print("==", k, flush=True)
        globals()[k]()
