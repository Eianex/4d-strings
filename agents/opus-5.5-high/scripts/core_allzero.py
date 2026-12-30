"""core-allzero: does 'every turned way starts exactly at zero on the left' (P) give 24/ways and 2 x 3?

Exact fractions except the numerical traces of part `trace`. Seconds. Usage: core_allzero.py > data/core_allzero.txt
"""
# ruff: noqa: E501
from __future__ import annotations

import cmath
import itertools
import math
import random
from collections import Counter
from fractions import Fraction as Fr

import numpy as np

# E8 vectors are stored doubled (integers); norms are given back undoubled.
ROOTS = [r for r in itertools.product((-2, 0, 2), repeat=8) if sum(x * x for x in r) == 8]
ROOTS += [r for r in itertools.product((-1, 1), repeat=8) if r.count(-1) % 2 == 0]
SHELL4 = [r for r in itertools.product((-4, -2, 0, 2, 4), repeat=8)
          if sum(x * x for x in r) == 16 and sum(r) % 4 == 0]
SHELL4 += [r for r in itertools.product((-3, -1, 1, 3), repeat=8)
           if sum(x * x for x in r) == 16 and sum(r) % 4 == 0]
E8 = np.array([(0,) * 8] + ROOTS + SHELL4)
assert len(ROOTS) == 240 and len(SHELL4) == 2160


def scaled(v, m):
    """v (undoubled, denominators dividing m) as integers in units 1/(2m)."""
    w = [Fr(x) * 2 * m for x in v]
    assert all(x.denominator == 1 for x in w)
    return np.array([int(x) for x in w])


def coset(v, m):
    """vectors p = P + v of the coset with small norm: (integers in 1/(2m), norms)."""
    p = E8 * m + scaled(v, m)
    n = (p * p).sum(axis=1)
    return p, n


def low(v, m):
    """smallest norm of the coset v + E8 (v already short, so P up to norm 4 is enough)."""
    return Fr(int(coset(v, m)[1].min()), 4 * m * m)


def reduce(v, m):
    """shortest vector of the coset."""
    v = [Fr(x) for x in v]
    while True:
        p, n = coset(v, m)
        k = int(n.argmin())
        w = [Fr(int(x), 2 * m) for x in p[k]]
        if sum(x * x for x in w) >= sum(x * x for x in v):
            return v
        v = w


def torus(angles):
    """left energy added by the turned planes."""
    return sum((t % 1) * (1 - t % 1) / 2 for t in angles)


def balance():
    print("== balance: 1 = (D-2) x ways/24 + starts above zero of the traces + inner zeros, nothing below zero")
    for name, d, ways, unit in (("none, D=26", 26, 1, "-"), ("none, E8xE8 D=10", 10, 1, "1/3"),
                                ("sign, D=10", 10, 3, "1/2"), ("half turn of two planes, D=6", 6, 3, "1/2"),
                                ("third, D=4", 4, 4, "1/3"), ("order 4, D=4", 4, 6, "1"),
                                ("sign x third, D=4", 4, 12, "1"), ("order 8, D=4", 4, 12, "1"),
                                ("order 9, D=4", 4, 12, "1")):
        print(f"   {name}: space {Fr((d - 2) * ways, 24)}, left over {1 - Fr((d - 2) * ways, 24)}"
              f" (inner zeros come in steps of {unit})")


H, T, Q = Fr(1, 2), Fr(1, 3), Fr(1, 4)
Z = Fr(0)


def cyclic():
    print("== cyclic strings: left start of each turned class")
    e7 = [H, H] + [Z] * 6
    so16 = [Fr(1)] + [Z] * 7
    e6 = [T, T, -2 * T] + [Z] * 5
    print("   order 2, D=6, (E7 SU2) x SO16:", -1 + torus([H, H]) + (low(e7, 2) + low(so16, 2)) / 2)
    print("   order 3, D=4, (E6 SU3)^2:", -1 + torus([T] * 3) + (low(e6, 3) * 2) / 2)
    print("     level matching 2(V^2-v^2) =", 2 * (Fr(3, 2) - H), ", 3(V^2-v^2) =", 3 * (Fr(4, 3) - Fr(6, 9)))
    # weights of the 27 fixed points of the order 3 string at zero left energy, and its SU(3) anomaly
    p, n = coset(e6, 3)
    short = p[n == n.min()]
    print("     states per fixed point at zero:", len(short) ** 2, "= (3 of one SU3) x (3 of the other), E6 neutral;",
          "SU3 anomaly", 3 * 27, "- 27 x", len(short), "=", 81 - 27 * len(short))
    # order 4: sign = square, half turn of three planes
    rng = random.Random(1)
    found = {}
    for _ in range(4000):
        r = rng.choice(ROOTS + SHELL4)
        s = rng.choice(ROOTS + SHELL4)
        v = reduce([Fr(a + b * rng.choice((0, 1)), 8) for a, b in zip(r, s, strict=True)], 4)
        two = low(reduce([2 * x for x in v], 4), 4)
        if two == 1:
            fixed = sum(1 for a in ROOTS if sum(Fr(x, 2) * y for x, y in zip(a, v, strict=True)).denominator == 1)
            found.setdefault((sum(x * x for x in v), fixed), v)
    print("   order 4 elements of E8 whose square is the sign: (norm, roots kept)", sorted(found))
    for (a, b) in itertools.combinations_with_replacement(sorted(found), 2):
        start = -1 + torus([H] * 3) + (a[0] + b[0]) / 2
        if start < 0 or (4 * (a[0] + b[0] - Fr(3, 4))) % 2:
            continue
        va, vb = found[a], found[b]
        cnt, tr = [], []
        for v in (va, vb):  # sign class: p in E8 + 2v, norm 1 each, phase of the operation
            w = reduce([2 * x for x in v], 4)
            p, n = coset(w, 4)
            sel = p[n == n.min()]
            cnt.append(len(sel))
            tr.append(sum(cmath.exp(2j * math.pi * float(np.dot(x, scaled(v, 4))) / 64) for x in sel))
        signs = -1 + (Fr(1) + Fr(1)) / 2
        print(f"   ORDER 4, D=4: elements {a}, {b}: class g starts {start}, class of the sign starts {signs};"
              f" there {cnt[0] * cnt[1]} left states at zero, trace of g on them {abs(tr[0] * tr[1]):.1e}")


def eta(t):
    q = cmath.exp(2j * math.pi * t)
    x = cmath.exp(2j * math.pi * t / 24)
    for n in range(1, 200):
        x *= 1 - q**n
    return x


def turned(a, t):
    """complex boson with phase a inserted, unturned in space: q^(-1/12) / prod |1 - e(a) q^n|^2 type."""
    q = cmath.exp(2j * math.pi * t)
    z = cmath.exp(2j * math.pi * float(a))
    x = cmath.exp(-2j * math.pi * t / 12)
    for n in range(1, 200):
        x /= (1 - z * q**n) * (1 - q**n / z)
    return x


def theta(v, t):
    """sum over E8 of e(P.v) q^(P^2/2), through the four theta constants with characteristics."""
    tot = 0
    for a in (0.0, 0.5):
        for b in (0.0, 0.5):
            pr = 1
            for x in v:
                pr *= sum(cmath.exp(1j * math.pi * (n + a) ** 2 * t + 2j * math.pi * (n + a) * (float(x) + b))
                          for n in range(-14, 15))
            tot += pr / 2
    return tot


def trace():
    print("== trace with the operation inserted, at the special shape of the torus (value there / at a generic shape)")
    e7 = [H, H] + [Z] * 6
    so16 = [Fr(1)] + [Z] * 7
    e6 = [T, T, -2 * T] + [Z] * 5
    gen = 0.13 + 0.71j
    for name, d, va, vb, ang, t0 in (("order 2, D=6", 6, e7, so16, [H, H], 0.5 + 0.5j),
                                     ("order 3, D=4", 4, e6, e6, [T] * 3, 0.5 + 1j * math.sqrt(3) / 6)):
        def f(t, d=d, va=va, vb=vb, ang=ang):
            x = theta(va, t) * theta(vb, t) / eta(t) ** (16 + d - 2)
            for a in ang:
                x *= turned(a, t)
            return x
        print(f"   {name}: |F| = {abs(f(t0)):.1e} at {t0:.4f}, {abs(f(gen)):.3g} at {gen}")


def halves():
    """sign and two half turns, no three anywhere: P in all seven classes, and the massless fermions."""
    print("== sign and two half turns: seven turned classes, D = 4, no three")
    rng = random.Random(2)
    pool = ROOTS + SHELL4
    lo = {r: low(reduce([Fr(x, 4) for x in r], 2), 2) for r in pool}
    elems = list(itertools.product((0, 1), repeat=3))[1:]  # (sign, first, second)

    def pick(want):
        """three vectors of E8/2 with prescribed lowest norms on the seven products."""
        while True:
            tri = [rng.choice([r for r in pool if lo[r] == want[e]]) for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
            vec = [[Fr(x, 4) for x in r] for r in tri]
            if all(low(reduce([sum(e[i] * vec[i][j] for i in range(3)) for j in range(8)], 2), 2) == want[e]
                   for e in elems):
                return vec

    a, b = Fr(1, 2), Fr(1)  # A = E7 SU2, B = SO16
    for tag, first in (("AAA AAA | BBB BBB", (a, a, a)), ("AAB AAB | BBA BBA", (a, a, b))):
        kind = {(0, 1, 0): 0, (0, 0, 1): 1, (0, 1, 1): 2, (1, 1, 0): 0, (1, 0, 1): 1, (1, 1, 1): 2}
        w1 = {e: (b if e == (1, 0, 0) else first[kind[e]]) for e in elems}
        w2 = {e: (b if e == (1, 0, 0) else (b if first[kind[e]] == a else a)) for e in elems}
        solve(tag, pick(w1), pick(w2), elems, rng)


VR = [[Fr(0), Fr(1), Z, Z], [Z, H, -H, Z], [Z, Z, H, -H]]  # right turns: sign, two half turns


def solve(tag, v1, v2, elems, rng):
    vecs = [x + y for x, y in zip(v1, v2, strict=True)]
    dot = lambda x, y: sum(p * q for p, q in zip(x, y, strict=True))  # noqa: E731
    pool = [tuple(Fr(x, 2) for x in r) for r in ROOTS]

    def good():
        return all((2 * (dot(vecs[i], vecs[j]) - dot(VR[i], VR[j]))) % (2 if i == j else 2) == 0
                   for i in range(3) for j in range(i + 1))
    tries = 0
    while not good():  # change of representative by lattice vectors
        i = rng.randrange(3)
        r = rng.choice(pool)
        half = rng.randrange(2)
        vecs[i] = [x + (r[j - 8 * half] if 8 * half <= j < 8 * half + 8 else 0) for j, x in enumerate(vecs[i])]
        tries += 1
        assert tries < 200000
    right = [r for r in itertools.product((-2, -1, 0, 1, 2), repeat=4) if sum(r) % 2]
    right = [tuple(Fr(x) for x in r) for r in right]
    spin = [tuple(Fr(x, 2) for x in r) for r in itertools.product((-3, -1, 1, 3), repeat=4)
            if (sum(r) // 2) % 2 == 0]
    starts, gauge, ferm = {}, 0, Counter()
    where = Counter()
    for k in [(0, 0, 0)] + elems:
        vl = [sum(k[i] * vecs[i][j] for i in range(3)) for j in range(16)]
        vr = [sum(k[i] * VR[i][j] for i in range(3)) for j in range(4)]
        nh = sum(1 for x in vr if x.denominator == 2)
        shift = Fr(nh, 8)
        left = []
        parts = []
        for h in (0, 8):
            red = reduce(vl[h:h + 8], 2)
            p, n = coset(red, 2)
            parts.append([([Fr(int(x), 4) for x in q], Fr(int(m), 16)) for q, m in zip(p, n, strict=True)
                          if Fr(int(m), 16) <= 2])
        lows = -1 + shift + (min(x[1] for x in parts[0]) + min(x[1] for x in parts[1])) / 2
        if k != (0, 0, 0):
            starts[k] = lows
        need = 2 * (1 - shift)
        for p1, n1 in parts[0]:
            for p2, n2 in parts[1]:
                if n1 + n2 == need:
                    left.append((p1 + p2, None))
        rstates = [[a + b for a, b in zip(r, vr, strict=True)] for r in right + spin]
        rstates = [q for q in rstates if dot(q, q) == 1 - 2 * shift]
        mult = 16 if nh else 1
        for p, _ in left:
            for q in rstates:
                if all((dot(p, vecs[i]) - dot(q, VR[i]) - H * (dot(vl, vecs[i]) - dot(vr, VR[i]))).denominator == 1
                       for i in range(3)):
                    if q[0].denominator == 2:
                        ferm[tuple(p)] += mult * (1 if q[0] > 0 else -1)
                        where[k] += mult * (q[0] > 0)
                    elif k == (0, 0, 0) and q[0] == 1:
                        gauge += 1
    grav = np.array([sum(float(p[j]) * c for p, c in ferm.items()) for j in range(16)])
    nr = np.random.default_rng(3)
    worst = 0.0
    arr = np.array([[float(x) for x in p] for p in ferm])
    cc = np.array(list(ferm.values()), dtype=float)
    for _ in range(5):
        x = nr.normal(size=16)
        y = arr @ x
        worst = max(worst, abs((cc * y**3).sum() - (cc * y).sum() * (x @ x) / 4))
    print(f"   {tag}: starts {sorted(set(map(str, starts.values())))} in {len(starts)} classes;"
          f" forces {gauge + 16}; massless charged fermions of one hand, by class (sign, turn 1, turn 2)"
          f" { {''.join(map(str, k)): v for k, v in where.items() if v} }")
    print(f"     charges with a net hand {sum(1 for c in ferm.values() if c)} of {len(ferm)}, net numbers"
          f" {dict(Counter(ferm.values()))}; |linear anomaly| {np.linalg.norm(grav):.3g};"
          f" cubic minus linear x norm/4: {worst:.1e} (size {abs(cc * (arr @ x) ** 3).sum():.0f})")


def writings():
    print("== the same D=10 string E8 x E8 written in three ways")
    print("   no operation: no turned way; space 8 x 1/24 = 1/3")
    print("   from Spin(32)/Z2, half turn of 16 charges: turned classes start", -1 + Fr(16, 16), "; space 8 x 3/24 = 1")
    e7 = [H, H] + [Z] * 6
    p, n = coset(e7, 2)
    ph = [int(np.dot(x, scaled(e7, 2))) for x in p]  # units 1/16
    start = -1 + low(e7, 2)
    kept = 2 * sum(1 for r in ROOTS if (r[0] + r[1]) % 4 == 0) + 16
    new = 0
    sel = [(int(m), h) for m, h in zip(n, ph, strict=True) if m <= 32]
    cnt = Counter(sel)
    for (m1, h1), c1 in cnt.items():
        for (m2, h2), c2 in cnt.items():
            if m1 + m2 == 32 and (Fr(h1 + h2, 16) - H).denominator == 1:
                new += c1 * c2
    print(f"   from E8 x E8, shift (1/2,1/2,0^6) in both: turned class starts {start}; forces {kept} + {new} ="
          f" {kept + new}, again E8 x E8")


if __name__ == "__main__":
    balance()
    cyclic()
    trace()
    writings()
    halves()
