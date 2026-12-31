"""Second check of R8399 (core-review16): other orders, an asymmetric string, no Zero.

`table`  every order: the only trace that fills the bound, its integrality, and the whole-number
         count of lowest states for every right turn with nothing still.
`direct` the coefficient of the class of g read from raw products at small Im tau (no S used).
`asym`   E8 x E8 x E6 with the turn (1,1,2)/6 on the right only: lattice count of the class of g.
`small`  explicit filled strings of orders 2 to 9 (E8 x E8 shifts, torus turned alike).
`free`   order 8, sign = fourth power, turn (1,1,1)/4, WITHOUT Zero: is there a tachyon-free one?
`massless`  right states of energy 0 in the class of g.   `published`  floors of a 2002 example.
"""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement as cwr
from itertools import product
from math import gcd, isqrt, pi, sin

import numpy as np
from mpmath import mp


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mu(n):
    out, p = 1, 2
    while n > 1:
        if n % p == 0:
            n //= p
            if n % p == 0:
                return 0
            out = -out
        p += 1
    return out


def ways(n):
    return sum(d * mu(n // d) ** 2 for d in divisors(n))


def exponents(n):
    """Exponents fixed by: one pole at the identity, no other zero or pole (solved, not copied)."""
    ds = divisors(n)
    m = [[F(gcd(c, d) ** 2, 24 * d) for d in ds] + [F(-1 if c == n else 0)] for c in ds]
    for i in range(len(ds)):
        p = next(r for r in range(i, len(ds)) if m[r][i])
        m[i], m[p] = m[p], m[i]
        m[i] = [x / m[i][i] for x in m[i]]
        for r in range(len(ds)):
            if r != i:
                m[r] = [x - m[r][i] * y for x, y in zip(m[r], m[i], strict=True)]
    return {d: m[i][-1] for i, d in enumerate(ds)}


def series(r, top):
    """Coefficients of prod_d prod_k (1 - q^(dk))^r_d, exactly."""
    c = [F(1)]
    a = [-sum(F(d) * x * sum(e for e in divisors(n // d)) for d, x in r.items() if n % d == 0)
         for n in range(top + 1) if n] if top else []
    for n in range(1, top + 1):
        c.append(sum(a[k - 1] * c[n - k] for k in range(1, n + 1)) / n)
    return c


def det(turn, n):
    return 2 ** (2 * len(turn)) * np.prod([sin(pi * a / n) ** 2 for a in turn])


def order_ok(turn, n):
    """Can one lift of the turn act on right vectors and spinors together with order exactly n?"""
    sp = [sum(e * a for e, a in zip(s, turn, strict=True))
          for s in product((1, -1), repeat=len(turn))]
    for lift in (0, n):  # lift n = extra sign on spinors
        k = next(k for k in range(1, 4 * n) if all(k * a % n == 0 for a in turn)
                 and all(k * (x + lift) % (2 * n) == 0 for x in sp))
        if k == n:
            return True
    return False


def table():
    for n in range(2, 25):
        s = F(24, ways(n))
        r = exponents(n)
        assert sum(r.values()) == -s
        c = series(r, 24)
        bad = next(((i, x) for i, x in enumerate(c) if x.denominator > 1), None)
        line = f"N={n:2d} ways={ways(n):2d} directions={s} first trace={c[1]}"
        if s.denominator > 1:
            print(line, "| not whole: cannot be filled")
            continue
        if bad:
            print(line, f"| trace {bad[1]} at level {bad[0]}: cannot be filled")
            continue
        if s % 2:
            print(line, "| odd number of right directions turned: determinant -1")
            continue
        planes = (8 - int(s)) // 2
        c2 = 1
        for d, x in r.items():
            c2 *= F(d) ** int(-x)
        turns = [t for t in cwr(range(1, n // 2 + 1), planes) if order_ok(t, n)]
        good, lost = [], []
        for t in turns:
            m2 = float(c2) * det(t, n)
            whole = abs(m2 - round(m2)) < 1e-6 and isqrt(round(m2)) ** 2 == round(m2)
            m = isqrt(round(m2)) if whole else round(float(m2) ** 0.5, 3)
            (good if whole else lost).append((t, m))
        print(line, f"D={2 + s} | whole:", good, "| not whole:", lost[:3], f"({len(lost)} in all)")


def direct():
    with mp.workdps(60):
        y = 40
        q = mp.exp(-2 * mp.pi / y)
        for n, t in [(8, (2, 2, 2)), (8, (2, 4, 4)), (8, (1, 2, 3)), (6, (2, 2, 2)), (6, (1, 1, 2)),
                     (5, (1, 2)), (9, (1, 2, 4))]:
            v = mp.mpf(1) / q
            for d, x in exponents(n).items():
                v *= mp.qp(q**d) ** int(x)
            v *= mp.mpf(y) ** (4 - len(t))
            for a in t:
                f = mp.mpf(a) / n
                b = q ** (-mp.mpf(1) / 12) / abs(mp.qp(q * mp.exp(2j * mp.pi * f), q)) ** 2
                v *= b * mp.exp(2 * mp.pi * y * (f * (1 - f) / 2 - mp.mpf(1) / 12))
            print(f"order {n}, turn {t}: count {mp.nstr(v, 14)}")


def e8(top):
    """E8 vectors (doubled coordinates) with norm <= top."""
    out = []
    for par in (0, 1):
        rng = [x for x in range(-6, 7) if x % 2 == par and x * x <= 4 * top]
        level = [((), 0)]
        for _ in range(8):
            level = [(v + (x,), s + x * x) for v, s in level for x in rng if s + x * x <= 4 * top]
        out += [v for v, s in level if sum(v) % 4 == 0]
    return np.array(out, dtype=np.int64)


# E8 simple roots, doubled: a1..a8 (Bourbaki) and minus the highest root first
ROOTS = np.array(
    [[1, -1, -1, -1, -1, -1, -1, 1], [2, 2, 0, 0, 0, 0, 0, 0]]
    + [[-2 if j == i else 2 if j == i + 1 else 0 for j in range(8)] for i in range(6)]
)
MARKS = (2, 3, 4, 6, 5, 4, 3, 2)
UNIT = 518400  # 2^8 3^4 5^2: holds the half norms of orders 2 to 9 and of the dual of E6
W8 = np.linalg.inv(ROOTS / 2)


def labels(n, marks):
    def rec(i, left):
        if i == len(marks):
            yield ()
            return
        for x in range(left // marks[i] + 1):
            for t in rec(i + 1, left - x * marks[i]):
                yield (x, *t)

    yield from rec(0, n)


def spectrum(v, vecs, top):
    """Half norms <= top of v + lattice, in units 1/UNIT."""
    e = ((vecs / 2 + v) ** 2).sum(1) / 2
    k = np.rint(e[e <= top + 1e-9] * UNIT)
    assert np.abs(k - e[e <= top + 1e-9] * UNIT).max(initial=0) < 1e-6
    return Counter(k.astype(int).tolist())


def reduced(v, vecs):
    """Shortest vector of v + E8 (greedy with the given vectors)."""
    while True:
        w = v + vecs / 2
        i = ((w**2).sum(1)).argmin()
        if (w[i] ** 2).sum() > (v**2).sum() - 1e-9:
            return v
        v = w[i]


def convolve(a, b, top):
    out = Counter()
    for x, m in a.items():
        for y, k in b.items():
            if x + y <= top:
                out[x + y] += m * k
    return out


def oscillators(steps, top):
    """Partition count of free towers starting at the given steps (units 1/UNIT, period UNIT)."""
    out = Counter({0: 1})
    for s in steps:
        for w in range(s, top + 1, UNIT):
            new = Counter()
            for e, m in out.items():
                for k in range((top - e) // w + 1):
                    new[e + k * w] += m
            out = new
    return out


def classes(n, vecs, roots240):
    """E8 elements of order dividing n: list of (labels, [spectrum of k V, k = 0..n-1])."""
    out = []
    for lab in labels(n, MARKS):
        v = W8 @ (np.array(lab) / n)
        spec = [spectrum(reduced(k * v, roots240), vecs, 1.0) for k in range(n)]
        out.append(((n - sum(a * b for a, b in zip(lab, MARKS, strict=True)), *lab), spec))
    return out


def small():
    vecs = e8(6)
    r240 = e8(2)
    # (order, right turn in units 1/order incl. lift, planes)
    for n, turn, want in [(2, (), 256), (3, (1,), 243), (4, (1, 1), 128), (5, (1, 2), 125),
                          (6, (2, 2, 2), 108), (8, (1, 2, 3), 32), (9, (1, 2, 4), 27)]:
        els = classes(n, vecs, r240)
        found = []
        for i, a in enumerate(els):
            for b in els[i:]:
                starts = []
                for k in range(1, n):
                    z = sum(F(k * t % n, n) * (1 - F(k * t % n, n)) / 2 for t in turn)
                    starts.append(F(min(a[1][k]) + min(b[1][k]), UNIT) + z - 1)
                if all(x == 0 for x in starts):
                    left = a[1][1][min(a[1][1])] * b[1][1][min(b[1][1])]
                    fixed = round(det(turn, n)) if turn else 1
                    found.append((a[0], b[0], left, "x", fixed, "=", left * fixed))
        print(f"order {n}, turn {turn}, predicted {want}:", found)


def asym():
    vecs, r240 = e8(8), e8(2)
    # E6 = vectors of E8 orthogonal to an A2; projection of E8 on that space = dual of E6
    a, b = ROOTS[0] / 2, ROOTS[2] / 2  # a1, a3: neighbours in the Bourbaki diagram
    assert a @ b == -1
    g = np.linalg.inv(np.array([[2, -1], [-1, 2]]))
    real = vecs / 2
    c = np.stack([real @ a, real @ b], 1)
    proj = real - (c @ g) @ np.stack([a, b])
    dual, mult = np.unique(np.rint(proj * 12).astype(int), axis=0, return_counts=True)
    dual = dual / 6.0  # doubled coordinates
    e6roots = np.array([x for x in r240 / 2 if abs(x @ a) + abs(x @ b) < 1e-9])
    print("E6 roots:", len(e6roots) - 1, "| shortest of the dual (half norm x UNIT):",
          sorted(spectrum(np.zeros(8), dual, 1).items())[:3])
    # simple roots of E6 from a generic height
    h = np.array([1, 2.3, 5.1, 11.7, 23.9, 51.2, 101.3, 217.0])
    pos = [x for x in e6roots if x @ h > 0]
    simple = [x for x in pos if not any(np.abs(x - y - z).max() < 1e-9 for y in pos for z in pos)]
    assert len(simple) == 6
    s = np.array(simple)
    weights = np.linalg.pinv(s).T  # fundamental weights
    hi = max(pos, key=lambda x: x @ h)
    marks = tuple(np.rint(weights @ hi).astype(int).tolist())
    els = classes(6, vecs, r240)
    e6 = []
    for lab in labels(6, marks):
        v = (np.array(lab) / 6) @ weights
        spec = [spectrum(reduced(k * v, dual), dual, 1.0) for k in range(6)]
        e6.append(((6 - sum(x * y for x, y in zip(lab, marks, strict=True)), *lab), spec))
    print("elements:", len(els), "of E8,", len(e6), "of E6, marks", marks)
    hits = 0
    osc = oscillators([UNIT] * 24, UNIT // 3)
    for i, x in enumerate(els):
        for y in els[i:]:
            for z in e6:
                if any(min(x[1][k]) + min(y[1][k]) + min(z[1][k]) != UNIT for k in (1, 2, 3)):
                    continue
                left = convolve(convolve(x[1][1], y[1][1], UNIT * 4 // 3), z[1][1], UNIT * 4 // 3)
                left = convolve(left, osc, UNIT * 4 // 3)
                hits += 1
                print("  ", x[0], y[0], z[0], "levels 0, 1/6, 1/3:", [left[UNIT + UNIT // 6 * j]
                                                                     for j in range(3)])
    r = exponents(6)
    ser = [F(1)]
    for d, x in r.items():
        t = series({6 // d: x}, 3)
        ser = [sum(ser[i] * t[j - i] for i in range(j + 1) if i < len(ser)) for j in range(3)]
    print("filled strings:", hits, "| series predicts", [36 * x for x in map(int, ser)])


def right_floor(n, turn, k):
    """Lowest right energy of class k; turn holds v_i with its spin lift (units 1/n)."""
    v = np.array([0.0, *[k * a / n for a in turn]])
    e0 = sum(F(k * a % n, n) * (1 - F(k * a % n, n)) / 2 for a in turn) - F(1, 2)
    best = {}
    for name, sh, par in (("boson", 0, 1), ("fermion", 0.5, 0)):
        m = 9
        for base in product(range(-2, 3), repeat=len(v)):
            w = np.array(base) - np.rint(v) + sh
            if round(w.sum()) % 2 == par:
                m = min(m, ((w + v) ** 2).sum() / 2)
        best[name] = F(m).limit_denominator(1000) + e0
    return best


def free():
    n = 8
    vecs, r240 = e8(6), e8(2)
    for turn in ((2, 2, 2), (2, 4, 4)):
        floors = {k: right_floor(n, turn, k) for k in range(n)}
        print("turn", turn, "right floors:", {k: {a: str(b) for a, b in f.items()}
                                               for k, f in floors.items()})
    turn = (2, 2, 2)
    floors = {k: right_floor(n, turn, k) for k in range(n)}
    els = classes(n, vecs, r240)
    print("E8 elements of order dividing 8:", len(els))
    tally = Counter()
    shown = 0
    for i, a in enumerate(els):
        for b in els[i:]:
            low = {}
            for k in range(1, n):
                z = sum(F(k * t % n, n) * (1 - F(k * t % n, n)) / 2 for t in turn)
                low[k] = F(min(a[1][k]) + min(b[1][k]), UNIT) + z - 1
            if (low[1] * 8).denominator != 1:
                continue
            tally["matched"] += 1
            zero = all(x >= 0 for x in low.values())
            tally["Zero holds"] += zero
            # a tachyon needs left = right < 0 in one class; right floor -1/8 in 3, 5; -1/2 in 4
            risky = [k for k in low if min(floors[k].values()) < 0 and low[k] < 0]
            if not risky:
                tally["no tachyon possible"] += 1
                num = a[1][1][min(a[1][1])] * b[1][1][min(b[1][1])] * 8
                if shown < 4:
                    print("  ", a[0], b[0], {k: str(x) for k, x in low.items()},
                          "lowest states of class 1:", num)
                shown += 1
    print(dict(tally))


def massless():
    """Right states of energy 0 in class 1, by type; they pair with the left states at level 0."""
    for n, turn, lift in [(3, (4,), 0), (4, (1, 1), 4), (5, (1, 2), 5), (6, (2, 2, 2), 0),
                          (8, (2, 2, 2), 0), (8, (2, 4, 4), 0)]:
        v = np.array([0, *turn]) / n
        v[1] += lift / n  # a whole extra turn: only spinors see it
        e0 = sum((a % n) / n * (1 - (a % n) / n) / 2 for a in turn) - 0.5
        out = Counter()
        for name, sh, par in (("boson", 0, 1), ("fermion", 0.5, 0)):
            for base in product(range(-3, 4), repeat=len(v)):
                w = np.array(base) + sh
                pad = 4 - len(v)  # flat planes beyond the first
                for rest in product((-1, 0, 1) if not sh else (-0.5, 0.5), repeat=pad):
                    r = np.array([*w, *rest])
                    x = r + np.array([*v, *[0] * pad])
                    if round(r.sum()) % 2 == par and abs((x**2).sum() / 2 + e0) < 1e-9:
                        out[name] += 1
        print(f"order {n}, turn {turn}, lift {lift}: massless right states of class 1", dict(out))


def published():
    """hep-th/0202057, eq. (34): class g starts at 0 with 16 x 27 states, not 108. Why?"""
    vecs, r240 = e8(6), e8(2)
    a = np.array([1.0] + [0] * 7)
    b = np.array([-3.0, 1, 1, 1, 0, 0, 0, 0]) / 6
    for k in range(1, 6):
        t = F(2 * k % 6, 6)
        x, y = (spectrum(reduced(k * u, r240), vecs, 1.0) for u in (a, b))
        print(f"class {k}: left floor {F(min(x) + min(y), UNIT) + 3 * t * (1 - t) / 2 - 1},",
              "states", x[min(x)] * y[min(y)])


if __name__ == "__main__":
    names = sys.argv[1:] or ["table", "direct", "small", "asym", "free", "massless", "published"]
    for name in names:
        print(f"== {name}")
        globals()[name]()
