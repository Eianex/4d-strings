# ruff: noqa: E501
"""One construction in D = 8, 6 and 4: left lattice I = E8^2 + A2^m, right A2^m whose m planes turn by 120 degrees, left shift V with 3V in I (task origin).

m = (10 - D)/2, right turns v = (2/3), (1/3, -1/3), (1/3, 1/3, -2/3). The rotation fixes no right momentum, so sector theta^k has left momenta I* + kV with one fixed point (sqrt(3^m/3^m)).
Level matching: V^2 in (2/3) Z. Projection: E_L = E_R with E_L = p^2/2 + N - 1, E_R = (r + kv)^2/2 + osc - 1/2 + sum eta (1 - eta)/2.
A fermion is massless with r a spinor weight of SO(8); its handedness is the product of the signs of the first n = (D - 2)/2 entries of r.
Shift classes used: E8/3E8 has five orbits (norm of 3V = 0, 2, 4, 6, 8) and each A2 plane is 0 or root/3. Run: python FILE
"""

import itertools
from collections import Counter
from fractions import Fraction as F

import numpy as np

TURN = {8: (F(2, 3),), 6: (F(1, 3), F(-1, 3)), 4: (F(1, 3), F(1, 3), F(-2, 3))}


def e8(top):
    """E8 vectors with norm <= top (coordinates times 2)."""
    out = []
    for odd in (0, 1):
        r = [x for x in range(-5, 6) if x % 2 == odd and x * x <= 4 * top]

        def go(v, n, r=r):
            if n > 4 * top:
                return
            if len(v) == 8:
                if sum(v) % 4 == 0:
                    out.append(v)
                return
            for x in r:
                go([*v, x], n + x * x)
        go([], 0)
    return np.array(out)


E8 = e8(8)
NORM = (E8**2).sum(1) // 4
REP = {n: E8[np.flatnonzero(NORM == n)[0]] for n in (0, 2, 4, 6)} | {8: next(x for x in E8[NORM == 8] if np.any(x % 2 != x[0] % 2) or np.any(x % 4 != x[0] % 4))}
A2 = np.array([[1, -1, 0], [0, 1, -1]])


def e8_part(w, cut):
    """Vectors of E8 + w/3 with norm <= cut, coordinates times 6."""
    x = 3 * E8 + w
    n = (x**2).sum(1)
    return x[n <= 36 * cut]


def a2_part(w, cut, dual=True):
    """Vectors of A2* (or A2) + w/3 in the plane x + y + z = 0, coordinates times 9."""
    out = []
    for i, j in itertools.product(range(-6, 7), repeat=2):
        for g in ((0, 0, 0), (3, 3, -6), (6, -3, -3)) if dual else ((0, 0, 0),):
            v = 9 * (i * A2[0] + j * A2[1]) + np.array(g) + 3 * np.array(w)
            if (v**2).sum() <= 81 * cut:
                out.append(v)
    return np.array(out)


def join(parts, cut):
    """Direct sums with exact norm; rows (coordinates in units 1/18, norm * 324)."""
    acc = np.zeros((1, 0), int)
    for x, k in parts:
        a, b = np.repeat(acc, len(x), 0), np.tile(x * k, (len(acc), 1))
        acc = np.c_[a, b]
        acc = acc[(acc**2).sum(1) <= 324 * cut]
    return acc


def left(shift, D, cut=2, k=1, dual=True):
    e, a = shift
    k = (0, 1, -1)[k]
    ps = [(e8_part(k * REP[n], cut), 3) for n in e]
    ps += [(a2_part(k * np.array([1, -1, 0]) * t, cut, dual), 2) for t in a]
    return join(ps, cut)


def spinors(D, k):
    """[(handedness, phase r.v, E_R, SO(D - 2) weight)] of the lowest right fermions of sector k."""
    v, n = TURN[D], (D - 2) // 2
    zero = -F(1, 2) + sum((k * x % 1) * (1 - k * x % 1) for x in v) / 2
    out = []
    for r in itertools.product(*[(F(1, 2), F(-1, 2))] * n, *[(F(1, 2), F(-1, 2), F(3, 2), F(-3, 2))] * (4 - n)):
        if sum(r) % 2 == 0:
            e = sum(x * x for x in r[:n]) / 2 + sum((x + k * y) ** 2 for x, y in zip(r[n:], v, strict=True)) / 2 + zero
            out.append((int(np.prod([1 if x > 0 else -1 for x in r[:n]])), sum(x * y for x, y in zip(r[n:], v, strict=True)) % 1, e, r[:n]))
    return out


def tachyon(D, k):
    """E_R of the lowest right bosons with E_R < 0 in sector k (vector class, no oscillator)."""
    v, n = TURN[D], (D - 2) // 2
    zero = -F(1, 2) + sum((k * x % 1) * (1 - k * x % 1) for x in v) / 2
    es = [sum((F(x) + k * y) ** 2 for x, y in zip(r, v, strict=True)) / 2 + F(s) / 2 + zero for s in (0, 1) for r in itertools.product((-2, -1, 0, 1, 2), repeat=4 - n) if (sum(map(abs, r)) + s) % 2]
    return sorted({e for e in es if e < 0})


def model(shift, D):
    e, a = shift
    m = (10 - D) // 2
    v2 = F(sum(e) + 2 * sum(a), 9)
    assert (v2 / F(2, 3)).denominator == 1, "level matching"
    vec = np.concatenate([3 * REP[n] for n in e] + [2 * 3 * np.array([1, -1, 0]) * t for t in a])  # V times 18
    roots = left(shift, D, k=0, dual=False)
    roots = roots[(roots**2).sum(1) == 648]
    ph = roots @ vec  # p.V times 324
    assert not np.any(ph % 108)
    ph = ph // 108 % 3
    fer = Counter()
    size = 2 ** ((D - 2) // 2 - 1)  # states of a spinor of one handedness
    right = Counter((h, x) for h, x, en, _ in spinors(D, 0) if en == 0)
    for (hand, x), c in right.items():
        for p in roots[ph == int(x * 3)]:
            fer[hand, tuple(p.tolist())] += c // size
        if x == 0:
            fer[hand, (0,) * roots.shape[1]] += c // size * (16 + 2 * m)
    grav = sum(c for (_, x), c in right.items() if x == 0) // size
    low = Counter()
    for k in (1, 2):
        ps = left(shift, D, k=k)
        n2 = (ps**2).sum(1)
        for er in tachyon(D, k):
            hit = int((n2 == int(648 * (er + 1))).sum())
            if hit:
                low[str(er)] += hit
        got = {}
        for hand, _, en, w in spinors(D, k):
            if en == 0:
                got.setdefault(hand, Counter())[w] += 1
        for hand, c in got.items():
            mult = next(iter(c.values()))
            assert len(c) == size and set(c.values()) == {mult}
            for p in ps[n2 == 648]:
                fer[hand, tuple(p.tolist())] += mult
            z = int((n2 == 0).sum())
            grav += z * mult
            if z:
                fer[hand, (0,) * roots.shape[1]] += mult * (16 + 2 * m) * z
    plus, minus = (Counter({p: c for (h, p), c in fer.items() if h == s}) for s in (1, -1))
    conj = Counter({tuple(-x for x in p): c for p, c in plus.items()})
    net = Counter(plus)
    net.subtract(minus)
    net = {p: c for p, c in net.items() if c}
    return {"gauge roots": int((ph == 0).sum()), "tachyons": dict(low), "gravitini": grav, "fermions, hand +": sum(plus.values()), "fermions, hand -": sum(minus.values()),
            "charges of hand + equal their conjugates": conj == plus, "hand - is the conjugate of hand +": conj == minus, "net": net}


def anomaly(net, D, seed=1):
    """Largest error of I_{D+2} = (p1 - z^2) X on random charge directions z: conditions on T_n = sum net (p.z)^n."""
    if not net:
        return 0.0
    p = np.array(list(net), float) / 18
    c = np.array(list(net.values()), float)
    z = np.random.default_rng(seed).normal(size=(12, p.shape[1])) / 3
    for q in range(16, p.shape[1], 3):  # each A2 plane is the plane x + y + z = 0
        z[:, q : q + 3] -= z[:, q : q + 3].mean(1, keepdims=True)
    t = {n: (p @ z.T) ** n * c[:, None] for n in range(7)}
    t = {n: x.sum(0) for n, x in t.items()}
    z2 = (z**2).sum(1)
    if D == 4:      # I6: T3/6 - p1 T1/24
        r = t[3] / 6 - z2 * t[1] / 24
    elif D == 8:    # I10: T5/120 - p1 T3/144 + (7 p1^2 - 4 p2) T1/5760
        r = np.r_[t[5] / 120 - z2 * t[3] / 144, t[1]]
    else:           # I8, both hands counted with sign, each pair (p, -p) twice: T4/24 - p1 T2/48; X = b z^2-forms: T4/24 = z2 T2/48 + g z2^2 with g free (gravity)
        y = t[4] / 24 - z2 * t[2] / 48
        g = (y @ z2**2) / (z2**2 @ z2**2)
        r = y - g * z2**2
    return float(np.abs(r).max())


def classes(D):
    m = (10 - D) // 2
    for e in itertools.combinations_with_replacement((0, 2, 4, 6, 8), 2):
        for j in range(m + 1):
            if (sum(e) + 2 * j) % 6 == 0:
                yield e, (1,) * j + (0,) * (m - j)


def main():
    for D in (8, 6, 4):
        print(f"D = {D}, m = {(10 - D) // 2}, right turn {tuple(map(str, TURN[D]))}")
        for s in classes(D):
            r = model(s, D)
            net = r.pop("net")
            print("  ", s, r, "net charges", len(net), f"anomaly {anomaly(net, D):.1e}")


if __name__ == "__main__":
    main()
