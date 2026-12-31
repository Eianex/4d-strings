# ruff: noqa: E501
"""Five closed strings of D = 8 with matter of one hand, and their whole ten-form in exact integers (task core-real8).

Left lattice E8 + E8 + K, right lattice K (K = A2 or A1 + A1). ONE inner plane turns, on the right only, by the angle v; on the left a shift V.
Sector k: left momenta p in E8^2 + K* + kV when the plane is turned (one fixed point), E8^2 + K + kV when kv is whole (with p_R = 0).
Matching: V^2 - v in (2/N)Z. Two strings add the exchange of the two E8 together with (-1)^F: E8 at level 2, K at level 1.
Phases of the projections: derived from the theta functions in reports/core-real8.md, section 2; nothing is adjusted to the sums.
Ten-form of Weyl fermions with charges p: I = T5/120 - p1 T3/144 + (7 p1^2 - 4 p2) T1/5760, T_n(z) = sum net (p.z)^n. (net counts both hands, so T_n is twice the sum of one hand.)
Test (i): T1 = 0 and T5 = (5/6) Q T3 with Q = sum k_i z_i^2, i.e. I = -(T3/144)(p1 - Q). If T3 is not 0, Q is unique (polynomials have no divisors of zero).
Run: python FILE [name]
"""

import itertools
import json
import random
import sys
from collections import Counter
from fractions import Fraction as F
from math import floor, prod

import numpy as np

H = F(1, 2)
E8C = np.array([[1, -1, -1, -1, -1, -1, -1, 1], [2, 2, 0, 0, 0, 0, 0, 0], [-2, 2, 0, 0, 0, 0, 0, 0], [0, -2, 2, 0, 0, 0, 0, 0], [0, 0, -2, 2, 0, 0, 0, 0],
                [0, 0, 0, -2, 2, 0, 0, 0], [0, 0, 0, 0, -2, 2, 0, 0], [0, 0, 0, 0, 0, -2, 2, 0]])  # simple roots times 2, Bourbaki
MARK = (2, 3, 4, 6, 5, 4, 3, 2)
W = [[int(round(x)) for x in 2 * row] for row in np.linalg.inv(E8C / 2).T]  # fundamental weights times 2
U = 72  # coordinates are kept in units 1/U


def e8(top):
    out = []
    for odd in (0, 1):
        r = [x for x in range(-7, 8) if x % 2 == odd and x * x <= 4 * top]

        def go(v, n, r=r):
            if len(v) == 8:
                if sum(v) % 4 == 0:
                    out.append(v)
                return
            for x in r:
                if n + x * x <= 4 * top:
                    go([*v, x], n + x * x)
        go([], 0)
    return np.array(out, dtype=np.int64)


E8 = e8(8)


def coset(shift, cut=2):
    """E8 + shift (shift in units 1/U), norm <= cut. Any vector that short is E8 vector of norm <= (sqrt 2 + |shift|)^2: the shift is first made short."""
    s = np.array(shift, dtype=np.int64)
    while True:
        x = E8 * (U // 2) + s
        n = (x**2).sum(1)
        i = int(n.argmin())
        if n[i] == (s**2).sum():
            break
        s = x[i]
    assert (s**2).sum() <= U * U * 1.0001, "covering radius of E8 is 1"
    return x[n <= cut * U * U]


def plane(kind, dual, shift=None, cut=2):
    """K or K* plus shift. A2 in three coordinates of sum zero, A1 + A1 in two coordinates each doubled to a root sqrt2 written as (1, -1)/... four coordinates."""
    if kind == "A2":
        base = [np.array(b) * U for b in ((1, -1, 0), (0, 1, -1))]
        glue = [np.array(g) * (U // 3) for g in ((0, 0, 0), (1, 1, -2), (2, -1, -1))]
    else:
        base = [np.array(b) * U for b in ((1, -1, 0, 0), (0, 0, 1, -1))]
        glue = [np.array(g) * (U // 2) for g in ((0, 0, 0, 0), (1, -1, 0, 0), (0, 0, 1, -1), (1, -1, 1, -1))]
    s = np.zeros(len(base[0]), dtype=np.int64) if shift is None else np.array(shift, dtype=np.int64)
    pts = [i * base[0] + j * base[1] + g + s for i in range(-4, 5) for j in range(-4, 5) for g in (glue if dual else glue[:1])]
    x = np.array(pts, dtype=np.int64)
    return x[(x**2).sum(1) <= cut * U * U]


def join(parts, cut=2):
    acc = np.zeros((1, 0), dtype=np.int64)
    for x in parts:
        acc = np.c_[np.repeat(acc, len(x), 0), np.tile(x, (len(acc), 1))]
        acc = acc[(acc**2).sum(1) <= cut * U * U]
    return acc


def right(k, v, spinor=0):
    """Massless right fermions of sector k: Counter {(hand, r1' = turned entry): multiplicity per state of one hand}. spinor = 0 (class S) or 1 (class C, after (-1)^F)."""
    x = k * v % 1
    got = Counter()
    for signs in itertools.product((H, -H), repeat=3):
        for r4 in [F(2 * j + 1, 2) for j in range(-4, 4)]:
            if (sum(signs) + r4 - spinor) % 2 == 0:
                e = F(3, 8) + (r4 + k * v) ** 2 / 2 - H + x * (1 - x) / 2
                assert e >= 0, "no fermion below zero"
                if e == 0:
                    got[1 if prod(signs) > 0 else -1, r4 + k * v] += 1
    assert all(c == 4 for c in got.values())
    return got


def phase_x(k, j, v):
    """Phase (in turns) of the turned plane's two bosons in sector k with g^j inserted."""
    h, g, m = k * v, j * v, floor(k * v)
    return -h * g / 2 + m * g + F(m, 2) + (0 if h == m else g / 2)


def lowest(k, v, spinor=0):
    """Energies E_R < 0 of right bosons of sector k, turned or not, momentum p_R = 0, with their multiplicity ignored."""
    x, out = k * v % 1, set()
    for r in itertools.product(range(-1, 2), repeat=3):
        for r4 in range(-4, 5):
            if (sum(r) + r4 - 1 - spinor) % 2 == 0:
                e = F(sum(a * a for a in r), 2) + (r4 + k * v) ** 2 / 2 - H + x * (1 - x) / 2
                for n in range(4):
                    if e + n * min(x, 1 - x) < 0:
                        out.add(e + n * min(x, 1 - x))
                    if x == 0:
                        break
    return out


def twice(kind, k):
    """The half turn of A1 + A1 squares to a phase, not to 1: p.(turned p) is odd on the classes. So sector 2 is moved by the class (1, 1)."""
    return np.array([1, -1, 1, -1]) * (U // 2) if kind == "A1" and k == 2 else 0


def shift_string(name, V, v, N, kind):
    """V: (eight, eight, plane) in units 1/U."""
    vec = np.concatenate([np.array(c, dtype=np.int64) for c in V])
    v2 = F(int((vec**2).sum()), U * U)
    assert ((v2 - v) * N / 2).denominator == 1, "level matching"
    net, hands, tach, roots = Counter(), Counter(), Counter(), None
    for k in range(N):
        whole = (k * v).denominator == 1
        ps = join([coset(k * np.array(V[0])), coset(k * np.array(V[1])), plane(kind, not whole, k * np.array(V[2]) + twice(kind, k))])
        n2 = (ps**2).sum(1)
        light = ps[n2 == 2 * U * U]
        pv = light @ vec
        if k == 0:
            roots = light[pv % (U * U) == 0]
        for (hand, r), _ in right(k, v).items():
            for p, w in zip(light, pv, strict=True):
                ok = True
                steps = [1] if whole else ([3] if N == 6 and k in (2, 4) else [])  # otherwise E_L = E_R is the whole projection
                for j in steps:
                    ph = j * (F(int(w), U * U) - k * v2 / 2) - (j * (r * v - k * v * v / 2) + phase_x(k, j, v)) + (H if kind == "A2" and k == 2 else 0)  # Gauss sum of A2*/A2: sign (k/3)
                    assert (ph * N).denominator == 1, (name, k, ph)
                    ok &= ph.denominator == 1
                if ok:
                    net[tuple(p.tolist())] += hand
                    hands[hand] += 1
        for e in lowest(k, v):
            c = int((n2 == int(2 * (e + 1) * U * U)).sum()) if (2 * (e + 1) * U * U).denominator == 1 else 0
            if c:
                tach[f"{k}: {e}"] += c  # matched levels; the projection by smaller powers is not applied, so this is an upper list
    level = [1] * len(vec)
    return finish(name, net, hands, tach, roots, level, (8, 8, len(V[2])))


def exchange_string(name, V, v, u):
    """h = (shift V in both E8, u in A2, right turn v) of order 3; s = exchange of the two E8 times (-1)^F. Charges q = p1 + p2 of the common E8, and A2."""
    V, u = np.array(V, dtype=np.int64), np.array(u, dtype=np.int64)
    v2 = F(int(2 * (V**2).sum() + (u**2).sum()), U * U)
    assert ((v2 - v) * F(3, 2)).denominator == 1, "level matching"
    net, hands, tach = Counter(), Counter(), Counter()

    def add(q, a, hand, c=1):
        net[tuple(q.tolist()) + tuple(a.tolist())] += hand * c
        hands[hand] += c

    zero3 = np.zeros(3, dtype=np.int64)
    er = E8[(E8**2).sum(1) == 8] * (U // 2)
    ar = plane("A2", False)
    ar = ar[(ar**2).sum(1) > 0]
    roots = blocks2(er[(er @ V) % (U * U) == 0], ar[(ar @ u) % (U * U) == 0])
    # sector (0, 0): fermions are odd under (-1)^F, so the exchange must be -1: J1 - J2, one 248; nothing from A2
    for (hand, r), _ in right(0, v).items():
        for q in er:
            if (F(int(q @ V), U * U) - r * v).denominator == 1:
                add(q, zero3, hand)
    # sector (s, 0): p = w/sqrt2, energy -1/2 + w^2/4; a root w gives 0; class C on the right
    for (hand, r), _ in right(0, v, 1).items():
        for q in er:
            if (F(int(q @ V), U * U) - r * v).denominator == 1:
                add(q, zero3, hand)
    tach["s: -1/2"] += 1
    for k in (1, 2):
        one, lat = coset(k * V), plane("A2", True, k * u)
        ps = join([one, one, lat])
        n2 = (ps**2).sum(1)
        for (hand, _), _ in right(k, v).items():  # sector (0, k): pairs odd under the exchange, one per unordered pair p1 != p2
            for p in ps[n2 == 2 * U * U]:
                a, b = tuple(p[:8]), tuple(p[8:16])
                if a < b:
                    add(p[:8] + p[8:16], p[16:], hand)
        for e in lowest(k, v):
            c = int((n2 == int(2 * (e + 1) * U * U)).sum())
            if c:
                tach[f"{k}: {e}"] += c
        big = coset(2 * k * V)  # sector (s, k): q = w + 2kV, energy -1/2 + q^2/4 + l^2/2
        ps = join([big, lat], 4)
        en = (ps[:, :8] ** 2).sum(1) + 2 * (ps[:, 8:] ** 2).sum(1)
        for (hand, _), _ in right(k, v, 1).items():
            for p in ps[en == 2 * U * U]:
                add(p[:8], p[8:], hand)
        for e in lowest(k, v, 1):
            c = int((en == int(4 * (e + H) * U * U)).sum())
            if c:
                tach[f"s{k}: {e}"] += c
    return finish(name, net, hands, tach, roots, [2] * 8 + [1] * 3, (8, 3))


A2IN = np.array([[1, -1, 0, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0, 0, 0]], dtype=np.int64)  # an A2 of E8; E6 is what is orthogonal to it


def e6_star():
    """E6* as the projection of E8, by class (0, 1, 2), units 1/U, projected norm <= 8."""
    x = e8(10)
    m = x[:, :3].sum(1)[:, None]
    p = np.c_[np.repeat(m * (U // 6), 3, 1), x[:, 3:] * (U // 2)]
    cls = ((x @ (2 * A2IN[0] + 4 * A2IN[1])) // 2 // 1) % 3  # (a1 + 2 a2).x mod 3 distinguishes A2*/A2
    return [np.unique(p[(cls == c) & ((p**2).sum(1) <= 8 * U * U)], axis=0) for c in range(3)]


STAR = e6_star()


def coset6(c, shift, cut=F(5, 2)):
    s = np.array(shift, dtype=np.int64)
    while True:  # shorten the shift by E6
        x = STAR[0] + s
        n = (x**2).sum(1)
        i = int(n.argmin())
        if n[i] >= (s**2).sum():
            break
        s = x[i]
    assert (s**2).sum() <= 2 * U * U
    x = STAR[c] + s
    return x[(x**2).sum(1) <= int(cut * U * U)]


def half_exchange6(name, x, y):
    """Left E6^3 with glue (1,1,1), right A2. g = exchange of the first two E6, shift (x, x, y)/4, half turn of the right plane; order 4.
    First two E6 at level 2, third at level 1. Charges q = p1 + p2 and p3. Vacuum of the odd sectors: -1 + 6/16 = -5/8."""
    V, u, v = np.array(x) * (U // 8), np.array(y) * (U // 8), H
    for w in (V, u):
        assert not (4 * (A2IN @ w)).any() and any((4 * w == r).all() for r in STAR[0]), "x and y are vectors of E6"
    n1, n3 = F(int((V**2).sum()), U * U), F(int((u**2).sum()), U * U)
    assert (4 * (n1 + n3 / 2 - F(5, 8))).denominator == 1, "level matching"
    copies = 2  # sqrt(det(1 - g) / |N*/N|) = sqrt(2^6 x 4 / 2^6), N = invariant lattice; it is 1 in all the other strings
    net, hands, tach = Counter(), Counter(), Counter()

    def add(q, a, hand, c=1):
        net[tuple(q.tolist()) + tuple(a.tolist())] += hand * c
        hands[hand] += c

    er, none = STAR[0][(STAR[0] ** 2).sum(1) == 2 * U * U], np.zeros(8, dtype=np.int64)
    assert len(er) == 72 and [int((c**2).sum(1).min()) * 3 for c in STAR[1:]] == [4 * U * U] * 2
    roots = blocks2(er[(2 * er @ V) % (U * U) == 0], er[(er @ u) % (U * U) == 0])
    for (hand, r), _ in right(0, v).items():
        for w in er:
            if (2 * (F(int(w @ V), U * U) - r * v)).denominator == 1:  # both signs of the exchange exist
                add(w, none, hand)
            if (F(int(w @ u), U * U) - r * v).denominator == 1:
                add(none, w, hand)
    for c in range(3):
        one, three = coset6(c, 2 * V), coset6(c, 2 * u)  # sector 2: the class (c, c, c), p_R = 0
        ps = join([one, one, three])
        n2 = (ps**2).sum(1)
        for (hand, r), _ in right(2, v).items():
            for p in ps[n2 == 2 * U * U]:
                a, b = tuple(p[:8]), tuple(p[8:16])
                w = F(int((p[:8] + p[8:16]) @ V + p[16:] @ u), U * U)
                ph = w - (2 * n1 + n3) + F(1, 4) - (r * v - v * v + phase_x(2, 1, v))  # 1/4: eta(2 tau)^-6 of the exchange
                assert (2 * ph).denominator == 1, (name, ph)
                if a < b or (a == b and ph.denominator == 1):
                    add(p[:8] + p[8:16], p[16:], hand)
        for e in lowest(2, v):
            t = int((n2 == int(2 * (e + 1) * U * U)).sum())
            if t:
                tach[f"2: {e}"] += t
        for k in (1, 3):
            ps = join([coset6(-c % 3, 2 * k * V), coset6(c, k * u)], 4)
            en = (ps[:, :8] ** 2).sum(1) + 2 * (ps[:, 8:] ** 2).sum(1)  # 4 (E_L + 5/8)
            for (hand, _), _ in right(k, v).items():
                for p in ps[2 * en == 5 * U * U]:
                    add(p[:8], p[8:], hand, copies)
                for p in ps[2 * en == U * U]:  # plus one of the six half oscillators of p1 - p2
                    add(p[:8], p[8:], hand, 6 * copies)
            for e in lowest(k, v):
                t = int((en == int(4 * (e + F(5, 8)) * U * U)).sum())
                if t:
                    tach[f"{k}: {e}"] += t
    return finish(name, net, hands, tach, roots, [2] * 8 + [1] * 8, (6, 6))


def finish(name, net, hands, tach, roots, level, blocks):
    net = Counter({p: c for p, c in net.items() if c})
    out = {"name": name, "roots": len(roots), "charged fermions of hand +/-": (hands[1], hands[-1]), "net charges": len(net), "tachyons": dict(tach)}
    out |= sums(net, level, blocks)
    return out | {"net": net, "root list": roots, "level": level}


def blocks2(a, b):
    """Roots of two blocks written in the common coordinates."""
    return np.r_[np.c_[a, np.zeros((len(a), b.shape[1]), dtype=np.int64)], np.c_[np.zeros((len(b), a.shape[1]), dtype=np.int64), b]]


THREE = {(1, 0): 1, (-1, 1): 1, (0, -1): 1}
SU3 = {"1": {(0, 0): 1}, "3": THREE, "3b": {(-a, -b): 1 for a, b in THREE},
       "6": Counter((a[0] + b[0], a[1] + b[1]) for a, b in itertools.combinations_with_replacement(THREE, 2)),
       "8": Counter({(a[0] - b[0], a[1] - b[1]): 1 for a in THREE for b in THREE if a != b}) + Counter({(0, 0): 2})}
SU3["6b"] = {(-a, -b): c for (a, b), c in SU3["6"].items()}


def content(w):
    """Net multiplets (colour, weak) from net weights (l1, l2, m); fails if something else is there."""
    w, got = Counter({k: c for k, c in w.items() if c}), {}
    for name in ("8", "6", "6b", "3", "3b", "1"):
        for m in (3, 2, 1, 0):
            top = {"8": (1, 1), "6": (2, 0), "6b": (0, 2), "3": (1, 0), "3b": (0, 1), "1": (0, 0)}[name]
            c = w[(*top, m)]
            if c:
                got[f"({name},{m + 1})"] = c
                for x, a in SU3[name].items():
                    for y in range(-m, m + 1, 2):
                        w[(*x, y)] -= a * c
    assert not any(w.values()), "unknown multiplet"
    return got


def quarks(r):
    """Every colour SU(3) and weak SU(2) made of roots that do not touch: b = net triplet index, N = net doublets (each with its index).
    Prediction: b k2 = 12 N, so N = 0 when b = 0, or something else carries both."""
    roots, net, lev = r["root list"], r["net"], np.array(r["level"])
    ps, c = np.array(list(net) or [[0] * len(lev)], dtype=np.int64), np.array(list(net.values()) or [0])
    g, seen, bad = roots @ roots.T // (U * U), Counter(), []
    kind = {}
    for i, j in itertools.combinations(range(len(roots)), 2):
        if g[i, j] != -1:
            continue
        l1, l2 = ps @ roots[i] // (U * U), ps @ roots[j] // (U * U)
        s3 = (l1 + 2 * l2) ** 3
        b = -int((c * s3).sum()) // 6
        k3 = int(lev[np.flatnonzero(roots[i])[0]])
        for q in np.flatnonzero((g[i] == 0) & (g[j] == 0)):
            m = ps @ roots[q] // (U * U)
            n = -int((c * s3 * m * m).sum())
            assert n % 12 == 0
            n //= 12
            k2 = int(lev[np.flatnonzero(roots[q])[0]])
            key = (k3, k2, abs(b) // 2, (1 if b * n >= 0 else -1) * abs(n) // 2)
            seen[key] += 1
            if b * k2 != 12 * n:
                bad.append(key)
            if key not in kind:
                w = Counter()
                for x, y, z, d in zip(l1.tolist(), l2.tolist(), m.tolist(), c.tolist(), strict=True):
                    w[x, y, z] += d
                kind[key] = {k: v for k, v in content(w).items() if k[1] != "1" and k[1] != "8"}
    return {"pairs tried": sum(seen.values()), "b k2 = 12 N in all": not bad, "cases (k3, k2, b, N): one content, R minus its conjugate": {str(k): v for k, v in sorted(kind.items())}}


def draw(blocks, rnd):
    """Whole Cartan direction: eight free entries for E8, sum zero in the plane."""
    z = []
    for b in blocks:
        if b == 6:
            z += (np.array([rnd.randint(-3000, 3000) for _ in range(len(STAR[0]))], dtype=np.int64)[:200] @ (STAR[0][:200] // (U // 2))).tolist()
        elif b == 8:
            z += [rnd.randint(-10**4, 10**4) for _ in range(8)]
        elif b == 3:
            a, c = rnd.randint(-10**4, 10**4), rnd.randint(-10**4, 10**4)
            z += [a, c, -a - c]
        else:
            a, c = rnd.randint(-10**4, 10**4), rnd.randint(-10**4, 10**4)
            z += [a, -a, c, -c]
    return z


def power(net, z, n):
    return sum(c * sum(a * b for a, b in zip(p, z, strict=True)) ** n for p, c in net.items())


def sums(net, level, blocks, tries=12):
    rnd = random.Random(8)
    bad = {"T1": 0, "factor": 0}
    three = 0
    for _ in range(tries):
        z = draw(blocks, rnd)
        q = sum(k * x * x for k, x in zip(level, z, strict=True))
        t1, t3, t5 = (power(net, z, n) for n in (1, 3, 5))
        bad["T1"] += t1 != 0
        bad["factor"] += 6 * t5 != 5 * q * U * U * t3
        three += t3 != 0
    return {"T1 = 0": bad["T1"] == 0, "T3 not 0": three > 0, "ten-form = -(T3/144)(p1 - sum k z^2)": bad["factor"] == 0}


def weight(i, n):
    """Fundamental coweight i (1..8) over n, units 1/U."""
    assert U % (2 * n) == 0
    return [x * U // (2 * n) for x in W[i - 1]]


ZERO8 = [0] * 8


X2, X8 = [-1] * 8, [-3, -3, -3, -1, -1, -1, -1, 1]  # vectors of E6 of norm 2 and 8, times 2


def strings():
    third = [U // 3, -U // 3, 0]
    yield "A", lambda: shift_string("A: third; SU(9)^2 x U(1)^2", (weight(2, 3), weight(2, 3), third), F(2, 3), 3, "A2")
    yield "B", lambda: shift_string("B: half; SU(8) x SU(2) and E7 x U(1), SU(2)^2", (weight(3, 4), weight(8, 4), [0] * 4), H, 4, "A1")
    yield "C", lambda: shift_string("C: order 6; exp(2 pi i Y) in both E8, SU(3)", (weight(4, 6), weight(4, 6), [0] * 3), F(1, 3), 6, "A2")
    yield "D", lambda: half_exchange6("D: half + exchange in E6^3; SU(6) at level 2, SU(5) at level 1", X2, X8)
    yield "E", lambda: shift_string("E: order 6; exp(2 pi i Y) in one E8, E6 x SU(2) x U(1) in the other, SU(3)", (weight(4, 6), weight(7, 6), [0] * 3), F(1, 3), 6, "A2")
    yield "X", lambda: exchange_string("X: third + exchange with (-1)^F; E6 x SU(3) at level 2, SU(3) at level 1 (no net hand)", weight(7, 3), F(2, 3), [0] * 3)
    yield "Y", lambda: exchange_string("Y: third + exchange with (-1)^F; SU(9) at level 2, U(1)^2 (no net hand)", weight(2, 3), F(2, 3), third)


if __name__ == "__main__":
    for key, make in strings():
        if len(sys.argv) < 2 or key in sys.argv[1]:
            r = make()
            t = quarks(r)
            for x in ("net", "root list", "level"):
                r.pop(x)
            print(json.dumps(r | t, indent=1), flush=True)
