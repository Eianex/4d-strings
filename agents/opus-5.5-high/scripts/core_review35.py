# ruff: noqa: E501
"""core-review35: second program for the D = 8 strings B and D of core-real8 (written without reading it).

Method. In D = 8 the net handed matter is the q^0 term of a holomorphic function (elliptic genus) of weight -3,
  E(t, z) = (1/4) sum F_(k,j)(t, z)  over the 12 pairs (k, j) mod 4 that are not both even,
because the turned right-moving plane and its fermions cancel up to the zero mode. All twelve come from
  F_(0,1) = 2i sum_{p in I} exp(2 pi i p.V) q^(p^2/2) y^p / (24 left oscillators)
(I: momenta that the turn leaves alone) by the modular group: S, then T^2 S. Poisson's formula, by hand, gives
  (1,0): n sum_{P in I*+V} q^(P^2/2) y^P / osc'          n = 1 (B), 2 (D)
  (2,1): B: -2i exp 2 pi i(V^2 - P.V), P in I + class (1,1) + 2V;   D: -2 exp 2 pi i(V^2 - P.V), P in I + 2V.
No sign or factor is adjusted. torus() then repeats the whole sum numerically, straight from F_(0,j) and the matrices
of the modular group, without those images, and compares its q^0 term with the sum over the states found.
Coordinates: E8 in R^8; E6 = vectors of E8 with the last three entries equal; string D keeps w = x + y (level 2),
with P^2 = p1^2 + w^2/2. Lengths and phases are exact fractions. Scratch-free, one process.
"""
import cmath
import itertools
import json
import random
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import gcd, lcm, pi

import numpy as np

H = Q(1, 2)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=False))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=False))


def mul(c, a):
    return tuple(c * x for x in a)


def e8(nmax):
    """All vectors of E8 with norm <= nmax."""
    out = []

    def rec(pre, left, step):
        if len(pre) == 8:
            if sum(pre) % 4 == 0:
                out.append(tuple(Q(x, 2) for x in pre))
            return
        r = int(left ** 0.5)
        for x in range(-r, r + 1):
            if x % 2 == step:
                rec([*pre, x], left - x * x, step)
    rec([], 4 * nmax, 0)
    rec([], 4 * nmax, 1)
    return out


def simple(roots):
    """Simple roots of a list of roots, by a generic direction."""
    f = tuple(Q(x) for x in (1, 7, 53, 311, 2003, 12007, 70001, 400009))
    pos = [r for r in roots if dot(r, f) > 0]
    assert len(2 * pos) == len(roots)
    s = set(pos)
    return [r for r in pos if not any(add(r, mul(-1, a)) in s for a in pos)]


def cowe(sim):
    """Fundamental coweights in the span of the simple roots."""
    g = np.array([[float(dot(a, b)) for b in sim] for a in sim])
    inv = np.linalg.inv(g)
    inv = [[Q(round(x * 6), 6) for x in r] for r in inv]
    out = []
    for r in inv:
        v = (Q(0),) * 8
        for c, a in zip(r, sim, strict=False):
            v = add(v, mul(c, a))
        out.append(v)
    return out


def marks(sim, roots):
    w = cowe(sim)
    hi = max(roots, key=lambda r: sum(dot(r, x) for x in w))
    return w, [dot(hi, x) for x in w]


def algebra(roots):
    """Simple factors as (number of roots, rank), ordered: enough to name them here."""
    out = []
    left = set(roots)
    while left:
        comp, todo = set(), [left.pop()]
        while todo:
            a = todo.pop()
            comp.add(a)
            for b in list(left):
                if dot(a, b) != 0:
                    left.discard(b)
                    todo.append(b)
        rk = np.linalg.matrix_rank(np.array([[float(x) for x in r] for r in comp]))
        out.append((len(comp), int(rk)))
    return sorted(out)


L8 = e8(4)
R8 = [p for p in L8 if dot(p, p) == 2]
assert len(L8) == 1 + 240 + 2160


def proj(x):
    m = (x[5] + x[6] + x[7]) / 3
    return (*x[:5], m, m, m)


def e6(vecs, nmax):
    """E6* by classes 0, 1, 2 (E6 = class 0)."""
    out = [set(), set(), set()]
    for x in vecs:
        p = proj(x)
        if dot(p, p) <= nmax:
            out[int((x[5] - 2 * x[6] + x[7]) % 3)].add(p)
    return [sorted(s) for s in out]


L6 = e6(L8, 4)
R6 = [p for p in L6[0] if dot(p, p) == 2]
assert [len(R6), len([p for p in L6[1] if dot(p, p) == Q(4, 3)])] == [72, 27]


def short(vecs, shift, nmax):
    return [q for q in (add(p, shift) for p in vecs) if dot(q, q) <= nmax]


def lift(vecs, shift):
    """Representative of the shift of least norm modulo the lattice (repeated: one pass is not enough for long ones)."""
    while True:
        q = min((add(p, shift) for p in vecs), key=lambda q: dot(q, q))
        if dot(q, q) == dot(shift, shift):
            return q
        shift = q


def sin4(x):
    """sin(2 pi x) for x a multiple of 1/4."""
    x = x % 1
    assert x.denominator in (1, 2, 4), x
    return {Q(0): 0, Q(1, 4): 1, H: 0, Q(3, 4): -1}[x]


# ---------------------------------------------------------------- string B
def string_b():
    w, m = marks(simple(R8), R8)
    v1 = next(mul(Q(1, 4), x) for x, k in zip(w, m, strict=False) if k == 4 and dot(x, x) == 14)
    v2 = next(mul(Q(1, 4), x) for x, k in zip(w, m, strict=False) if k == 2 and dot(x, x) == 2)
    vv = dot(v1, v1) + dot(v2, v2)
    n = {}
    hand = {0: Counter(), 1: Counter(), 2: Counter()}  # +1 / -1 states by (P, sign)
    # sector 0: roots of E8 + E8 + A1 + A1, sign -sin 2 pi P.V
    z2 = (0, 0)
    zero = (Q(0),) * 8
    r0 = [(p, zero, z2, dot(p, v1)) for p in R8] + [(zero, p, z2, dot(p, v2)) for p in R8]
    r0 += [(zero, zero, a, Q(0)) for a in ((2, 0), (-2, 0), (0, 2), (0, -2))]
    gauge = [p[:3] for p in r0 if p[3] % 1 == 0]
    for a, b, c, ph in r0:
        s = -sin4(ph)
        if s:
            hand[0][(a, b, c), s] += 1
    # sector 1 (and -1): P in E8+V1, E8+V2, A1*, P^2/2 = 1
    a1 = lift(L8, v1), lift(L8, v2)
    s1, s2 = short(L8, a1[0], 2), short(L8, a1[1], 2)
    cs = [(i, j) for i in range(-2, 3) for j in range(-2, 3) if i * i + j * j <= 4]
    by = defaultdict(list)
    for b in s2:
        by[dot(b, b)].append(b)
    for a in s1:
        for c in cs:
            for b in by[2 - dot(a, a) - Q(c[0] ** 2 + c[1] ** 2, 2)]:
                hand[1][(a, b, c), 1] += 1
                hand[1][(mul(-1, a), mul(-1, b), mul(-1, c)), -1] += 1
    # sector 2: P in E8+2V1, E8+2V2, both A1 odd; sign sin 2 pi (V^2 - P.V), P.V only through E8 + E8
    t1, t2 = lift(L8, mul(2, v1)), lift(L8, mul(2, v2))
    s1, s2 = short(L8, t1, 1), short(L8, t2, 1)
    for a in s1:
        for b in s2:
            if dot(a, a) + dot(b, b) == 1:
                s = sin4(vv - dot(a, v1) - dot(b, v2))
                for c in itertools.product((1, -1), repeat=2):
                    if s:
                        hand[2][(a, b, c), s] += 1
    n["V^2"] = vv

    def flat(p):
        return (*p[0], *p[1], Q(p[2][0]), Q(p[2][1]))
    quad = [Q(1)] * 16 + [Q(2)] * 2  # L = a z + m u with root m = 2: k z^2 is 2 u^2 per A1
    return dict(v=(v1, v2), info=n, hand=hand, gauge=gauge, flat=flat, quad=quad)


# ---------------------------------------------------------------- string D
def string_d():
    sim = simple(R6)
    w, m = marks(sim, R6)
    adj = next(x for x, k in zip(w, m, strict=False) if k == 2 and dot(x, x) == 2)
    end = next(x for x, k in zip(w, m, strict=False) if k == 1)
    t = mul(H, adj)  # order two: E6 -> SU(6) x SU(2)
    s = add(mul(Q(1, 4), add(adj, end)), mul(2, end))
    assert all((4 * dot(s, p)).denominator == 1 for c in L6 for p in c), "order four on all classes"
    vv = dot(s, s) + dot(t, t) / 2
    zero = (Q(0),) * 8
    hand = {0: Counter(), 1: Counter(), 2: Counter()}
    gauge = [(p, zero) for p in R6 if dot(p, s) % 1 == 0]
    gauge += [(zero, p) for p in R6 if dot(p, t) % 1 == 0]  # one combination of (x,0), (0,x): level 2
    for p in R6:
        k = -sin4(dot(p, s))
        if k:
            hand[0][(p, zero), k] += 1
        if dot(p, t) % 1 == H:  # the pair (x,0), (0,x): eigenvalues +i and -i
            hand[0][(zero, p), 1] += 1
            hand[0][(zero, p), -1] += 1
    # sector 1: P = (p1, w), class of w = - class of p1, energy P^2/2 + N = 5/8, N = 0 or 1/2 (6 oscillators)
    a, b = lift(L6[0], s), t  # s is reduced by roots only: the classes stay tied
    for c in range(3):
        ws = defaultdict(list)
        for x in short(L6[-c % 3], b, Q(5, 2)):
            ws[dot(x, x)].append(x)
        for p in short(L6[c], a, Q(5, 4)):
            for osc, tot in ((1, Q(5, 4)), (6, Q(1, 4))):
                for x in ws[2 * (tot - dot(p, p))]:
                    hand[1][(p, x), 1] += 2 * osc
                    hand[1][(mul(-1, p), mul(-1, x)), -1] += 2 * osc
    # sector 2: (p1, x, y) in classes (c, c, c) + (2s, t, t), norm 2. x = y: sign; x != y: a pair, one of each hand
    a2 = lift(L6[0], mul(2, s))
    for c in range(3):
        xs = short(L6[c], t, 2)
        for p in short(L6[c], a2, 2):
            for x in xs:
                for y in xs:
                    if dot(p, p) + dot(x, x) + dot(y, y) != 2 or x > y:
                        continue
                    ww = add(x, y)
                    if x == y:
                        # (c(P) - c(-P)) / 4 with c(P) = -2 exp 2 pi i(V^2 - P.V); exp 2 pi i V^2 = +-i
                        e = -sin4(vv) * sin4(dot(p, s) + dot(ww, t) / 2)
                        assert vv % H == Q(1, 4) and e, "one hand survives in every state with x = y"
                        hand[2][(p, ww), e] += 1
                    else:
                        hand[2][(p, ww), 1] += 1
                        hand[2][(p, ww), -1] += 1

    def flat(p):
        return (*p[0], *p[1])
    return dict(v=(s, t), info={"V^2": vv}, hand=hand, gauge=gauge, flat=flat, quad=[Q(1)] * 8 + [Q(2)] * 8)


# ---------------------------------------------------------------- sums and tests
def coroot(name, r):
    """Dual vector: (weight . coroot) = 2 on the root itself."""
    return r[:-2] + (r[-2] / 2, r[-1] / 2) if name == "B" else r


def report(name, st):
    fl = st["flat"]
    net, tot = Counter(), Counter()
    per = {}
    for k, h in st["hand"].items():
        per[k] = [sum(v for (_, e), v in h.items() if e == x) for x in (1, -1)]
        for (p, e), v in h.items():
            net[fl(p)] += e * v
            tot[e] += v
    net = {p: v for p, v in net.items() if v}
    assert all(net.get(mul(-1, p)) == -v for p, v in net.items()), "antiparticles"
    gauge = [fl(p) for p in st["gauge"]]
    den = lcm(*(x.denominator for p in net for x in p))
    m = np.array([[int(x * den) for x in p] for p in net], dtype=object)
    mult = np.array(list(net.values()), dtype=object)
    out = {"charged states of each hand by sector (0, +-1, 2)": per, "each hand": tot[1], "net": sum(map(abs, net.values())) // 2,
           "simple factors (roots, rank)": algebra([coroot("D", g) if name == "D" else
                                                   (*g[:-2], g[-2], g[-1]) for g in gauge]),
           "|V|^2": str(st["info"]["V^2"])}
    rng = random.Random(35)

    def sums(z):
        val = m.dot(np.array(z, dtype=object))
        return [Q(int(sum(mult * val ** n)), den ** n) for n in (1, 3, 5)]

    def zrand():
        z = [rng.randint(-9, 9) for _ in range(len(st["quad"]))]
        if name == "D":
            z[6] = z[7] = z[5]
            z[14] = z[15] = z[13]
        return z
    res = Counter()
    split = 8 if name == "D" else 16
    for _ in range(40):
        z = zrand()
        s1, s3, s5 = sums(z)
        z1 = sum(k * x * x for k, x in zip(st["quad"][:split], z, strict=False))
        z2 = sum(k * x * x for k, x in zip(st["quad"][split:], z[split:], strict=False))
        res["S1 = 0"] += s1 == 0
        res["S3 not 0"] += s3 != 0
        res["S5/5! = S3/144 * sum k z^2"] += s5 / 120 == s3 / 144 * (z1 + z2)
        if name == "D":
            for num in (1, 3, 4):
                res[f"same with {num} : 1"] += s5 / 120 == s3 / 144 * (z1 + z2 * num / 2)
    out["identities, of 40 random points"] = dict(res)
    # colour and weak force: b = cubic index, n = index of (cubic) x (weak squared)
    gs = set(gauge)
    pos = simple_pos(gauge)
    cor = {g: np.array([int(x * den) for x in coroot(name, g)], dtype=object) for g in pos}
    val = {g: m.dot(cor[g]) for g in pos}  # den^2 * (weight . coroot)
    d2 = den * den
    assert all(x % d2 == 0 for v in val.values() for x in v)
    val = {g: (v // d2).astype(int) for g, v in val.items()}
    mu = mult.astype(int)

    def ang(g, h):
        return dot(g, coroot(name, h))
    lev = {g: int(2 / sum(k * x * x for k, x in zip([Q(1)] * split + [H] * 99, g, strict=False))) for g in pos}
    colour = [((a, b),) for a, b in itertools.combinations(pos, 2) if ang(a, b) == -1 and add(a, b) in gs]
    two = [(c[0], d[0]) for c, d in itertools.combinations(colour, 2)
           if all(ang(x, y) == 0 for x in c[0] for y in d[0])]
    two += [(c, d[::-1]) for c, d in two]  # joined with the second conjugated
    rng.shuffle(two)
    for title, cols, joinw in (("regular", colour, False), ("weak force joined from two", colour, True),
                               ("colour joined from two", two[:60], False), ("both joined", two[:60], True)):
        cases, n_, bad, loop, one = Counter(), 0, 0, Counter(), {}
        for col in cols:
            va, vb = (sum(val[c[i]] for c in col) for i in (0, 1))
            k3 = sum(lev[c[0]] for c in col)
            orth = [c for c in pos if all(ang(c, x) == 0 for y in col for x in y)]
            if joinw:
                orth = [(c, d) for c, d in itertools.combinations(orth, 2)
                        if ang(c, d) == 0 and add(c, d) not in gs and add(c, mul(-1, d)) not in gs][:40]
            else:
                orth = [(c,) for c in orth]
            cub = -((va + 2 * vb) ** 3) * mu  # a triplet (1,0), (-1,1), (0,-1) gives 1 + 1 - 8 = -6
            for w in orth:
                vc = sum(val[c] for c in w)
                k2 = sum(lev[c] for c in w)
                b, n = Q(int(cub.sum()), 12), Q(int((cub * vc * vc).sum()), 24)  # each particle once
                n_ += 1
                bad += b * k2 != 12 * n
                cases[(k3, k2, str(abs(b)), str(abs(n)))] += 1
                if (k3, k2, abs(b)) not in one:
                    one[k3, k2, abs(b)] = both(va, vb, vc, mu)
                if b == 0:
                    text = both(va, vb, vc, mu)
                    loop["yes: " + text if text else "no"] += 1
        out[title] = {"pairs": n_, "breaking b k2 = 12 N": bad, "(k3, k2, |b|, |N|): how many": {str(k): v for k, v in sorted(cases.items())},
                      "an example of what carries both": {f"{k[0]}, {k[1]}, {k[2]}": v for k, v in sorted(one.items())},
                      "balanced colour: handed matter with both charges?": dict(loop)}
    return out, net


def both(va, vb, vc, mu):
    """Net content with colour and weak charge, by highest weights: (labels of SU(3), size under SU(2)): how many."""
    n = 25  # labels between -12 and 12
    assert max(abs(x).max() for x in (va, vb, vc)) <= 8
    ch = np.bincount(((va + 12) * n + vb + 12) * n + vc + 12, mu, n ** 3).round().astype(int).reshape(n, n, n)
    for al in ((2, -1, 0), (-1, 2, 0), (1, 1, 0), (0, 0, 2)):  # times (1 - e^-root); highest weights stay
        ch = ch - np.roll(ch, [-x for x in al], (0, 1, 2))
    top = np.maximum(ch[12:21, 12:21, 12:21], 0)
    top[0, 0] = 0
    top[:, :, 0] = 0
    return ", ".join(f"{top[a, b, c]} ({a}{b}; {c + 1})" for a, b, c in np.argwhere(top).tolist())


def simple_pos(roots):
    f = [Q(x) for x in (1, 7, 53, 311, 2003, 12007, 70001, 400009)]
    f = f + [x * 1000003 + 1 for x in f] + [Q(3 * 10 ** 13), Q(5 * 10 ** 14)]
    return [r for r in roots if dot(r, f) > 0]


# ---------------------------------------------------------------- the whole torus, numerically, with no hand-made image
NS = np.arange(-60, 61)


def eta(t):
    return cmath.exp(2j * pi * t / 24) * np.prod(1 - np.exp(2j * pi * t * np.arange(1, 4000)))


def line(t, z, half, eps):
    """sum of q^(n^2/2) y^n over n in Z + half/2, with (-1)^n if eps (as exp(i pi n))."""
    n = NS + half / 2
    return np.exp(2j * pi * (t * n * n / 2 + n * (z + eps / 2))).sum()


def th8(t, z):
    return sum(np.prod([line(t, x, h, e) for x in z]) for h in (0, 1) for e in (0, 1)) / 2


def th6(t, z, c):
    """E6* in class c: (x1..x5, s/3, s/3, s/3); z is constant on the last three."""
    out = 0
    for h in (0, 1):
        n = NS + h / 2
        n = n[np.round(n - 1.5 * h).astype(int) % 3 == c]
        for e in (0, 1):
            out += np.prod([line(t, x, h, e) for x in z[:5]]) * np.exp(2j * pi * (t * n * n / 6 + n * (z[5] + e / 2))).sum()
    return out / 2


def tha2(t, z):
    a, b = np.meshgrid(NS, NS)
    p = np.stack([a, b - a, -b], -1)
    return np.exp(2j * pi * (t * (p * p).sum(-1) / 2 + p @ z)).sum()


def tha1(t, z):
    """A1 + A1, four coordinates, roots (1, -1, 0, 0) and (0, 0, 1, -1)."""
    return np.prod([np.exp(2j * pi * (t * NS * NS + NS * x)).sum() for x in (z[0] - z[1], z[2] - z[3])])


def shifted(v1, v2, v3, v, kind):
    """F_(0,j) for a shift V on the left and a turn v on the right."""
    th = tha2 if kind == "A2" else tha1

    def f(j, t, z):
        return 2j * np.sin(pi * j * v) * th8(t, z[0] + j * v1) * th8(t, z[1] + j * v2) * th(t, z[2] + j * v3) / eta(t) ** 24
    return f, lambda z: sum(x @ x for x in z)


def exchanged(s, w):
    """F_(0,j) for E6^3: shift s in the single E6, exchange of the other two with total shift w, half turn. z = (single, common)."""
    def f(j, t, z):
        if j % 2 == 0:
            return 0
        return 2j * np.sin(pi * j / 2) * sum(th6(t, z[0] + j * s, c) * th6(2 * t, 2 * z[1] + j * w, c) for c in range(3)) / eta(t) ** 12 / eta(2 * t) ** 6
    return f, lambda z: z[0] @ z[0] + 2 * z[1] @ z[1]


def torus(f, square, order, z, y=1.0, points=8):
    """q^0 term of E = (1/N) sum of all pairs (k, j), each from F_(0,d) by a matrix of the modular group."""
    out = 0
    for k in range(order):
        for j in range(order):
            d = gcd(gcd(k, j), order)
            if d == order:
                continue
            c, e = next((c, e) for c in range(k // d, k // d + 9 * order, order // d) for e in range(j // d, j // d + 9 * order, order // d) if gcd(c, e) == 1)
            a = pow(e, -1, c) if c > 1 else (1 if c == 0 else 0)
            b = (a * e - 1) // c if c else 0
            assert a * e - b * c == 1
            for m in range(points):
                t = complex((m + .37) / points - .5, y)
                h = c * t + e
                out += h ** 3 * cmath.exp(-1j * pi * c * square(z) / h) * f(d, (a * t + b) / h, [x / h for x in z])
    return out / order / points


def against(tor, states):
    """Largest difference between the torus and the sum over states, relative to the sum; global hand free."""
    worst = {1: 0, -1: 0}
    for a, b in zip(tor, states, strict=False):
        for s in worst:
            worst[s] = max(worst[s], abs(a - s * b) / abs(b))
    return float(min(worst.values()))


if __name__ == "__main__":
    res = {}
    for name, fun in (("B", string_b), ("D", string_d)):
        st = fun()
        res[name], net = report(name, st)
        g = np.random.default_rng(1)
        fl = [np.array([float(x) for x in y]) for y in st["v"]]
        f, sq = shifted(*fl, np.zeros(4), .5, "A1") if name == "B" else exchanged(*fl)
        p, c = np.array([[float(x) for x in q] for q in net]), np.array(list(net.values()))
        tor, sta = [], []
        for _ in range(3):
            z = [g.normal(size=8) * .1 for _ in range(2)]
            if name == "D":
                for x in z:
                    x[5:] = x[5:].mean()
                y = np.concatenate(z)
            else:
                z.append(g.normal(size=4) * .1)
                z[2] -= np.repeat([z[2][:2].mean(), z[2][2:].mean()], 2)
                y = np.concatenate([z[0], z[1], [z[2][0], z[2][2]]])  # weight m/2 (1, -1): m z
            tor.append(torus(f, sq, 4, z))
            sta.append((c * np.exp(2j * pi * p @ y)).sum())
        res[name]["whole torus against the states, relative"] = against(tor, sta)
        print(name, json.dumps(res[name], indent=1), flush=True)
    with open("agents/opus-5.5-high/data/core_review35.json", "w") as fh:
        json.dump(res, fh, indent=1)
