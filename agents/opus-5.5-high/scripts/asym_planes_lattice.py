# ruff: noqa: E501, E731, E741
r"""Strings with a right turn of order 3 of the three planes, no left turn, and an exact half turn of the right planes  (task asym-planes, part 2)

N = Niemeier lattice, L = complement of an A2 in N (rank 22, L*/L = Z3), right lattice E6.  Twist: right (1, 1, 1)/3 and left shift V = x/3 with x in L, x^2 = 0 mod 6.
Half turn: -1 on the right E6 and an involution s of L with s = -1 on L*/L.  s V = V mod L means that x can be taken in the fixed lattice F of s.
Local theorem (asym_planes_local.py): colour and weak SU(2) are separate simple factors with three plane Q only inside A_n, n >= 4, with x = (0^3, 1^2, 2^(n-4)) there, and s = 1 on that A_n.
Coordinates of N: A_n -> n + 1 numbers with sum 0; D_m -> m numbers; E6 -> A2^3 (9 numbers).  The A2 removed: the first three numbers of an A or D component.
Every state is stored as a vector of these coordinates (orthogonal to the A2).
"""
import itertools
from collections import Counter
from functools import lru_cache

import numpy as np

NIEMEIER = {                                                           # components, generators of the glue code (Conway and Sloane, table 16.1)
    "A5^4D4": (("A5",) * 4 + ("D4",), [(2, 0, 2, 4, 0), (2, 2, 4, 0, 0), (2, 4, 0, 2, 0), (3, 3, 0, 0, 2), (3, 0, 3, 0, 1), (3, 0, 0, 3, 3)]),
    "A7^2D5^2": (("A7", "A7", "D5", "D5"), [(1, 1, 1, 2), (1, 7, 2, 1)]),
    "A9^2D6": (("A9", "A9", "D6"), [(2, 4, 0), (5, 0, 1), (0, 5, 3)]),
    "A11D7E6": (("A11", "D7", "E6"), [(1, 1, 1)]),
    "A15D9": (("A15", "D9"), [(2, 1)]),
    "A4^6": (("A4",) * 6, [(1, 0, 1, 4, 4, 1), (1, 1, 0, 1, 4, 4), (1, 4, 1, 0, 1, 4), (1, 4, 4, 1, 0, 1), (1, 1, 4, 4, 1, 0)]),
    "A6^4": (("A6",) * 4, [(1, 2, 1, 6), (1, 6, 2, 1), (1, 1, 6, 2)]),
    "A8^3": (("A8",) * 3, [(1, 1, 4), (4, 1, 1), (1, 4, 1)]),
    "A12^2": (("A12",) * 2, [(1, 5)]),
    "A17E7": (("A17", "E7"), [(3, 1)]),
    "A24": (("A24",), [(5,)]),
}


def order_of(t):
    n = int(t[1:])
    return {"A": n + 1, "D": 4, "E": 9 - n}[t[0]]


def add(t, a, b):
    if t[0] == "D" and int(t[1:]) % 2 == 0:
        return a ^ b                                                   # 1 = s, 2 = v, 3 = c
    return (a + b) % order_of(t)


@lru_cache(None)
def code(name):
    types, gen = NIEMEIER[name]
    out = {(0,) * len(types)}
    front = list(out)
    while front:
        w = front.pop()
        for g in gen:
            u = tuple(add(t, a, b) for t, a, b in zip(types, w, g, strict=True))
            if u not in out:
                out.add(u)
                front.append(u)
    assert len(out)**2 == np.prod([order_of(t) for t in types])
    return sorted(out)


def fill(n, off, shift, cap, weight=None, step=None, total=None):
    """All vectors v_i = step_i k + off_i + shift_i with sum weight v^2 <= cap (and sum weight v = total)."""
    weight = np.ones(n) if weight is None else weight
    step = np.ones(n) if step is None else step
    X, R, S = np.zeros((1, 0)), np.array([float(cap)]), np.zeros(1)
    for i in range(n):
        m = (cap / weight[i])**.5
        o = off[i] + shift[i]
        k = np.arange(np.ceil((-m - o) / step[i] - 1e-9), np.floor((m - o) / step[i] + 1e-9) + 1)
        v = step[i] * k + o
        r = R[:, None] - weight[i] * v[None]**2
        s = S[:, None] + weight[i] * v[None]
        ok = r > -1e-7
        if total is not None:
            left = weight[i + 1:].sum()
            ok &= (total - s)**2 <= left * r + 1e-6
        a, b = np.nonzero(ok)
        X, R, S = np.c_[X[a], v[b]], r[a, b], s[a, b]
    return X, cap - R


def vectors(t, g, shift, cap, cut=None):
    """Vectors of class g of the component + shift, norm <= cap.  cut: None; "L" = orthogonal to the A2; "star" = projected orthogonally to the A2.  Expanded coordinates."""
    n = int(t[1:])
    if t == "E6":
        assert cut is None
        out = []
        for k in range(3):
            cl = (k, (k + g) % 3, (k + 2 * g) % 3)
            y, no = np.zeros((1, 0)), np.zeros(1)
            for i, c in enumerate(cl):
                z, m = fill(3, np.full(3, -c / 3), shift[3 * i:3 * i + 3], cap, total=0)
                a, b = np.nonzero(no[:, None] + m[None] < cap + 1e-7)
                y, no = np.c_[y[a], z[b]], no[a] + m[b]
            out.append((y, no))
        return np.vstack([x[0] for x in out]), np.concatenate([x[1] for x in out])
    d = n + 1 if t[0] == "A" else n
    off = np.full(d, -g / d) if t[0] == "A" else np.full(d, .5 * (g % 2))
    if cut is None:
        x, no = fill(d, off, shift, cap, total=0 if t[0] == "A" else None)
    else:
        w = np.r_[3., np.ones(d - 3)]
        st = np.r_[1. if cut == "L" else 1 / 3, np.ones(d - 3)]
        assert np.ptp(shift[:3]) < 1e-9
        x, no = fill(d - 2, off[2:], shift[2:], cap, w, st, 0 if t[0] == "A" else None)
        x = np.c_[x[:, :1], x[:, :1], x]
    if t[0] == "D":                                                    # parity: number of unit steps from the class representative
        s = np.round((x - shift).sum(1) * 1.).astype(int) if g % 2 == 0 else np.round((x - shift).sum(1) - d / 2).astype(int)
        ok = s % 2 == (g // 2)
        x, no = x[ok], no[ok]
    return x, no


def simple(t):
    n = int(t[1:])
    if t == "E6":
        x, no = vectors(t, 0, np.zeros(9), 2.)
        r = x[no > 1.9]
        f = r @ np.random.default_rng(3).normal(size=9)
        r, f = r[f > 0], f[f > 0]
        bad = (np.abs(r @ r.T - 1) < .01) & (f[None] < f[:, None])
        return r[~bad.any(1)]
    d = n + 1 if t[0] == "A" else n
    e = np.eye(d)
    r = [e[i] - e[i + 1] for i in range(d - 1)]
    return np.array(r if t[0] == "A" else [*r, e[-2] + e[-1]])


def klass(t, x):
    """Class of a weight vector."""
    n = int(t[1:])
    if t[0] == "A":
        return int(round(-x[0] * (n + 1))) % (n + 1) if n else 0
    if t[0] == "D":
        half = abs(x[0] - round(x[0])) > .1
        s = round(x.sum() - (n / 2 if half else 0))
        return int(half) + 2 * (s % 2)
    k = [int(round(-3 * x[3 * i])) % 3 for i in range(3)]
    return (k[1] - k[0]) % 3


@lru_cache(None)
def alcove(t, order=3):
    """All weights x modulo order x (root lattice) up to the Weyl group: [(x, class)]."""
    s = simple(t)
    w = np.linalg.pinv(s).T
    x, no = vectors(t, 0, np.zeros(s.shape[1]), 2.)
    r = np.round(x[no > 1.9] @ np.linalg.pinv(s)).astype(int)
    m = r[r.sum(1).argmax()]
    out = [()]
    for k in m:
        out = [(*a, b) for a in out for b in range((order - sum(p * q for p, q in zip(a, m, strict=False))) // k + 1)]
    return [(np.array(a) @ w, klass(t, np.array(a) @ w)) for a in out]


def first(n, order=3):
    """The choices of x on the A_n of colour and weak: (0^3, 1^2, 2^(n-4)) + 3 (k times a unit) with the mean removed."""
    out = []
    for k in range(n + 1):
        x = np.r_[np.zeros(3), np.ones(2), 2 * np.ones(n - 4)]
        x[:k] += 3
        x -= x.mean()
        out.append((x, klass(f"A{n}", x)))
    return out


def flips(m, fixed, d):
    """Vectors of D_d supported on the coordinates `fixed`, modulo 3 D and signs: integer entries."""
    out = []
    for j in range(len(fixed) + 1):
        for c in (0, 1):
            if not fixed and (j or c):
                continue
            x = np.zeros(d)
            x[fixed[:j]] = 1
            if c:
                x[fixed[0]] += -3 if j else 3
            out.append((x, klass(m, x)))
    return out


def pairs_a(n, k, order=3):
    """x = sum k_i (e - e') on the pairs exchanged by the Weyl part, the first three numbers zero."""
    out = []
    for a in itertools.combinations_with_replacement((0, 1), k):
        x = np.zeros(n + 1)
        for i, v in enumerate(a):
            x[3 + 2 * i], x[4 + 2 * i] = v, -v
        out.append((x, 0))
    return out


def choices(case):
    """[(name of N, index of the component of the removed A2, x vectors, classes)] for a type of half turn."""
    name, i2, blocks = CASES[case]
    types = NIEMEIER[name][0]
    words = set(code(name))
    out = []
    for z in itertools.product(*blocks()):
        x = [None] * len(types)
        g = [0] * len(types)
        for where, (v, c) in z:
            for k, (i, sign) in enumerate(where):
                x[i] = sign * v
                g[i] = c if k == 0 else klass(types[i], sign * v)
        if tuple(g) in words and abs(sum(v @ v for v in x) % 6 - 3) > 2.99:
            out.append(x)
    return name, i2, out


def tag(where, xs):
    return [(where, x) for x in xs]


CASES = {
    # half turn (+, -w, swap with a sign; one coordinate of D4 reversed), A2 in the second A5
    "A5^4D4 a": ("A5^4D4", 1, lambda: [tag([(0, 1)], first(5)), tag([(1, 1)], pairs_a(5, 1)), tag([(2, 1), (3, -1)], alcove("A5")), tag([(4, 1)], flips("D4", [1, 2, 3], 4))]),
    # the same with the A2 in D4 (three coordinates reversed) and -w on the second A5
    "A5^4D4 b": ("A5^4D4", 4, lambda: [tag([(0, 1)], first(5)), tag([(1, 1)], [(np.array([a, -a, b, -b, c, -c], float), 0) for a in (0, 1) for b in range(a + 1) for c in range(b + 1)]), tag([(2, 1), (3, -1)], alcove("A5")), tag([(4, 1)], flips("D4", [3], 4))]),
    # half turn +1 on the four A5 and -1 on D4, A2 in D4
    "A5^4D4 c": ("A5^4D4", 4, lambda: [tag([(0, 1)], first(5)), tag([(1, 1)], alcove("A5")), tag([(2, 1)], alcove("A5")), tag([(3, 1)], alcove("A5")), tag([(4, 1)], flips("D4", [], 4))]),
    "A7^2D5^2 a": ("A7^2D5^2", 2, lambda: [tag([(0, 1)], first(7)), tag([(1, 1)], alcove("A7")), tag([(2, 1)], flips("D5", [4], 5)), tag([(3, 1)], alcove("D5"))]),
    "A7^2D5^2 b": ("A7^2D5^2", 3, lambda: [tag([(0, 1)], first(7)), tag([(1, 1)], alcove("A7")), tag([(2, 1)], alcove("D5")), tag([(3, 1)], flips("D5", [4], 5))]),
    "A7^2D5^2 c": ("A7^2D5^2", 1, lambda: [tag([(0, 1)], first(7)), tag([(1, 1)], pairs_a(7, 2)), tag([(2, 1), (3, 1)], alcove("D5"))]),
    "A9^2D6": ("A9^2D6", 2, lambda: [tag([(0, 1)], first(9)), tag([(1, 1)], alcove("A9")), tag([(2, 1)], flips("D6", [4, 5], 6))]),
    "A11D7E6": ("A11D7E6", 1, lambda: [tag([(0, 1)], first(11)), tag([(1, 1)], flips("D7", [4, 5, 6], 7)), tag([(2, 1)], alcove("E6"))]),
    "A15D9": ("A15D9", 1, lambda: [tag([(0, 1)], first(15)), tag([(1, 1)], flips("D9", [4, 5, 6, 7, 8], 9))]),
}


def states(name, i2, x):
    """(roots of L, their phase 3 r.V mod 3, twisted vectors p + V with norm 2).  Each twisted vector counts three times (E6 point)."""
    types = NIEMEIER[name][0]
    dim = [len(v) for v in x]
    res = []
    for m in (0, 1):
        lists = {}
        for i, t in enumerate(types):
            for g in {w[i] for w in code(name)}:
                lists[i, g] = vectors(t, g, m * x[i] / 3, 2., ("star" if m else "L") if i == i2 else None)
        out = []
        for w in code(name):
            ls = [lists[i, g] for i, g in enumerate(w)]
            if any(len(l[1]) == 0 for l in ls):
                continue
            rest = np.cumsum([l[1].min() for l in ls][::-1])[::-1]
            y, no = np.zeros((1, 0)), np.zeros(1)
            for i, (v, n) in enumerate(ls):
                room = 2 - (rest[i + 1] if i + 1 < len(ls) else 0) + 1e-6
                a, b = np.nonzero(no[:, None] + n[None] < room)
                y, no = np.c_[y[a], v[b]], no[a] + n[b]
            out.append(y[np.abs(no - 2) < 1e-6])
        res.append(np.vstack(out) if out else np.zeros((0, sum(dim))))
    r = res[0]
    ph = r @ np.concatenate(x)
    k = np.round(ph).astype(int)
    assert np.abs(ph - k).max() < 1e-6
    return r, k % 3, res[1]


def algebra(r0):
    """Simple factors [(name, simple roots)] of a closed root set."""
    if not len(r0):
        return []
    f = r0 @ np.random.default_rng(5).normal(size=r0.shape[1])
    P, f = r0[f > 0], f[f > 0]
    G = P @ P.T
    bad = (np.abs(G - 1) < .01) & (f[None] < f[:, None] - 1e-9)
    s = P[~bad.any(1)]
    g = np.abs(s @ s.T) > .5
    left, out = set(range(len(s))), []
    while left:
        c, new = set(), {left.pop()}
        while new:
            c |= new
            new = {int(j) for i in new for j in np.flatnonzero(g[i])} - c
        left -= c
        q = s[sorted(c)]
        pr = np.linalg.pinv(q) @ q
        k, m = len(q), int((np.abs((r0 @ pr) - r0).max(1) < 1e-6).sum())
        nm = f"A{k}" if m == k * (k + 1) else f"D{k}" if m == 2 * k * (k - 1) else {72: "E6", 126: "E7", 240: "E8"}[m]
        out.append((nm, q))
    return sorted(out, key=lambda z: z[0])


def glue_check():
    """For every Niemeier lattice with an A_n (n >= 4): signs and permutations of the components that keep the code, are +1 on one A_n and -1 on another A component, or +1 on it with a D component for the A2."""
    out = {}
    for name, (types, _) in NIEMEIER.items():
        words = set(code(name))
        good = Counter()
        n = len(types)
        opts = []
        for t in types:
            if t[0] == "A":
                opts.append([(1, lambda g: g, "+"), (-1, lambda g, t=t: -g % order_of(t), "-")])
            elif t[0] == "D":
                if t == "D4":
                    opts.append([(1, (lambda g, p=p: (0, *p)[g]), "+" if p == (1, 2, 3) else "x") for p in itertools.permutations((1, 2, 3)) if p in ((1, 2, 3), (3, 2, 1), (1, 3, 2), (2, 1, 3))])
                else:
                    opts.append([(1, lambda g: g, "+"), (-1, lambda g: (0, 3, 2, 1)[g], "x")])
            elif t == "E6":
                opts.append([(1, lambda g: g, "+"), (-1, lambda g: -g % 3, "-")])
            else:
                opts.append([(1, lambda g: g, "+")])
        for p in itertools.permutations(range(n)):
            if any(types[p[i]] != types[i] for i in range(n)) or any(p[p[i]] != i for i in range(n)):
                continue
            for o in itertools.product(*opts):
                if all(tuple(o[i][1](w[p[i]]) for i in range(n)) in words for w in words):
                    lab = "".join(("s" if p[i] != i else "") + o[i][2] for i in range(n))
                    plus = [i for i in range(n) if types[i][0] == "A" and p[i] == i and o[i][2] == "+"]
                    room = [i for i in range(n) if p[i] == i and (types[i][0] == "A" and o[i][2] == "-" or types[i][0] == "D" or types[i] == "E6" and o[i][2] == "-" or types[i] == "E7")]
                    if plus and room:
                        good[lab] += 1
        out[name] = dict(good)
    return out


if __name__ == "__main__":
    for k, v in glue_check().items():
        print(k, v)
    for c in CASES:
        name, i2, xs = choices(c)
        print(c, len(xs), flush=True)
