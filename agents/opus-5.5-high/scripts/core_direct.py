# ruff: noqa: E501, E741
r"""CORE-49: shifts with nothing turned below zero, built directly on every Niemeier lattice minus an A2  (report core-direct.md, R11660 to R11679)

Left lattice L = N minus an A2 (rank 22), right lattice E6 with the turn (1, 1, 2)/6, one shift V with 6V in L and 3 V^2 whole.  Zero: every vector of L* + V, L* + 2V and L + 3V has p^2 >= 2.
Own labels, own glue codes and own norms, independent of sixth_lattices_engine.py and of the stored lists.
A component is a list of coordinates (the three coordinates of the removed A2 are one coordinate u of weight 3) and a class.  Norms are found by hand rules, not by listing vectors.

list NAME DIR   : tables for core_direct.cpp -> DIR/NAME.in ; then  ./core_direct DIR/NAME.in > DIR/NAME.raw
alone NAME DIR [.one] : the same list for A24 and D24, which have one component -> DIR/NAME.raw
reduce NAME DIR : up to translations and automorphisms -> DIR/NAME.zero (json) and DIR/NAME.v, and the tables DIR/NAME.tab for sixth_lattices_scan.cpp and core_depths.cpp (only the labels that occur)
study NAME DIR [.one]  : fields, families, hypercharges, first-order masses, forces left over, meeting of the forces -> DIR/NAME.study
screen NAME DIR [.one] : readings with bound fractions and a first-order up: D = 0, parities, pairs without mass -> DIR/NAME.screen
mates DIR OUT.json : parity of the extra d pairs in the final strings
best, guard NAME DIR -|.one SMALL [READING] : one string in detail; all its matter parities
table DIR OUT.json : everything in one file
One step below zero (n = 1): the union of  ./core_direct NAME.in 1.6666667 2 2 ,  2 1.3333333 2  and  2 2 1  -> NAME.one.raw, then every command with .one
hand            : the bounds of the report
names           : the lattices
"""
import functools
import itertools
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np


# ---------------------------------------------------------------- components
class A:
    """A_n (cut = False) or the complement of an A2 in it (cut = True); class g, or 3 g + k with k the class of the removed A2."""

    def __init__(self, n, cut=False):
        self.n, self.cut, self.D = n, cut, 6 * (n + 1)
        self.w = np.array([3] + [1] * (n - 2) if cut else [1] * (n + 1))
        self.ng, self.N = (3 if cut else 1) * (n + 1), n + 1
        self.free = n - 2 if cut else n + 1

    def add(self, a, b):
        return (a // 3 + b // 3) % self.N * 3 + (a + b) % 3 if self.cut else (a + b) % self.N

    def cls(self, g, k):
        return 3 * g + k if self.cut else g

    def off(self, c):
        g, k = divmod(c, 3) if self.cut else (c, 0)
        o = np.full(len(self.w), -6 * g)
        if self.cut:
            o[0] += 2 * k * self.N
        return o

    def rep(self, c):
        """A vector of class c."""
        o = self.off(c)
        s = int(self.w @ o) // self.D
        o[-1] -= s * self.D
        return o

    def canon(self, x):
        f = x % self.D
        assert self.w @ f % self.D == 0
        return tuple(int(i) for i in ([f[0]] if self.cut else [])) + tuple(sorted(int(i) for i in f[1 if self.cut else 0:]))

    def lift(self, l):
        """A vector with sum zero from a label."""
        x = np.array(l)
        x[-1] -= self.w @ x
        return x

    def labels(self):
        out = []
        for g in range(self.N):
            for m in itertools.combinations_with_replacement(range(6), self.free):
                for U in range(6) if self.cut else (0,):
                    if (sum(m) + 3 * U - g) % 6 == 0 and (not self.cut or (sum(m) + 3 * U - g) % 6 == 0):
                        x = np.array([U] * self.cut + list(m)) * self.N - g            # units 1/D of V: (whole - g/N)/6
                        out.append((self.canon(x), self.cls(g, 0)))
        assert len({l for l, _ in out}) == len(out)
        return out

    def low(self, X, c):
        """Least norm of X + class c, X an array of vectors of sum zero; units 1/D^2."""
        Y = X + self.off(c)
        v = Y[:, 1:] if self.cut else Y
        F = np.sort(v % self.D, 1)
        best = None
        for du in range(-3, 4) if self.cut else (0,):
            u = (Y[:, 0] % self.D) + du * self.D if self.cut else 0
            T = (F.sum(1) + 3 * u) // self.D                              # units to subtract
            a, r = np.divmod(T, self.free)
            Z = F - a[:, None] * self.D - self.D * (np.arange(self.free)[None] >= self.free - r[:, None])
            s = (Z * Z).sum(1) + 3 * u * u
            best = s if best is None else np.minimum(best, s)
        return best

    def ok(self, l, c):
        """Is l (units 1/D, right offsets) in the lattice class c?"""
        return self.w @ l == 0

    def autos(self):
        neg = [self.cls(-(c // 3 if self.cut else c) % self.N, -c % 3 if self.cut else 0) for c in range(self.ng)]
        return [(lambda x: x, list(range(self.ng))), (lambda x: -x, neg)]


class D:
    """D_n or the complement of an A2 in it; classes 0, s, v, c = 0, 1, 2, 3 (times 3 plus k when cut)."""

    def __init__(self, n, cut=False):
        self.n, self.cut, self.D = n, cut, 12
        self.w = np.array([3] + [1] * (n - 3) if cut else [1] * n)
        self.ng = 12 if cut else 4

    def add(self, a, b):
        f = (lambda x, y: x ^ y) if self.n % 2 == 0 else (lambda x, y: (x + y) % 4)
        return f(a // 3, b // 3) * 3 + (a + b) % 3 if self.cut else f(a, b)

    def off(self, c):
        g, k = divmod(c, 3) if self.cut else (c, 0)
        o = np.full(len(self.w), 6 * (g % 2))
        if self.cut:
            o[0] += 4 * k
        return o

    def par(self, c):
        """2 x (sum of the coordinates) mod 4 of the class."""
        g = c // 3 if self.cut else c
        return {0: 0, 2: 2, 1: self.n % 4, 3: (self.n + 2) % 4}[g]

    def rep(self, c):
        o = self.off(c)
        if (self.w @ o // 6 - self.par(c)) % 4:
            o[-1] += 12
        assert (self.w @ o // 6 - self.par(c)) % 4 == 0
        return o

    def canon(self, x):
        """Up to permutations, even sign changes of the free coordinates and the class-0 lattice."""
        h = 1 if self.cut else 0
        p = 0
        y = list(x)
        if self.cut:
            p += int(x[0] // 12)
            y[0] = x[0] % 12
        r = [int(np.floor(z / 12 + .5)) for z in y[h:]]
        v = [int(z - 12 * k) for z, k in zip(y[h:], r, strict=True)]          # in [-6, 6)
        p, s = (p + sum(r)) % 2, sum(z < 0 for z in v) % 2
        a = sorted((abs(z) for z in v), reverse=True)
        gen = {(0, 0)} | ({(1, 0)} if 0 in a else set())
        if 6 in a:
            gen |= {((i + 1) % 2, (j + 1) % 2) for i, j in gen}
        s, p = min(((s + i) % 2, (p + j) % 2) for i, j in gen)
        return (*([int(y[0])] if self.cut else []), *a, s, p)

    def lift(self, l):
        *x, s, p = l
        x = np.array(x)
        if s:
            x[-1] *= -1                                                 # the smallest free coordinate
        x[-1] += 12 * p
        return x

    def labels(self):
        out, f = {}, len(self.w) - self.cut
        for half in (0, 1):
            for m, U in itertools.product(itertools.combinations_with_replacement(range(4 - half), f), range(6) if self.cut else (0,)):
                for e, t in itertools.product((1, -1), (0, 6)):
                    x = [2 * z + half for z in m]
                    x[0] = e * x[0] + 2 * t
                    y = np.array([2 * U + half] * self.cut + x)           # units 1/12: (whole or half)/6
                    z = int(self.w @ y)                                 # 2 x sum of 6V fixes the class
                    g = next(c for c in ((1, 3) if half else (0, 2)) if (z - self.par(3 * c if self.cut else c)) % 4 == 0)
                    out[self.canon(y)] = 3 * g if self.cut else g
        assert all(self.canon(self.lift(l)) == l for l in out)
        return list(out.items())

    def low(self, X, c):
        Y = X + self.off(c)
        k = np.floor(Y / 12 + .5).astype(int)
        r = Y - 12 * k
        s = ((self.off(c) - 12 * k) @ self.w) // 6
        bad = (s - self.par(c)) % 4 != 0
        assert ((s - self.par(c)) % 2 == 0).all()
        base = (r * r) @ self.w
        cost = (self.w * (144 - 24 * np.abs(r))).min(1)
        return base + bad * cost

    def ok(self, l, c):
        return (self.w @ l // 6 - self.par(c)) % 4 == 0

    def autos(self):
        def flip(x):
            x = x.copy()
            x[-1] *= -1
            return x
        n = self.n
        sw = lambda g: {0: 0, 2: 2, 1: 3, 3: 1}[g]                        # noqa: E731
        if not self.cut:
            return [(lambda x: x, [0, 1, 2, 3]), (flip, [0, 3, 2, 1])]
        def neg(x):
            x = x.copy()
            x[0] *= -1
            return x
        one, F = list(range(12)), [3 * sw(c // 3) + c % 3 for c in range(12)]
        G = [3 * (sw(c // 3)) + -c % 3 for c in range(12)]                # three signs change: the spinors are exchanged
        assert n > 3
        return [(lambda x: x, one), (flip, F), (neg, G), (lambda x: flip(neg(x)), [F[i] for i in G])]


class Exc:
    """E6 as three A2, E7 as A7, E8 as D8, with the words of the glue: class g is a union of classes of the parts."""
    WORDS = {"E6": (["A2"] * 3, [[(k, (k + g) % 3, (k + 2 * g) % 3) for k in range(3)] for g in range(3)]),
             "E7": (["A7"], [[(0,), (4,)], [(2,), (6,)]]), "E8": (["D8"], [[(0,), (1,)]])}
    MARKS = {"E6": [1, 1, 2, 2, 2, 3], "E7": [1, 2, 2, 2, 3, 3, 4], "E8": [2, 2, 3, 3, 4, 4, 5, 6]}

    def __init__(self, t):
        self.t, (self.parts, self.words) = t, self.WORDS[t]
        self.p = [comp(x) for x in self.parts]
        self.D, self.ng = self.p[0].D, len(self.words)
        self.o = np.cumsum([0, *[len(c.w) for c in self.p]])
        self.w = np.ones(self.o[-1], int)
        r = np.array(self.near(np.zeros(self.o[-1], int), 0, 2.0001))
        self.r = r[(r * r).sum(1) > 0]
        assert len(self.r) == {"E6": 72, "E7": 126, "E8": 240}[t]
        from nosusy_e6_engine import simple_of
        self.s = simple_of(self.r / self.D)
        self.W = np.linalg.pinv(self.s).T
        co = np.round(np.linalg.lstsq(self.s.T, self.r.T / self.D, rcond=None)[0].T).astype(int)
        self.m, self.hi = co[co.sum(1).argmax()], self.r[co.sum(1).argmax()] / self.D
        assert sorted(self.m) == self.MARKS[t]

    def near(self, x, g, cap):
        """All vectors of class g + x with norm <= cap."""
        cut = [x[a:b] for a, b in zip(self.o, self.o[1:], strict=False)]
        a = [{k: vectors(t, y, k, cap) for k in {w[i] for w in self.words[g]}} for i, (t, y) in enumerate(zip(self.parts, cut, strict=True))]
        return [np.concatenate(y) for w in self.words[g] for y in itertools.product(*[a[i][k] for i, k in enumerate(w)]) if sum(z @ z for z in y) <= cap * self.D**2 + 1e-6]

    def add(self, a, b):
        return (a + b) % self.ng

    def rep(self, g):
        return np.concatenate([c.rep(k) for c, k in zip(self.p, self.words[g][0], strict=True)])

    def canon(self, x):
        x = x / self.D
        while True:
            q = self.s @ x
            i = int(q.argmin())
            if q[i] < -1e-9:
                x = x - q[i] * self.s[i]
            elif self.hi @ x > 1 + 1e-9:
                x = x - (self.hi @ x - 1) * self.hi
            else:
                return tuple(int(z) for z in np.round(6 * q))

    def lift(self, l):
        x = np.array(l) @ self.W * self.D / 6
        y = np.round(x).astype(int)
        assert np.abs(x - y).max() < 1e-6
        return y

    def labels(self):
        out = []
        for a in itertools.product(*[range(6 // k + 1) for k in self.m]):
            if np.dot(a, self.m) <= 6:
                x = 6 * self.lift(a)
                out.append((a, next(g for g in range(self.ng) if self.inlat(x - self.rep(g)))))
        return out

    def inlat(self, x):
        """x in the root lattice?"""
        c = np.linalg.lstsq(self.s.T, x / self.D, rcond=None)[0]
        return np.abs(c - np.round(c)).max() < 1e-6

    def low(self, X, g):
        t = [{k: c.low(X[:, a:b], k) for k in {w[i] for h in self.words for w in h}} for i, (c, a, b) in enumerate(zip(self.p, self.o, self.o[1:], strict=False))]
        return np.min([sum(t[i][k] for i, k in enumerate(w)) for w in self.words[g]], 0)

    def autos(self):
        return [(lambda x: x, list(range(self.ng))), (lambda x: -x, [-g % self.ng for g in range(self.ng)])]


@functools.lru_cache(None)
def comp(t):
    cut = t.endswith("-")
    t = t.rstrip("-")
    return Exc(t) if t[0] == "E" else {"A": A, "D": D}[t[0]](int(t[1:]), cut)


# ---------------------------------------------------------------- lattices: Coxeter number, components, glue (Conway and Sloane, table 16.1; checked below)
NIEMEIER = {
    "A3^8": (4, ("A3",) * 8, [(3, *[(2, 0, 0, 1, 0, 1, 1)[(j - i) % 7] for j in range(7)]) for i in range(7)]),
    "A4^6": (5, ("A4",) * 6, [(1, *[(0, 1, 4, 4, 1)[(j - i) % 5] for j in range(5)]) for i in range(5)]),
    "D4^6": (6, ("D4",) * 6, [(1,) * 6, (2,) * 6, *[(0, *[(0, 2, 3, 3, 2)[(j - i) % 5] for j in range(5)]) for i in range(5)]]),
    "A5^4 D4": (6, ("A5",) * 4 + ("D4",), [(2, 0, 2, 4, 0), (2, 4, 0, 2, 0), (2, 2, 4, 0, 0), (3, 3, 0, 0, 1), (3, 0, 3, 0, 2), (3, 0, 0, 3, 3)]),
    "A6^4": (7, ("A6",) * 4, [(1, 2, 1, 6), (1, 6, 2, 1), (1, 1, 6, 2)]),
    "A7^2 D5^2": (8, ("A7", "A7", "D5", "D5"), [(1, 1, 1, 2), (1, 7, 2, 1)]),
    "A8^3": (9, ("A8",) * 3, [(1, 1, 4), (4, 1, 1), (1, 4, 1)]),
    "D6^4": (10, ("D6",) * 4, [p for p in itertools.permutations(range(4)) if sum(p[i] > p[j] for i in range(4) for j in range(i, 4)) % 2 == 0]),
    "A9^2 D6": (10, ("A9", "A9", "D6"), [(2, 4, 0), (5, 0, 1), (0, 5, 3)]),
    "E6^4": (12, ("E6",) * 4, [(1, 0, 1, 2), (1, 2, 0, 1), (1, 1, 2, 0)]),
    "A11 D7 E6": (12, ("A11", "D7", "E6"), [(1, 1, 1)]),
    "A12^2": (13, ("A12", "A12"), [(1, 5)]),
    "D8^3": (14, ("D8",) * 3, [(1, 2, 2), (2, 1, 2), (2, 2, 1)]),
    "A15 D9": (16, ("A15", "D9"), [(2, 1)]),
    "A17 E7": (18, ("A17", "E7"), [(3, 1)]),
    "D10 E7^2": (18, ("D10", "E7", "E7"), [(1, 1, 0), (3, 0, 1)]),
    "D12^2": (22, ("D12", "D12"), [(1, 2), (2, 1)]),
    "A24": (25, ("A24",), [(5,)]),
    "E8^3": (30, ("E8",) * 3, [(0, 0, 0)]), "D16 E8": (30, ("D16", "E8"), [(1, 0)]),
    "D24": (46, ("D24",), [(1,)]),
}


@functools.lru_cache(None)
def code(name):
    _, T, gl = NIEMEIER[name]
    G = {(0,) * len(T)}
    while (n := G | {tuple(comp(t).add(a, b) for t, a, b in zip(T, x, g, strict=True)) for x in G for g in gl}) != G:
        G = n
    low = [[Q(int(comp(t).low(np.zeros((1, len(comp(t).w)), int), g)[0]), comp(t).D**2) for g in range(comp(t).ng)] for t in T]
    q = [sum(low[i][g] for i, g in enumerate(x)) for x in G if any(x)]
    det = np.prod([9 - int(t[1:]) if t[0] == "E" else int(t[1:]) + 1 if t[0] == "A" else 4 for t in T])
    assert len(G)**2 == det and all(x.denominator == 1 and x % 2 == 0 and x >= 4 for x in q), name     # even, unimodular, no roots besides the components
    return sorted(G)


class Lattice:
    """N minus an A2 of its component number c."""

    def __init__(self, tag):
        self.tag = tag
        name, self.cut = tag.split("-") if "-" in tag else (tag, None)
        self.h, T, _ = NIEMEIER[name]
        i = T.index(self.cut)
        rest = [t for j, t in enumerate(T) if j != i]
        W = [(w[i], [x for j, x in enumerate(w) if j != i]) for w in code(name)]
        if self.cut == "E6":                                            # an A2 of E6 leaves A2 + A2; words (k, k + g, k + 2 g)
            self.T = [*rest, "A2", "A2"]
            self.star = [((*r, k, (k + g) % 3), (k + 2 * g) % 3) for g, r in W for k in range(3)]
        elif self.cut == "E7":                                          # A2 + A5 in E7, words (k, 2 k + 3 g)
            self.T = [*rest, "A5"]
            self.star = [((*r, (2 * k + 3 * g) % 6), k) for g, r in W for k in range(3)]
        elif self.cut == "E8":                                          # A2 + E6 in E8
            self.T = [*rest, "E6"]
            self.star = [((*r, k), k) for g, r in W for k in range(3)]
        else:
            self.T = [*rest, self.cut + "-"]
            self.star = [((*r, 3 * g + k), k) for g, r in W for k in range(3)]
        self.C = [comp(t) for t in self.T]

    @functools.cached_property
    def lab(self):
        if len(self.T) > 1:
            return {t: comp(t).labels() for t in set(self.T)}
        return {self.T[0]: sorted({x for lim in (((5 / 3, 2, 2), (2, 4 / 3, 2), (2, 2, 1)) if ".one" in sys.argv else ((2, 2, 2),)) for x in self.alone(lim)})}

    def alone(self, lim=(2, 2, 2)):
        """One component (A24, D24): only the labels that already satisfy Zero, 3 V^2 whole and the class of 6V, in blocks."""
        c, out = self.C[0], []
        if self.cut[0] == "D":
            lab = c.labels()
            blocks = [(np.array([c.lift(l) for l, _ in lab]), np.array([g for _, g in lab]))]
        else:
            m = np.array(list(itertools.combinations_with_replacement(range(6), c.free)))
            blocks = []
            for g in range(c.N):
                for U in range(6):
                    x = np.c_[np.full(len(m), U), m][(m.sum(1) + 3 * U - g) % 6 == 0] * c.N - g
                    x[:, -1] -= x @ c.w
                    blocks.append((x, np.full(len(x), 3 * g)))
        good = {w[0] for w, j in self.star if j == 0}
        for X, G in blocks:
            q = 3 * ((X * X) @ c.w) / c.D**2
            keep = np.isin(G, list(good)) & (np.abs(q - np.round(q)) < 1e-6)
            X, G = X[keep], G[keep]
            for w, j in sorted(self.star, key=lambda z: z[0] != (0,)):
                for m_ in (1, 2, 3) if j == 0 else (1, 2):
                    k = c.low(m_ * X, w[0]) >= lim[m_ - 1] * c.D**2 - 1e-6
                    X, G = X[k], G[k]
            out += [(c.canon(x), int(g)) for x, g in zip(X, G, strict=True)]
        return out

    def maps(self):
        """Translations by L* and automorphisms: (source position, function on vectors, position by position)."""
        S = dict(self.star)
        gen = [(tuple(range(len(self.T))), [functools.partial(np.add, c.rep(g)) for c, g in zip(self.C, w, strict=True)]) for w in S if any(w)]
        for p in itertools.permutations(range(len(self.T))):
            if any(self.T[i] != self.T[p[i]] for i in range(len(p))):
                continue
            for a in itertools.product(*[range(len(c.autos())) for c in self.C]):
                f = [c.autos()[i] for c, i in zip(self.C, a, strict=True)]
                im = [(tuple(f[i][1][w[p[i]]] for i in range(len(p))), j) for w, j in self.star]
                if all(w in S for w, _ in im) and any(all(S[w] == e * j % 3 for w, j in im) for e in (1, 2)):
                    gen.append((p, [x[0] for x in f]))
        return gen

    def group(self):
        """All products: automorphism, then translation."""
        n = len(self.T)
        ident = [(tuple(range(n)), [lambda x: x] * n)]
        M = self.maps()
        t = len(self.star) - 1                                          # the translations come first
        return [(p, [functools.partial(lambda a, b, x: b(a(x)), u, v) for u, v in zip(f, g, strict=True)]) for p, f in M[t:] for _, g in ident + M[:t]]


ALL = [n + "-" + t for n, (_, T, gl) in NIEMEIER.items() if gl for t in dict.fromkeys(T)]


def low_table(t):
    """nmin[label][m - 1][class], in ordinary units."""
    c = comp(t)
    X = np.array([c.lift(l) for l, _ in c.labels()])
    return np.stack([np.stack([c.low(m * X, g) for g in range(c.ng)], 1) for m in (1, 2, 3)], 1) / c.D**2, ((X * X) @ c.w) / c.D**2


def write(tag, D):
    L = Lattice(tag)
    order = sorted(range(len(L.T)), key=lambda i: len(L.lab[L.T[i]]))      # few labels first
    first = order[0]
    num = {l: k for k, (l, _) in enumerate(L.lab[L.T[first]])}
    c = L.C[first]
    probe = [c.lift(l) for l in list(num)[::max(1, len(num) // 40)]]
    G = {tuple(c.canon(f[first](x)) for x in probe): f[first] for p, f in L.maps() if p[first] == first and len(order) > 1}.values()      # each different map once
    reps = [k for l, k in num.items() if all(num[c.canon(f(c.lift(l)))] >= k for f in G)]
    with open(D / (tag.replace(" ", "_") + ".in"), "w") as f:
        print(len(order), *order, file=f)
        for i in order:
            n, v2 = low_table(L.T[i])
            print(len(n), n.shape[2], file=f)
            for (_, g), a, b in zip(L.lab[L.T[i]], n, v2, strict=True):
                print(g, repr(float(b)), *[f"{x:.12g}" for x in a.ravel()], file=f)
        print(len(L.star), file=f)
        for w, j in L.star:
            print(*[w[i] for i in order], j, file=f)
        print(len(reps), *reps, file=f)
    print(tag, "h", L.h, "labels", {t: len(x) for t, x in L.lab.items()}, "words", len(L.star), "first", len(reps), "order", order, flush=True)


def reduce(tag, D, one=""):
    L = Lattice(tag)
    raw = {tuple(map(int, l.split())) for l in open(D / (tag.replace(" ", "_") + one + ".raw"))}
    if one:
        raw -= {tuple(map(int, l.split())) for l in open(D / (tag.replace(" ", "_") + ".raw"))}
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    G, X = L.group(), np.array(sorted(raw), dtype=np.int64)
    if not raw:
        return L, []
    num = [{l: k for k, (l, _) in enumerate(L.lab[t])} for t in L.T]
    base = np.cumprod([1] + [len(x) for x in num[:0:-1]], dtype=object)[::-1].astype(np.int64)
    code_ = X @ base                                                    # increasing, because the rows are sorted
    use = [np.unique(X[:, i]) for i in range(X.shape[1])]
    memo, I, J = {}, [], []
    for p, f in G:
        im = np.empty_like(X)
        for i in range(X.shape[1]):
            q = p[i]
            pts = [L.C[q].lift(L.lab[L.T[q]][k][0]) for k in use[q]] if (q, "x") not in memo else memo[q, "x"]
            memo[q, "x"] = pts
            sig = (i, q, tuple(L.C[i].canon(f[i](x)) for x in pts[:12]), tuple(L.C[i].canon(f[i](x)) for x in pts[-12:]))      # equal maps are computed once
            if sig not in memo:
                memo[sig] = np.array([num[i].get(L.C[i].canon(f[i](x)), -1) for x in pts])
            im[:, i] = memo[sig][np.searchsorted(use[q], X[:, q])]
        c = im @ base
        k = np.minimum(np.searchsorted(code_, c), len(c) - 1)            # the list holds at least one member of each orbit, not all: G is the whole group, so one step is enough
        hit = np.flatnonzero(code_[k] == c)
        I.append(hit)
        J.append(k[hit])
    I, J = np.concatenate(I), np.concatenate(J)
    n, lab = connected_components(coo_matrix((np.ones(len(I), np.int8), (I, J)), shape=(len(X),) * 2), directed=False)
    first = np.unique(lab, return_index=True)[1]
    print(tag, one, "raw", len(raw), "maps", len(G), "inequivalent", n, flush=True)
    return L, [tuple(int(z) for z in X[i]) for i in sorted(first)]


def vectors(t, x, g, cap):
    """All vectors of class g + x with norm <= cap (ordinary units), as arrays in units 1/D."""
    c = comp(t)
    if t[0] == "E":
        return c.near(x, g, cap)
    o, lim, out = c.off(g), cap * c.D**2 + 1e-6, []

    def go(i, l, n):
        if i == len(o):
            l = np.array(l)
            if c.ok(l, g):
                out.append(l + x)
            return
        r = int(((lim - n) / c.w[i])**.5) + 1
        a = -((r + int(o[i] + x[i])) // c.D)
        for k in range(a - 1, (r - int(o[i] + x[i])) // c.D + 2):
            z = int(o[i] + k * c.D)
            m = n + int(c.w[i]) * (z + int(x[i]))**2
            if m <= lim:
                go(i + 1, [*l, z], m)
    go(0, [], 0)
    return out


def flat(t, x):
    """Orthonormal coordinates."""
    c = comp(t)
    return np.repeat(np.asarray(x, float).reshape(-1, len(c.w)), c.w, axis=1) / c.D


@functools.lru_cache(None)
def frame(t):
    """Roots and a basis (simple roots, then one lattice vector for the U(1) of a cut component)."""
    from nosusy_e6_engine import simple_of
    c = comp(t)
    r = flat(t, vectors(t, np.zeros(len(c.w), int), 0, 2.0001))
    r = r[(r * r).sum(1) > 1]
    s = simple_of(r) if len(r) else r
    if t.endswith("-"):                                                  # vectors with u = 1 complete the basis
        n = len(c.w)
        for e in ([1, 1], [1, -1]) if t[0] == "D" else ([1, -1, -1, -1], [1, -1, -2], [1, -3]):
            if len(e) <= n:
                x = np.vstack([s.reshape(-1, r.shape[1]), flat(t, np.array(e + [0] * (n - len(e))) * c.D)])
                s = x if np.linalg.matrix_rank(x) == len(x) else s
    assert np.linalg.matrix_rank(s) == len(s) == len(c.w) - {"A": 1, "D": 0}.get(t[0], {"E6": 3, "E7": 1, "E8": 0}.get(t))
    return r, s


def dump(L, V, path):
    """Tables of sixth_lattices_engine.dump with only the labels that occur in the list V; returns the renumbered list."""
    import sixth_lattices_engine as S
    from nosusy_z3_class import algebra
    A6, R = S.ST.Lx.S, []
    for a in range(6):
        for c, k, r, b, e, ph in S.RIGHT[a]:
            h = r + S.FLOW
            if abs(e) < S.TOL and not b and r[0] > 0 and not (a == 0 and h[1:].sum() > 2.9):
                R.append((a, c, ph, *np.round(6 * A6 @ k).astype(int), *np.round(6 * h[1:]).astype(int)))
    ts = sorted(set(L.T))
    use = {t: sorted({v[i] for v in V for i in range(len(L.T)) if L.T[i] == t}) for t in ts}
    with open(path, "w") as f:
        print(S.ST.x @ S.ST.x + S.ST.s @ S.ST.s, file=f)
        print(len(R), file=f)
        for r in R:
            print(*r, file=f)
        print(len(ts), file=f)
        for t in ts:
            c, (r, s) = comp(t), frame(t)
            print(len(s), len(use[t]), c.ng, file=f)
            print(*(s @ s.T).ravel().round(9), file=f)
            for i in use[t]:
                x = c.lift(L.lab[t][i][0])
                v = flat(t, x)[0]
                q = r @ v
                al = algebra(r[np.abs(q - np.round(q)) < 1e-6])
                print(v @ v, len(al), file=f)
                for nm, y in al:
                    co = np.round(np.linalg.lstsq(s.T, y.T, rcond=None)[0].T).astype(int)
                    print(nm, len(y), *co.ravel(), file=f)
                for a in range(6):
                    for g in range(c.ng):
                        y = flat(t, vectors(t, a * x, g, 2.00001))
                        d, n, p = 6 * y @ s.T, (y * y).sum(1), y @ v
                        assert np.abs(d - np.round(d)).max(initial=0) < 1e-5
                        print(len(y), file=f)
                        for j in np.argsort(n, kind="stable"):
                            print(*np.round(d[j]).astype(int), repr(float(n[j])), repr(float(p[j])), file=f)
        print(len(L.T), *[ts.index(t) for t in L.T], file=f)
        print(len(L.star), file=f)
        for w, j in L.star:
            print(*w, j, file=f)
    return [tuple(use[t].index(x) for t, x in zip(L.T, v, strict=True)) for v in V]


# ---------------------------------------------------------------- particles: a second program for the scan, and the filter of the extra forces
@functools.lru_cache(None)
def right():
    """Massless right states with one hand: power of the turn, class, phase, E6 charge k, H-momentum."""
    import sixth_lattices_engine as S
    out = []
    for a in range(6):
        for c, k, r, b, e, ph in S.RIGHT[a]:
            h = r + S.FLOW
            if abs(e) < S.TOL and not b and r[0] > 0 and not (a == 0 and h[1:].sum() > 2.9):
                out.append((a, c, ph, np.round(6 * k, 6), np.round(6 * h[1:]).astype(int)))
    return S.ST.x @ S.ST.x + S.ST.s @ S.ST.s, out


def chirals(L, v):
    """Left-handed massless fields (each with its scalar): left charge, power, right charge, H-momentum."""
    rn, R = right()
    X = [L.C[i].lift(L.lab[t][k][0]) for i, (t, k) in enumerate(zip(L.T, v, strict=True))]
    x = np.concatenate([flat(t, y)[0] for t, y in zip(L.T, X, strict=True)])
    memo, out = {}, []

    def near(i, a, g):
        if (i, a, g) not in memo:
            y = flat(L.T[i], vectors(L.T[i], a * X[i], g, 2.00001))
            memo[i, a, g] = y, (y * y).sum(1)
        return memo[i, a, g]
    for a in range(6):
        Ra = [r for r in R if r[0] == a]
        for w, j in L.star:
            Rj = [r for r in Ra if r[1] == j]
            if not Rj:
                continue
            P, n = np.zeros((1, 0)), np.zeros(1)
            for i, g in enumerate(w):
                y, m = near(i, a, g)
                k, l = np.nonzero(n[:, None] + m[None] < 2.00001)
                P, n = np.c_[P[k], y[l]], n[k] + m[l]
            P = P[np.abs(n - 2) < 1e-5]
            for r in Rj:
                f = P @ x + r[2] - a * (x @ x - rn) / 2
                out += [(p, a, r[3], r[4]) for p in P[np.abs(f - np.round(f)) < 1e-5]]
    return x, out


def gauge(L, x):
    """Roots left unbroken."""
    out, k = [], 0
    for t in L.T:
        r = frame(t)[0]
        z = np.pad(r, ((0, 0), (k, len(x) - k - r.shape[1])))
        out.append(z[np.abs(z @ x - np.round(z @ x)) < 1e-6])
        k += r.shape[1]
    return np.vstack(out)


def net(P, c, w):
    """(3, 2) minus (3bar, 2) and the numbers."""
    a, b = np.round(P @ c.T).astype(int), np.round(P @ w[0]).astype(int)
    return int(((a == (1, 0)).all(1) & (b == 1)).sum()), int(((a == (0, 1)).all(1) & (b == 1)).sum())


def level(N, t):
    """Largest set of neutral fields that can be switched on together with every D term of the Cartan charges zero: sum n_i q_i = - trace, n_i >= 0.  Exact for abelian forces; for hidden non-abelian ones it is only the Cartan part."""
    from scipy.optimize import linprog
    n = len(N)
    if not n:
        return None
    U, sv, _ = np.linalg.svd(np.vstack([N, t]).T, full_matrices=False)
    A = np.round((U[:, sv > 1e-6].T @ np.vstack([N, t]).T), 9)
    r = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n), A_eq=np.c_[A[:, :-1], np.zeros((len(A), n))], b_eq=-A[:, -1], bounds=[(0, None)] * n + [(0, .01)] * n, method="highs")
    return r.x[n:] > 1e-6 if r.status == 0 else None


def extra(P, al, ic, iw, Y, flat_only=False):
    """Forces that no massless scalar neutral under colour, weak force and Y can switch off, besides Y and the hidden non-abelian ones: number, kinds of known particle whose net copies feel them, is one of them B - L, is one of them anomalous."""
    from collections import Counter
    c, w = al[ic][1], al[iw][1][0]
    n, m = net(P, c, w[None])
    if m > n:
        c = c[::-1]
    sm = np.vstack([c, w, Y])
    N = P[(np.abs(P @ sm.T) < 1e-4).all(1)]
    if flat_only:                                                       # only the fields allowed by D = 0
        on = level(N, P.sum(0))
        if on is None:
            return None
        N = N[on]
    hid = [s for i, (_, s) in enumerate(al) if i not in (ic, iw)]
    B = np.vstack([N, sm, *hid])
    _, sv, vt = np.linalg.svd(np.vstack([B, np.zeros((1, P.shape[1]))]))
    K = vt[(sv > 1e-6).sum():]
    K = K[np.linalg.norm(K @ P.T, axis=1) > 1e-6] if len(K) else K
    if not len(K):
        return {"neutral": len(N), "left": 0, "felt by": "", "B - L": False, "anomalous": False}
    M = K @ P.T
    u, sv, _ = np.linalg.svd(M, full_matrices=False)
    K = u.T[sv > 1e-6] @ K
    tr = K @ P.sum(0)
    free = K if np.abs(tr).max() < 1e-5 else np.linalg.svd(tr[None])[2][1:] @ K      # combinations without anomaly
    x = np.round(P @ np.c_[c.T, w, 6 * Y], 4)
    acts, rows, val = "", [], []
    for nm, a, bl in (("Q", (1, 0, 1, 1), 1 / 3), ("u", (0, 1, 0, -4), -1 / 3), ("d", (0, 1, 0, 2), -1 / 3), ("L", (0, 0, 1, -3), -1), ("e", (0, 0, 0, 6), 1)):
        o = (a[1], a[0], a[2], -a[3])
        g, q = Counter(), np.round(P @ free.T, 4) + 0.
        for i in range(len(P)):
            if np.abs(x[i] - a).max() < 1e-3:
                g[tuple(q[i])] += 1
            if np.abs(x[i] - o).max() < 1e-3:
                g[tuple(-q[i] + 0.)] -= 1
        h = [z for z, k in g.items() if k]
        assert sum(g.values()) == 3, (nm, sum(g.values()))
        acts += nm * bool(len(free) and min(np.abs(z).max() for z in h) > 1e-4)
        rows += [(*z, a[3] / 6) for z in h]
        val += [bl] * len(h)
    rows, val = np.array(rows), np.array(val)
    good = bool(len(free) and np.abs(rows @ np.linalg.lstsq(rows, val, rcond=None)[0] - val).max() < 1e-3)
    return {"neutral": len(N), "left": len(free), "felt by": acts, "B - L": good, "anomalous": len(free) < len(K)}


def orders(ch, al, ic, iw, Y, flat_only=True):
    """Extra pairs as (kind, 6Y, number) for the running of the forces, and how many fields of each kind stay without a first-order mass with every allowed neutral field switched on (couplings drawn once: a generic rank, an upper bound of the masses)."""
    from collections import defaultdict
    P = np.array([c[0] for c in ch])
    c, w = al[ic][1], al[iw][1][0]
    n, m = net(P, c, w[None])
    if m > n:
        c = c[::-1]
    a, b, y = np.round(P @ c.T).astype(int), np.round(P @ w).astype(int), np.round(6 * P @ Y, 2) + 0.
    neutral = np.flatnonzero((a == 0).all(1) & (b == 0) & (np.abs(y) < 1e-3))
    if flat_only:
        on = level(P[neutral], P.sum(0))
        neutral = neutral[on] if on is not None else neutral[:0]
    key = lambda p, k, h: (*np.round(p, 3) + 0., *np.round(k, 3) + 0., *(int(z) for z in h))       # noqa: E731
    H, rng = defaultdict(list), np.random.default_rng(2)
    for i in neutral:
        H[key(*ch[i][:1], *ch[i][2:])].append(i)
    pairs, light = [], {}
    for nm, x, zs in (("(3,2)", (1, 0), (1, -1)), ("(3,1)", (1, 0), (0, 0)), ("(1,2)", (0, 0), (1, -1)), ("(1,1)", (0, 0), (0, 0))):
        I, J = (a == x).all(1) & (b == zs[0]), (a == (-x[0], 0)).all(1) & (b == zs[1])
        for q in sorted({*y[I], *(-y[J])}):
            if nm[1] == "1" and (q < 0 or nm == "(1,1)" and q == 0):
                continue
            X, Z = np.flatnonzero(I & (np.abs(y - q) < .02)), np.flatnonzero(J & (np.abs(y + q) < .02))
            M = np.zeros((len(X), len(Z)))
            for s, i in enumerate(X):
                for t, j in enumerate(Z):
                    k = len(H.get(key(-ch[i][0] - ch[j][0], -ch[i][2] - ch[j][2], 6 - ch[i][3] - ch[j][3]), ()))
                    M[s, t] = rng.normal() if k else 0.
            r = np.linalg.matrix_rank(M) if M.size else 0
            half = nm == "(1,2)" and q == 0
            n = len(X) / 2 if half else min(len(X), len(Z))
            light[f"{nm} {q:g}"] = [n, float(n - r / (1 + half))]
            n -= nm == "(1,2)" and q == 3
            if n:
                pairs.append((nm, float(q), n, 0))
    return pairs, light


def study(tag, DIR, one=""):
    """Every shift of the list: forces, net (3, 2) for every place of colour and weak force; every hypercharge of the scan: k_Y again, families, extra forces."""
    from nosusy_z3_class import algebra
    L, st = Lattice(tag), DIR / (tag.replace(" ", "_") + one)
    lab = {t: {l: k for k, (l, _) in enumerate(x)} for t, x in L.lab.items()}
    d = json.load(open(f"{st}.zero"))
    small = [tuple(map(int, l.split())) for l in open(f"{st}.v")]
    sol = {}
    for l in open(f"{st}.s"):
        f = [x.split() for x in l.split("|")]
        sol.setdefault(tuple(map(int, f[0])), []).append(f)
    dep = {tuple(map(int, l.split("|")[0].split())): l.split("|") for l in open(f"{st}.out")}
    basis = [frame(t)[1] for t in L.T]
    out, meet = [], {}
    for V, v in zip(d["V"], small, strict=True):
        if one and v not in sol:                                        # lists with one step below zero: only those with a hypercharge
            continue
        i = [lab[t][tuple(z)] for t, z in zip(L.T, V, strict=True)]
        x, ch = chirals(L, i)
        P = np.array([c[0] for c in ch])
        al = algebra(gauge(L, x))
        t = P.sum(0)
        f = 22 + int(dep[v][1])
        assert len(gauge(L, x)) + 22 == f
        r = {"V": V, "small": v, "forces": f, "strict": " 3,1" not in dep[v][4], "groups": "+".join(sorted(n for n, _ in al)), "fields": len(ch), "anomaly": abs(float(t @ t)) > 1e-6}
        G = np.random.default_rng(1).normal(size=len(x))                 # one check of the anomalies: cube sum fixed by the trace
        G = G @ np.linalg.pinv(P, 1e-9) @ P
        r["check"] = abs(float(((P @ G)**3).sum() - G @ G * (t @ G) / 4)) < 1e-5 * float(np.abs(P @ G).max()**3 * len(P))
        r["net Q"] = sorted({abs(a - b) for i, (n, c) in enumerate(al) if n == "A2" for m, w in al if m == "A1" for a, b in [net(P, c, w)]})
        r["Y"] = []
        for f in sol.get(v, []):
            y, k = np.array(f[9], float), 0
            Y = []
            for s in basis:
                Y.append(y[k:k + len(s)] @ s)
                k += len(s)
            Y = np.concatenate(Y)
            ky = 2 * float(Y @ Y)
            assert abs(ky - float(f[4][0])) < 1e-3
            pos = []
            for q in (f[1], f[2]):                                      # the factor of the scan inside the list of factors
                j, u = int(q[0]), int(q[1])
                k0 = sum(b.shape[1] for b in basis[:j])
                rt = frame(L.T[j])[0]
                xs = x[k0:k0 + rt.shape[1]]
                z = algebra(rt[np.abs(rt @ xs - np.round(rt @ xs)) < 1e-6])[u][1]
                z = np.pad(z, ((0, 0), (k0, len(x) - k0 - z.shape[1])))
                pos.append(next(i for i, (_, s) in enumerate(al) if len(s) == len(z) and np.abs(z @ np.linalg.pinv(s) @ s - z).max() < 1e-6))
            nums = dict(zip(("Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "lep1", "frac", "loose"), map(int, f[5] + f[6] + f[7]), strict=True))
            pr, light = orders(ch, al, *pos, Y)
            if str((round(ky, 4), pr)) not in meet:
                from sixth_lattices_forces import largest
                meet[str((round(ky, 4), pr))] = largest(ky, pr)
            r["Y"].append({"meet": meet[str((round(ky, 4), pr))], "pairs, without first-order mass": light, "kY": round(ky, 5), "free": int(f[4][1]) // 10, "place": pos, **nums, "extra": extra(P, al, *pos, Y), "with D = 0": extra(P, al, *pos, Y, True), "y": [round(float(q), 6) for q in y]})
        out.append(r)
    json.dump({"lattice": tag, "h": L.h, "components": L.T, "list": out}, open(f"{st}.study", "w"))
    fs = [r["forces"] for r in out if r["strict"]]
    print(tag, "h", L.h, ":", len(out), "shifts, strict", len(fs), sorted(set(fs)), "; colour and weak apart", sum(bool(r["net Q"]) for r in out), "; net Q", sorted({q for r in out for q in r["net Q"]}), "; anomalies", all(r["check"] for r in out), flush=True)
    for r in out:
        for y in sorted(r["Y"], key=lambda y: y["kY"]):
            print("  ", r["small"], r["forces"], r["groups"], "strict" * r["strict"], {k: z for k, z in y.items() if k != "y"})


def model(L, i, al, ic, iw, Y):
    """The object used by the programs of sixth-susy, with our fields."""
    import sixth_susy_vacuum as VAC
    from nosusy_e6_scan import orient
    from sixth_susy_yukawa import Model
    VAC.key = lambda v: tuple(np.round(5040 * v).astype(int).tolist())   # exact for sevenths and for 1/48
    x, ch = chirals(L, i)
    M = object.__new__(Model)
    M.L, M.V, M.g, M.al, M.ch = L, i, gauge(L, x), al, ch
    M.P, M.K = np.array([c[0] for c in ch]), np.array([c[1] for c in ch])
    M.k, M.h = np.array([c[2] for c in ch]) / 6, np.array([c[3] for c in ch]) / 6
    M.ic, M.iw = ic, iw
    M.c, M.nQ = orient(M.P, al[ic][1], al[iw][1])
    M.w, M.X = al[iw][1], np.c_[M.P, M.k, M.h]
    M.set(Y)
    return M


def rebuild(L, d, r, y):
    """The model of one stored reading."""
    from nosusy_z3_class import algebra
    lab = {t: {tuple(l): k for k, (l, _) in enumerate(x)} for t, x in L.lab.items()}
    i = [lab[t][tuple(z)] for t, z in zip(L.T, r["V"], strict=True)]
    Y, k = [], 0
    for t in L.T:
        s = frame(t)[1]
        Y.append(np.array(y["y"][k:k + len(s)]) @ s)
        k += len(s)
    x, _ = chirals(L, i)
    return model(L, i, algebra(gauge(L, x)), *y["place"], np.concatenate(Y))


def screen(tag, DIR, one="", most=60):
    """Readings with bound fractions and a first-order up mass: D = 0 with neutral singlets of the binding forces, matter parity, pairs that never get a mass, forces left over."""
    from sixth_susy_parity import Even, parities
    from sixth_susy_parity import pairs as even_pairs
    from sixth_susy_vacuum import Vac, centre
    one = "" if one == "-" else one
    L, st = Lattice(tag), DIR / (tag.replace(" ", "_") + one)
    d, out = json.load(open(f"{st}.study")), []

    def rest(M, v, names):
        B = np.vstack([M.c, M.w, M.Y, v.p[v.i], *[M.al[int(z.split(":")[1])][1] for z in names]])
        return 22 - int(np.linalg.matrix_rank(B, tol=1e-6))
    for r in d["list"]:
        done = set()
        for y in sorted(r["Y"], key=lambda y: (y["kY"], y["free"])):
            k = (y["kY"], *[y[n] for n in ("Qb", "xu", "xd", "xe", "L", "N", "up", "up1", "down", "lep", "frac")])
            if y["loose"] or not y["up"] or k in done:
                continue
            done.add(k)
            M = rebuild(L, d, r, y)
            C, b = centre(M), None
            for names, _ in C[:8]:
                v = Vac(M, names)
                if not len(v.p) or not v.solvable():
                    continue
                v.prepare()
                p = v.pairs()
                b = {"binding": names, "never massive": [x for x in p if x[3]], "U(1) left": rest(M, v, names), "quarks": v.quarks(), "parities": 0, "good parities": 0}
                E, X, Z = parities(M) if len(L.T) else (0, 0, ())
                b["parities"], seen, res = len(Z), set(), []
                N = M.at["N"]
                for z in Z:
                    odd = (X @ z % 2).astype(bool)
                    if odd.tobytes() in seen or len(seen) >= most:
                        continue
                    seen.add(odd.tobytes())
                    e = Even(M, odd, names)
                    if len(e.p) and e.solvable():
                        e.prepare()
                        q = even_pairs(e, odd)
                        res.append((rest(M, e, names), sum(x[3] for x in q), int((~odd[N]).sum()), [x for x in q if x[3]]))
                b["with parity and D = 0"] = len(res)
                b["best parity"] = min(res, key=lambda x: (x[0], x[1])) if res else None
                break
            out.append({"small": r["small"], "V": r["V"], "groups": r["groups"], "forces": r["forces"], "D = 0": b, "bound by": len(C)} | {n: y[n] for n in ("kY", "free", "meet", "Qb", "xu", "xd", "xe", "L", "Hu", "up", "up1", "down", "down1", "lep", "frac")})
            print(tag, {k: v for k, v in out[-1].items() if k != "V"}, flush=True)
    json.dump(out, open(f"{st}.screen", "w"))


def best(tag, DIR, one, small, which=0):
    """One string in detail: origin of the fields, parities, least number of neutral values in every mass and in the proton terms."""
    from collections import Counter

    from low_ky_orders import Light
    from m33_orders import Terms, ints
    from sixth_susy_flat import mirrors
    from sixth_susy_parity import parities
    from sixth_susy_vacuum import Vac, centre
    one = "" if one == "-" else one
    L, st = Lattice(tag), DIR / (tag.replace(" ", "_") + one)
    d = json.load(open(f"{st}.study"))
    r = next(r for r in d["list"] if r["small"] == list(map(int, small.split(","))))
    y = sorted(r["Y"], key=lambda y: (y["kY"], y["free"]))[int(which)]
    M = rebuild(L, d, r, y)
    a = M.at
    print(tag, r["V"], r["groups"], {k: v for k, v in y.items() if k != "y"})
    print("fields by power of the turn:", {k: dict(Counter(M.K[a[k]].tolist())) for k in ("Q+", "~Q-", "u", "d", "~d", "e", "~e", "L-", "Hu-", "N")})
    print("right charges of Q:", [np.round(M.h[j], 2).tolist() for j in a["Q+"]], "different left charges:", len({tuple(np.round(M.P[j], 4)) for j in a["Q+"]}))
    C = centre(M)
    print("hidden forces that bind the fractional charges:", [n for n, _ in C[:4]])
    v = None
    for n, _ in C[:12]:
        v = Vac(M, n)
        if len(v.p) and v.solvable():
            break
        v = None
    if v:
        v.prepare()
        print("D = 0 with neutral singlets of", n, ":", len(v.i), "charges on; pairs (kind, 6Y, number, never massive):", v.pairs(), "; every up, down quark massive for so many choices of the Higgs:", v.quarks())
        on = [f for k in v.i for f in v.kinds[k]]
    else:
        print("no D = 0 with singlets of the binding forces; every neutral field is used below")
        on = list(a["N"])
    try:
        print("matter parities:", len(parities(M)[2]))
    except AssertionError:
        print("matter parities: the program does not take these charges")
    S = Light.__new__(Light)
    B = np.vstack([M.c, M.w])
    out = np.eye(M.P.shape[1]) - np.linalg.pinv(B) @ B
    S.w, S.X, S.Xs = M.P.shape[1], np.c_[ints(70 * M.P), ints(np.c_[M.k, M.h])], np.c_[ints(70 * M.P @ out), ints(np.c_[M.k, M.h])]
    assert np.abs(np.c_[5040 * M.P, 72 * M.k, 72 * M.h] - S.X).max() < 1e-3
    T = Terms(S, on, 3)
    for n, F in {"Q u H_u": ("Q+", "u", "Hu-"), "Q d H_d": ("Q-", "d", "L+"), "e L H_d": ("e", "L-", "L+"), "H_u with L or H_d": ("L-", "Hu+"), "Q L d": ("Q+", "L-", "d"), "u d d": ("u", "d", "d"), "u u d e": ("u", "u", "d", "e"), "Q Q Q L": ("Q+", "Q+", "Q-", "L-")}.items():
        c = Counter(T.least(z, singlet=True) for z in itertools.product(*[a[k] for k in F]))
        print("neutral values needed (up to 3):", n, {str(k): c[k] for k in sorted(c, key=str)}, flush=True)
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching
    for nm, q, A_, B_ in mirrors(M):
        G = [[T.least((i, j)) for j in B_] for i in A_]
        c = Counter(z for g in G for z in g)
        if len(A_) and len(B_):                                         # pairs that can be heavy with 1, up to 2, up to 3 values: matching of the allowed entries, an upper bound
            c["heavy"] = [int((maximum_bipartite_matching(csr_matrix(np.array([[z is not None and z <= n for z in g] for g in G]))) >= 0).sum()) for n in (1, 2, 3)]
        print("pair", nm, f"6Y = {q:g}", len(A_), len(B_), {str(k): c[k] for k in sorted(c, key=str)}, flush=True)


def guard(tag, DIR, one, small, which=0):
    """Every matter parity of one string: D = 0 with even neutral fields only, forces left over, pairs without mass, even Higgs fields that give mass to all up and all down quarks, and the first-order up."""
    from collections import Counter

    from sixth_susy_parity import Even, higgs, parities
    from sixth_susy_parity import pairs as even_pairs
    from sixth_susy_vacuum import centre
    L, st = Lattice(tag), DIR / (tag.replace(" ", "_") + one)
    d = json.load(open(f"{st}.study"))
    r = next(r for r in d["list"] if r["small"] == list(map(int, small.split(","))))
    M = rebuild(L, d, r, sorted(r["Y"], key=lambda y: (y["kY"], y["free"]))[int(which)])
    a, seen, res = M.at, set(), []
    n = centre(M)[0][0]
    fixed = np.vstack([M.c, M.w, M.Y, *[M.al[int(z.split(":")[1])][1] for z in n]])
    _, X, Z = parities(M)
    for z in Z:
        odd = (X @ z % 2).astype(bool)
        if odd.tobytes() in seen:
            continue
        seen.add(odd.tobytes())
        v = Even(M, odd, n)
        if not len(v.p) or not v.solvable():
            continue
        v.prepare()
        q = even_pairs(v, odd)
        P = M.P
        T = v.table
        up = [int(v.match(T(a["Q+"], a["u"], P[h]))) for h in a["Hu-"] if not odd[h]]
        top = [bool(first(M, "Q+", "u", h)) for h in a["Hu-"] if not odd[h]]
        dn = [int(v.match(T(a["Q-"], a["d"], P[h]))) for h in a["L+"] if not odd[h]]
        res.append((22 - int(np.linalg.matrix_rank(np.vstack([fixed, v.p[v.i]]), tol=1e-6)), sum(x[3] for x in q), int(odd[a["~d"]].sum()), [int(h) for h in a["L+"] if not odd[h] and not first(M, "Q-", "d", h)] != [], sum(u == 3 and t for u, t in zip(up, top, strict=True)), sum(k >= 3 for k in dn), higgs(v, odd), str([x for x in q if x[3]])))
    print(tag, small, "parities", len(Z), "different", len(seen), "with D = 0", len(res))
    for k, c in sorted(Counter(res).items()):
        print("  forces left", k[0], "pairs without mass", k[1], "odd extra d pairs", k[2], "an even H_d without a first-order down", k[3], "even H_u with the first-order up and rank 3", k[4], "even H_d with rank 3 for down", k[5], "even H_u, H_d, pairs that can be heavy", k[6], k[7], ":", c, flush=True)


def first(M, X, Y, h):
    """Pairs (i, j) that get a mass at first order from the field h: charges and power of the turn add up to zero."""
    P, a = M.P, M.at
    return [(int(i), int(j)) for i in a[X] for j in a[Y] if np.abs(P[i] + P[j] + P[h]).max() < 1e-6 and (M.K[i] + M.K[j] + M.K[h]) % 6 == 0]


def mates(DIR, path):
    """The final strings of the table (n = 1, one first-order up, bound fractions): for every parity, extra d pairs that are odd, and whether an even H_u gives the first-order up and an even H_d gives no first-order down.  D = 0 is not asked here."""
    from collections import Counter

    from sixth_susy_parity import parities
    for t, e in json.load(open(path)).items():
        S = {tuple(h["small"]) for h in (e.get("one") or {}).get("readings", []) if h["up1"] == 1 and not h["loose"]}
        if not S:
            continue
        L, d = Lattice(t), json.load(open(DIR / (t.replace(" ", "_") + ".one.study")))
        for s in sorted(S):
            r, done = next(r for r in d["list"] if r["small"] == list(s)), set()
            for y in sorted(r["Y"], key=lambda y: (y["kY"], y["free"])):
                k = (y["xd"], y["L"], y["N"], y["down1"], y["frac"])
                if y["loose"] or y["up1"] != 1 or k in done:
                    continue
                done.add(k)
                M = rebuild(L, d, r, y)
                a = M.at
                try:
                    _, X, Z = parities(M)
                except AssertionError:
                    print(t, s, "the parity program does not take these charges", flush=True)
                    continue
                hu, hd = [h for h in a["Hu-"] if first(M, "Q+", "u", h)], [h for h in a["L+"] if not first(M, "Q-", "d", h)]
                odd = {(X @ z % 2).astype(bool).tobytes() for z in Z}
                odd = [np.frombuffer(o, bool) for o in odd]
                C = Counter((int(o[a["~d"]].sum()), bool((~o[hu]).any()), bool((~o[hd]).any())) for o in odd)
                print(t, s, "extra d", len(a["~d"]), "L, H_u", y["L"], y["Hu"], "H_d without first-order down", len(hd), "of", len(a["L+"]), "parities", len(odd), "(odd extra d, even H_u with the up, even H_d without a down):", {str(q): c for q, c in sorted(C.items())}, flush=True)


def table(DIR, path):
    """Everything in one file: data/core_direct.json, and the tables of the report on screen."""
    from core_depths import forces, rows, steps
    res, tot = {}, [0, 0, 0]
    keep = ("kY", "free", "Qb", "xu", "xd", "xe", "L", "Hu", "N", "up", "up1", "down", "down1", "lep", "frac", "loose", "meet")
    for tag in ALL:
        st = DIR / tag.replace(" ", "_")
        if not Path(f"{st}.raw").exists():
            continue
        e = res[tag] = {"h": Lattice(tag).h, "components": Lattice(tag).T}
        for one in ("", ".one"):
            if not Path(f"{st}{one}.out").exists():
                e["one" if one else "zero"] = {"shifts": 0} if not one and not Path(f"{st}.raw").stat().st_size else None
                continue
            R = list(rows(f"{st}{one}.out"))
            bad = sum(forces(H) != f for _, f, _, _, H in R)              # rule forces = 18 + sum, table of core_depths.py
            n = {steps(raw) for _, _, raw, _, _ in R}
            u = {sum(k for q, k in H.items() if q[0] == 0) for *_, H in R}
            assert not bad and n == {1 if one else 0} and u == {e["h"] - 3}, (tag, one, bad, n, u)
            d = json.load(open(f"{st}{one}.study")) if Path(f"{st}{one}.study").exists() else {"list": []}
            x = {"shifts": len(R)}
            F = [f for _, f, _, _, H in R if not any(q[0] == 3 for q in H)]
            if not one:
                x |= {"strict": len(F), "strict forces": sorted(set(F)), "forces": [min(f for _, f, *_ in R), max(f for _, f, *_ in R)], "colour and weak apart": sum(bool(r["net Q"]) for r in d["list"]), "net Q": sorted({q for r in d["list"] for q in r["net Q"]}), "V": [[r["V"], r["forces"], int(r["strict"]), r["groups"]] for r in d["list"]]}
            hits = []
            for r in d["list"]:
                seen = set()
                for y in sorted(r["Y"], key=lambda y: (y["kY"], y["free"])):
                    k = tuple(y[z] for z in keep if z not in ("free", "meet"))
                    if k not in seen:
                        seen.add(k)
                        w = y.get("with D = 0")
                        hits.append({"V": r["V"], "small": r["small"], "forces": r["forces"], "groups": r["groups"]} | {z: y[z] for z in keep} | {"extra forces left on matter": y["extra"]["felt by"], "D = 0": w is not None, "left with D = 0": w and w["felt by"]})
            x |= {"three families": len({str(h["V"]) for h in hits}), "smallest k_Y": min((h["kY"] for h in hits), default=None), "readings": hits}
            if Path(f"{st}{one}.screen").exists():
                x["screen"] = json.load(open(f"{st}{one}.screen"))
            e["one" if one else "zero"] = x
        z, o = e.get("zero") or {}, e.get("one") or {}
        g = lambda f, o=o: len({str(h["V"]) for h in o.get("readings", []) if f(h)})                   # noqa: E731
        print(f"{tag:16s} h {e['h']:2d} | n = 0: {z.get('shifts')} strict {z.get('strict')} {z.get('strict forces')} forces {z.get('forces')} apart {z.get('colour and weak apart')} net Q {z.get('net Q')} three families {z.get('three families')} k_Y {z.get('smallest k_Y')}"
              f" | n = 1: {o.get('shifts')} with k_Y <= 5/3 {o.get('three families')}, up {g(lambda h: h['up'])}, one heavy up {g(lambda h: h['up1'] == 1)}, that and bound {g(lambda h: h['up1'] == 1 and not h['loose'])}, extra force on matter in all readings {sum(all(h['extra forces left on matter'] for h in o['readings'] if str(h['V']) == v) for v in {str(h['V']) for h in o.get('readings', [])})}")
        tot = [a + (b or 0) for a, b in zip(tot, (z.get("shifts"), z.get("strict"), o.get("shifts")), strict=True)]
    print("sum:", tot)
    Path(path).write_text(json.dumps(res, separators=(",", ":")))


def hand():
    print("strict Zero: forces = 18 + [8 (h - 3) + 2 x]/3, x = 0 .. h - 3; forces - 22 even")
    print("with every fractional charge bound k_Y = 17/3 - 2 w^2, w^2 at most 1/2 per hidden SU(2) = 2 forces above the rank: k_Y <= 5/3 needs 30 + 8 = 38 forces")
    for h in (4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 16, 18, 22, 25, 30, 46):
        F = [Q(18) + Q(8 * (h - 3) + 2 * x, 3) for x in range(h - 2)]
        F = [int(f) for f in F if f.denominator == 1 and f >= 22 and (f - 22) % 2 == 0]
        print(f"  h = {h}: forces {F}; colour and weak force {'fit' if max(F, default=0) >= 30 else 'do not fit'}; four hidden SU(2) {'fit' if max(F, default=0) >= 38 else 'do not fit'}")


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "hand":
        hand()
    elif what == "names":
        for t in ALL:
            L = Lattice(t)
            print(t, L.h, L.T, len(L.star))
    elif what == "list":
        write(sys.argv[2], Path(sys.argv[3]))
    elif what == "screen":
        screen(sys.argv[2], Path(sys.argv[3]), *sys.argv[4:])
    elif what == "table":
        table(Path(sys.argv[2]), sys.argv[3])
    elif what == "best":
        best(sys.argv[2], Path(sys.argv[3]), *sys.argv[4:])
    elif what == "alone":                                               # A24 and D24: the labels are already the list
        L, one = Lattice(sys.argv[2]), "".join(sys.argv[4:])
        Path(sys.argv[3], sys.argv[2] + one + ".raw").write_text("".join(f"{k}\n" for k in range(len(L.lab[L.T[0]]))))
    elif what == "mates":
        mates(Path(sys.argv[2]), sys.argv[3])
    elif what == "guard":
        guard(sys.argv[2], Path(sys.argv[3]), *sys.argv[4:])
    elif what == "study":
        study(sys.argv[2], Path(sys.argv[3]), *sys.argv[4:])
    elif what == "reduce":
        tag, DIR = sys.argv[2], Path(sys.argv[3])
        one = sys.argv[4] if len(sys.argv) > 4 else ""
        L, V = reduce(tag, DIR, one)
        st = DIR / (tag.replace(" ", "_") + one)
        W = dump(L, V, f"{st}.tab") if V else []
        json.dump({"lattice": tag, "h": L.h, "components": L.T, "V": [[list(map(int, L.lab[t][i][0])) for t, i in zip(L.T, v, strict=True)] for v in V]}, open(f"{st}.zero", "w"))
        with open(f"{st}.v", "w") as f:
            for v in W:
                print(*v, file=f)
