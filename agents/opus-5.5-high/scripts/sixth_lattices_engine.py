# ruff: noqa: E501, E741
r"""Left lattices N minus an A2 for the supersymmetric twist (1/6, 1/6, 1/3)  (task sixth-lattices)

Right side, shifts and spectrum rules are those of sixth_susy_engine.py.  This module adds left lattices to nosusy_e6_engine.Left and writes the tables read by sixth_lattices_scan.cpp.
"A2^11" = N(A2^12) minus one A2: words of the ternary Golay code; the last letter is the class glued to the right E6.
"""
import functools
import itertools
import sys

import nosusy_e6_engine as E
import numpy as np
from nosusy_z3_model import AL, WL

A2S = AL[:2] if len(AL) > 2 else AL                                     # simple roots of the A2 of one plane
HALF = np.array([np.zeros(3), A2S[0] / 2, A2S[1] / 2, (A2S[0] + A2S[1]) / 2])
_lattice, _comp, _klass = E.lattice, E.comp, E.klass


@functools.lru_cache(None)
def dplane(off, cap):
    """Points x of A2 + off with 2 x^2 <= cap, written (x, x): the lattice sqrt2 A2 on two planes."""
    n = np.stack(np.meshgrid(*[np.arange(-6, 7)] * 2, indexing="ij"), -1).reshape(-1, 2)
    x = n @ A2S + np.array(off)
    x = x[2 * (x * x).sum(1) <= cap + 1e-9]
    return np.c_[x, x]


@functools.lru_cache(None)
def lattice(t, g):
    """D4: class g = 0..3 (0, v, s, c), planes: A2, then sqrt2 A2 on two planes.   K: the complement of A2 in D4, class g = 3 d + kappa."""
    if t == "D4":
        return np.vstack([E.product([E.planes(k, 6.1), dplane(tuple(k * WL + HALF[g]), 6.1)], 6.1) for k in range(3)])
    if t == "K":
        return dplane(tuple(g % 3 * WL + HALF[g // 3]), 6.8)
    if t == "A5":                                                       # six coordinates with sum zero, class g: norm of the shortest vector g (6 - g) / 6
        n = np.stack(np.meshgrid(*[np.arange(-3, 4)] * 6, indexing="ij"), -1).reshape(-1, 6)
        x = n[n.sum(1) == g] - g / 6
        return x[(x * x).sum(1) <= 7.01]
    return _lattice(t, g)


@functools.lru_cache(None)
def comp(t):
    if t in ("D4", "A5"):
        x = lattice(t, 0)
        r = x[np.abs((x * x).sum(1) - 2) < 1e-6]
        assert len(r) == {"D4": 24, "A5": 30}[t]
        s = E.simple_of(r)
        w = np.linalg.pinv(s).T
        co = np.round(np.linalg.lstsq(s.T, r.T, rcond=None)[0].T).astype(int)
        m = co[co.sum(1).argmax()]
        lab = []
        for a in itertools.product(*[range(6 // k + 1) for k in m]):
            if np.dot(a, m) <= 6:
                V = np.array(a) @ w / 6
                lab.append(((6 - int(np.dot(a, m)), *a), V, klass(t, 6 * V)))
        return r, s, m, w, lab
    if t == "K":
        s = np.c_[A2S, A2S]
        w = np.linalg.pinv(s).T
        lab = [((a, b), (a * s[0] + b * s[1]) / 12, 3 * (a % 2 + 2 * (b % 2))) for a in range(12) for b in range(12)]
        return np.zeros((0, 6)), s, np.zeros(2, int), w, lab
    return _comp(t)


def klass(t, x):
    if t == "A5":
        g = int(round(-6 * x[0])) % 6
        assert np.abs(x + g / 6 - np.round(x + g / 6)).max() < 1e-6
        return g
    if t not in ("D4", "K"):
        return _klass(t, x)
    s = np.linalg.pinv(comp("K")[1] if t == "K" else E.simple_of(lattice(t, 0)[np.abs((lattice(t, 0)**2).sum(1) - 2) < 1e-6]))
    for g in range(4 if t == "D4" else 12):
        c = (x - lattice(t, g)[0]) @ s
        if np.abs(c - np.round(c)).max() < 1e-6:
            return g
    raise ValueError(t)


E.lattice, E.comp, E.klass = lattice, comp, klass                       # before any other module binds them

import sixth_susy_scan as SCAN                                          # noqa: E402
from sixth_susy_engine import FLOW, RIGHT, ST, TOL                      # noqa: E402

NCLASS = {"D4": 4, "K": 12, "A5": 6}
EXTRA = {}                                                              # name: (types, star, automorphisms)


def golay():
    """Extended ternary Golay code [12, 6, 6]."""
    B = np.array([[0, 1, 1, 1, 1, 1], [1, 0, 1, 2, 2, 1], [1, 1, 0, 1, 2, 2], [1, 2, 1, 0, 1, 2], [1, 2, 2, 1, 0, 1], [1, 1, 2, 2, 1, 0]])
    G = np.c_[np.eye(6, dtype=int), B]
    C = np.array(list(itertools.product(range(3), repeat=6))) @ G % 3
    assert min((c > 0).sum() for c in C if c.any()) == 6
    return C


def monomials(C, fixed):
    """All monomial automorphisms (perm, sign): c -> d with d[i] = sign[i] c[perm[i]], that fix the listed coordinates."""
    n = C.shape[1]
    words = {tuple(c) for c in C}
    hexads = {frozenset(np.flatnonzero(c)) for c in C if (c > 0).sum() == 6}
    by5 = {}
    for h in hexads:
        for x in h:
            by5[h - {x}] = x
    at = {}
    for c in C:
        if (c > 0).sum() == 6:
            at[frozenset(np.flatnonzero(c))] = c
    base = list(fixed) + [i for i in range(n) if i not in fixed][: 5 - len(fixed)]
    out = []
    def close(m):                                                       # five points of a hexad fix the image of the sixth
        go = True
        while go:
            go = False
            for h in hexads:
                k = [i for i in h if i in m]
                if len(k) >= 5:
                    y = by5.get(frozenset(m[i] for i in k[:5]))
                    x = next((i for i in h if i not in k[:5]), None)
                    if y is None or m.get(x, y) != y:
                        return None
                    if x not in m:
                        if y in m.values():
                            return None
                        m[x], go = y, True
        return m

    def perms():
        for im in itertools.permutations([i for i in range(n) if i not in fixed], 5 - len(fixed)):
            m = close(dict(zip(base, [*fixed, *im], strict=True)))
            x = next(i for i in range(n) if i not in m) if m else None
            for y in set(range(n)) - set(m.values()) if m else ():
                k = close(m | {x: y})
                if k and len(k) == n:
                    yield k
                    break
    for m in perms():
        s = {base[0]: 1}
        go = True
        while go and len(s) < n:                                         # sign of every image point from hexads
            go = False
            for h in hexads:
                c, d = at[h], at[frozenset(m[i] for i in h)]
                k = [i for i in h if i in s]
                if k and len(k) < 6:
                    r = c[k[0]] * s[k[0]] * d[m[k[0]]] % 3                # overall sign of the word
                    for i in h:
                        if i not in s:
                            s[i] = 1 if c[i] * r % 3 == d[m[i]] else -1
                            go = True
        P, S = np.zeros(n, int), np.zeros(n, int)
        for i in range(n):
            P[m[i]], S[m[i]] = i, s[i]
        if all(tuple(g) in words for g in S * C[:, P] % 3):
            out += [(P, S), (P, -S)]
    return out


def install():
    C = golay()
    EXTRA["A2^11"] = ("A2",) * 11, [(tuple(int(x) for x in c[:11]), int(c[11])) for c in C]
    SCAN.NAME["a2"] = "A2^11"
    mul = lambda a, b: 0 if not a or not b else (a - 1 + b - 1) % 3 + 1  # noqa: E731   F4 = {0, 1, w, w^2 = 1 + w}: sum = xor
    H = [tuple(mul(mul(a, x), x) ^ mul(b, x) ^ c for x in range(4)) + (a, b) for a, b, c in itertools.product(range(4), repeat=3)]
    assert min(sum(x > 0 for x in h) for h in H if any(h)) == 4
    EXTRA["D4^5"] = ("D4",) * 5 + ("K",), [((*h[:5], 3 * h[5] + k), k) for h in H for k in range(3)]
    SCAN.NAME["d4"] = "D4^5"
    G = {(0, 0, 0, 0, 0)}                                               # A5^4 D4: glue [2(024)0], [33001], [30302], [30033]
    for g in ((2, 0, 2, 4, 0), (2, 4, 0, 2, 0), (2, 2, 4, 0, 0), (3, 3, 0, 0, 1), (3, 0, 3, 0, 2), (3, 0, 0, 3, 3)):
        while (N := G | {(*((a + b) % 6 for a, b in zip(x[:4], g[:4], strict=True)), x[4] ^ g[4]) for x in G}) != G:
            G = N
    assert len(G) == 72 and min(sum(x * (6 - x) / 6 for x in g[:4]) + (g[4] > 0) for g in G if any(g)) > 3.99
    EXTRA["A5^4"] = ("A5",) * 4 + ("K",), [((*g[:4], 3 * g[4] + k), k) for g in sorted(G) for k in range(3)]
    SCAN.NAME["a5"] = "A5^4"


install()
_init = E.Left.__init__


def _new(self, name):
    if name not in EXTRA:
        return _init(self, name)
    self.types, self.star = EXTRA[name]
    self.words = {w for w, j in self.star if j == 0}
    self.dim = [E.comp(t)[0].shape[1] for t in self.types]
    self.off = np.cumsum([0, *self.dim])


E.Left.__init__ = _new


def dump(name, path):
    """Tables for the C++ scan: right groups, component types, words."""
    from nosusy_z3_class import algebra
    L = E.Left(name)
    f = open(path, "w")
    A = ST.Lx.S                                                         # simple roots of the right E6
    print(ST.x @ ST.x + ST.s @ ST.s, file=f)
    R = []
    for a in range(6):
        for c, k, r, b, e, ph in RIGHT[a]:
            h = r + FLOW
            if abs(e) < TOL and not b and r[0] > 0 and not (a == 0 and h[1:].sum() > 2.9):
                K = np.round(6 * A @ k).astype(int)
                assert np.abs(6 * A @ k - K).max() < 1e-6
                R.append((a, c, ph, *K, *np.round(6 * h[1:]).astype(int)))
    print(len(R), file=f)
    for r in R:
        print(*r, file=f)
    ts = sorted(set(L.types))
    print(len(ts), file=f)
    for t in ts:
        r, s, m, w, lab = E.comp(t)
        n = len(s)
        ng = NCLASS.get(t, 3)
        print(n, len(lab), ng, file=f)
        print(*(s @ s.T).ravel().round(9), file=f)
        for i, (_, V, _) in enumerate(lab):
            q = r @ V
            al = algebra(r[np.abs(q - np.round(q)) < 1e-6]) if len(r) else []
            print(V @ V, len(al), file=f)
            for nm, x in al:
                co = np.round(np.linalg.lstsq(s.T, x.T, rcond=None)[0].T).astype(int)
                print(nm, len(x), *co.ravel(), file=f)
            for a in range(6):
                for g in range(ng):
                    x, no, pv = E.vectors(t, i, g, a)
                    d = 6 * x @ s.T
                    assert np.abs(d - np.round(d)).max(initial=0) < 1e-5
                    o = np.argsort(no)
                    print(len(x), file=f)
                    for j in o:
                        print(*np.round(d[j]).astype(int), no[j], pv[j], file=f)
    print(len(L.types), *[ts.index(t) for t in L.types], file=f)
    print(len(L.star), file=f)
    for x, j in L.star:
        print(*x, j, file=f)
    f.close()


if __name__ == "__main__":
    dump(sys.argv[1], sys.argv[2])
