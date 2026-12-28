# ruff: noqa: E501, E731, E741
r"""Frozen planes against mass couplings (task origin-9): exact spectrum of heterotic strings with right-moving turns of order 3 (or 6 with (-1)^F).

Start: even lattice (22 - 2(3-k) ... ; right A2^k).  Right movers: k planes A2 (vector r), four planes h of the light cone, the first k of them internal.
A turn of a right A2 plane by a/3 is the shift a rho/3 of r, and turns h by phi = a/3 mod 1; the lift of phi to 1 or 2 decides the order on fermions.
Generators V_i = (v_i; r-shift, phi).  States lambda = lambda_0 + sum k_i V_i with V_i.lambda - (1/2) sum_j k_j V_i.V_j = 0 mod 1 (scalar product left - right).
Massless: left p^2 = 2 (or an oscillator), right r^2 + h^2 = 1; tachyon: right < 1 and left = 1 + right.
For each right part R of scalars: does the class contain p and -p (pair) or p1 + p2 + p3 = 0 (triangle)?  Either one is a flat direction.
Yukawa: two massless fermions and one massless scalar whose left charges and internal right charges add to zero.
"""
import itertools

import numpy as np

A2 = np.array([[2.0, -1], [-1, 2]])
E6 = np.array([[2, -1, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0], [0, -1, 2, -1, 0, -1], [0, 0, -1, 2, -1, 0], [0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 2.0]])
E8 = np.array([[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, -1], [0, 0, -1, 2, -1, 0, 0, 0], [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0], [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 0, 0, 2.0]])
GRAM = {"A2": A2, "E6": E6, "E8": E8}
EPS = 1e-6


class Factor:
    """Root lattice in orthonormal coordinates with its dual classes (0, 1, 2 for A2 and E6; 0 for E8) and all short vectors of each class."""

    def __init__(self, name):
        self.name = name
        g = GRAM[name]
        self.n = len(g)
        self.b = np.linalg.cholesky(g)  # rows = simple roots
        self.dual = np.linalg.inv(self.b).T  # rows = fundamental weights
        cap = {"A2": 14.1, "E6": 6.7, "E8": 6.1}[name]
        roots = self.close(self.b, 2.1)
        self.roots = roots
        self.reps = [np.zeros(self.n)] if name == "E8" else [np.zeros(self.n), self.dual[0], -self.dual[0]]
        self.short = []
        for c in self.reps:
            s = {tuple(np.round(c, 6)): c}
            new = [c]
            while new:
                nxt = {}
                for x in new:
                    y = x + roots
                    for z in y[(y**2).sum(1) < cap]:
                        k = tuple(np.round(z, 6) + 0.0)
                        if k not in s:
                            s[k] = nxt[k] = z
                new = list(nxt.values())
            self.short.append(np.array(list(s.values())))
        self.cache = {}

    @staticmethod
    def close(b, cap):
        s = {tuple(np.round(x, 6)): x for x in np.vstack([b, -b])}
        while True:
            a = np.array(list(s.values()))
            t = (a[:, None] + a[None]).reshape(-1, a.shape[1])
            t = t[((t**2).sum(1) < cap) & ((t**2).sum(1) > 0.1)]
            m = len(s)
            for x in t:
                s.setdefault(tuple(np.round(x, 6) + 0.0), x)
            a2 = np.array(list(s.values()))
            s = {tuple(np.round(x, 6) + 0.0): x for x in a2}
            if len(s) == m:
                return a2

    def coset(self, c, s, cap):
        """All x in class c + s with x^2 <= cap (cap <= 2)."""
        key = (c, tuple(np.round(s, 6) + 0.0), cap)
        if key not in self.cache:
            t = np.array(s, float)
            z = self.short[0]
            z = z[(z**2).sum(1) < 4.1]
            while True:  # shortest representative of s modulo roots
                y = t + z
                i = (y**2).sum(1).argmin()
                if (y[i] ** 2).sum() > t @ t - EPS:
                    break
                t = y[i]
            y = self.short[c] + t
            y = y[(y**2).sum(1) < cap + EPS]
            self.cache[key] = y
        return self.cache[key]


FAC = {}


def fac(n):
    return FAC.setdefault(n, None) or FAC.__setitem__(n, Factor(n)) or FAC[n]


def join(lists, cap):
    """Concatenate one vector from each list, total norm <= cap."""
    out, nrm = np.zeros((1, 0)), np.zeros(1)
    for l in lists:
        if not len(l) or not len(out):
            return np.zeros((0, sum(x.shape[1] for x in lists)))
        q = (l**2).sum(1)
        i, j = np.nonzero(nrm[:, None] + q[None] < cap + EPS)
        out, nrm = np.hstack([out[i], l[j]]), nrm[i] + q[j]
    return out


RHO3 = None


def spinors(k):
    v = np.array([x for x in itertools.product(range(-3, 4), repeat=4) if sum(map(abs, x)) % 2 and sum(t * t for t in x) <= 9], float)
    s = np.array([x for x in itertools.product((-2.5, -1.5, -0.5, 0.5, 1.5, 2.5), repeat=4) if sum(t * t for t in x) <= 9 and round(sum(x)) % 2 == 0], float)
    return v, s


HV, HS = spinors(0)


class Model:
    """left: list of factor names; k: right planes; glue: list of (left classes, right classes); gens: list of (v (list per factor), turns (one phi per plane), order)."""

    def __init__(self, left, k, glue, gens, torsion=0.0):
        self.f = [fac(n) for n in left]
        self.a = fac("A2")
        self.k, self.glue = k, glue
        self.nl = sum(x.n for x in self.f)
        rho3 = (self.a.dual.sum(0)) / 3
        self.gens = []
        for v, phi, order in gens:
            a = [round(3 * (p % 1)) for p in phi]
            r = np.concatenate([(x if x < 2 else -1) * rho3 for x in a])
            h = np.array(list(phi) + [0.0] * (4 - k))
            self.gens.append((np.concatenate(v), r, h, order))
        n = len(self.gens)
        dot = lambda a, b: a[0] @ b[0] - a[1] @ b[1] - a[2] @ b[2]
        self.g = np.array([[dot(a, b) for b in self.gens] for a in self.gens])
        self.t = np.zeros((n, n))
        if n > 1:
            # V1.V2 is a multiple of 1/3; the antisymmetric part is the choice of discrete torsion
            self.t[0, 1], self.t[1, 0] = torsion, -torsion
        self.ok = all(abs(o * self.g[i, i] / 2 - round(o * self.g[i, i] / 2)) < 1e-6 for i, (_, _, _, o) in enumerate(self.gens))
        self.ok &= all(abs(self.gens[i][3] * self.g[i, j] - round(self.gens[i][3] * self.g[i, j])) < 1e-6 for i in range(n) for j in range(n))

    def sector(self, ks, cls, capR=1.0):
        """(left p, right (r, h)) with p^2 <= 1 + right norm, equal weights, right norm <= capR, projected; oscillator states are not listed."""
        vl = sum((k * g[0] for k, g in zip(ks, self.gens, strict=True)), np.zeros(self.nl))
        vr = sum((k * g[1] for k, g in zip(ks, self.gens, strict=True)), np.zeros(2 * self.k))
        vh = sum((k * g[2] for k, g in zip(ks, self.gens, strict=True)), np.zeros(4))
        h = (HV if cls == "v" else HS) + vh
        h = h[(h**2).sum(1) < capR + EPS]
        if not len(h):
            return np.zeros((0, self.nl)), np.zeros((0, 2 * self.k + 4))
        off = np.cumsum([0] + [x.n for x in self.f])
        P, R = [], []
        half = 0.5 * np.array([sum(ks[j] * self.g[i, j] for j in range(len(ks))) for i in range(len(ks))])
        half = half + self.t @ np.array(ks, float)
        for lc, rc in self.glue:
            r = join([self.a.coset(c, vr[2 * i:2 * i + 2], 1.0) for i, c in enumerate(rc)] + [h], capR)
            if not len(r):
                continue
            p = join([x.coset(c, vl[off[i]:off[i + 1]], 2.0) for i, (x, c) in enumerate(zip(self.f, lc, strict=True))], 1 + capR)
            if not len(p):
                continue
            pn, rn = (p**2).sum(1), (r**2).sum(1)
            pc = np.array([p @ g[0] for g in self.gens]).T
            rc_ = np.array([r[:, :2 * self.k] @ g[1] + r[:, 2 * self.k:] @ g[2] for g in self.gens]).T + half
            for j in range(len(r)):
                m = np.abs(pn - 1 - rn[j]) < 1e-5
                d = pc[m] - rc_[j]
                m2 = (np.abs(d - np.round(d)) < 1e-5).all(1)
                q = p[m][m2]
                P.append(q)
                R.append(np.repeat(r[j:j + 1], len(q), 0))
        if not P:
            return np.zeros((0, self.nl)), np.zeros((0, 2 * self.k + 4))
        return np.vstack(P), np.vstack(R)

    def sectors(self):
        return itertools.product(*[range(g[3]) for g in self.gens])

    def spectrum(self):
        k = 2 * self.k + self.k  # internal right coordinates: r and the first k entries of h
        sc, fe, ta, ro = [], [], 0, []
        for ks in self.sectors():
            p, r = self.sector(ks, "v")
            n = (r**2).sum(1)
            ta += int((n < 1 - 1e-5).sum())
            m = n > 1 - 1e-5
            st = (r[:, k:] ** 2).sum(1)
            sc.append(np.hstack([p, r[:, :k]])[m & (st < EPS)])
            ro.append(np.hstack([p, r])[m & (st > 1 - EPS)])
            p, r = self.sector(ks, "s")
            m = (r**2).sum(1) > 1 - 1e-5
            assert m.all() or not len(m)
            fe.append(np.hstack([p, r])[m])
        self.sc, self.fe, self.tach = np.vstack(sc), np.vstack(fe), ta
        ro = np.vstack(ro)
        self.roots = np.unique(np.round(ro[ro[:, -1] > 0.5][:, :self.nl] if self.k < 4 else ro[:, :self.nl], 5), axis=0) if len(ro) else ro[:, :self.nl]
        return self


key = lambda x: tuple(np.round(x, 4) + 0.0)


def classes(m):
    """{right part: charges} of the scalars, one of each pair R, -R."""
    out = {}
    for x in m.sc:
        out.setdefault(key(x[m.nl:]), []).append(x[:m.nl])
    return {r: np.array(p) for r, p in out.items()}


def pairs_triangles(p):
    s = {key(x) for x in p}
    pr = sum(key(-x) in s for x in p)
    d = p @ p.T
    i, j = np.nonzero(np.abs(d + 1) < 1e-4)
    tr = sum(key(-p[a] - p[b]) in s for a, b in zip(i, j, strict=True) if a < b) // 3
    return pr, tr


def yukawa(m, limit=None):
    """Triples (scalar, fermion, fermion) with charges adding to zero; returns the count and the scalar right parts that take part."""
    k = 3 * m.k
    f = np.hstack([m.fe[:, :m.nl], m.fe[:, m.nl:m.nl + k]])
    f, chir = f, np.sign(np.prod(m.fe[:, m.nl + k:], axis=1))
    s = {}
    for i, x in enumerate(f):
        s.setdefault(key(x), []).append(chir[i])
    n, rs = 0, {}
    for x in m.sc:
        cand = np.abs(f @ np.r_[x[:m.nl], np.zeros(k)] + 1) < 1e-4
        for a in np.nonzero(cand)[0]:
            if key(-x - f[a]) in s:
                n += 1
                rs[key(x[m.nl:])] = rs.get(key(x[m.nl:]), 0) + 1
        if limit and n > limit:
            break
    return n, rs


def net(m):
    """Is the massless matter of positive chirality complex (C violated)?  (number of p, not matched by -p, in the same chirality)."""
    chir = np.sign(np.prod(m.fe[:, m.nl + 3 * m.k:], axis=1)) if m.k < 4 else np.ones(len(m.fe))
    from collections import Counter

    c = Counter(key(x[:m.nl]) for x in m.fe[chir > 0])
    return sum(v - min(v, c.get(tuple(-np.array(q) + 0.0), 0)) for q, v in c.items()) // (2 ** max(3 - m.k - 1, 0) if m.k < 3 else 1)


def study(m):
    m.spectrum()
    c = classes(m)
    rows = [(len(p), *pairs_triangles(p)) for p in c.values()]
    y, rs = yukawa(m)
    return dict(roots=len(m.roots), scalars=len(m.sc), fermions=len(m.fe), tachyons=m.tach, classes=len(c), frozen=all(a == 0 and b == 0 for _, a, b in rows), pairs=sum(a for _, a, _ in rows), triangles=sum(b for *_, b in rows), yukawa=y, net=net(m))


# ---- D = 8 starting lattices with right A2
G_E8 = [((0, 0, c), (c,)) for c in range(3)]
_t = [(1, 0, 1, 2), (0, 1, 1, 1)]
G_E6 = [(tuple(w[:3]), (w[3],)) for a in range(3) for b in range(3) for w in [[(a * x + b * y) % 3 for x, y in zip(*_t, strict=True)]]]


def shifts(name, order):
    """Representatives v with order * v in the root lattice (class 0) or the dual, by Kac labels of the affine diagram, as vectors."""
    f = fac(name)
    marks = {"A2": (1, 1), "E6": None, "E8": None}[name]
    if marks is None:
        th = max(f.roots, key=lambda x: (np.linalg.solve(f.b.T, x)).sum())
        marks = tuple(np.round(np.linalg.solve(f.b.T, th)).astype(int))
    out = []

    def rec(i, left, a):
        if i == len(marks):
            out.append(np.array(a) @ f.dual / order)
            return
        for x in range(left // marks[i] + 1):
            rec(i + 1, left - x * marks[i], [*a, x])

    rec(0, order, [])
    return out


def cls_of(name, w):
    """Class of a dual vector."""
    f = fac(name)
    c = f.b @ w  # labels
    if np.abs(c - np.round(c)).max() > 1e-5:
        return None
    if name == "E8":
        return 0
    for i, r in enumerate(f.reps):
        x = np.linalg.solve(f.b.T, w - r)
        if np.abs(x - np.round(x)).max() < 1e-5:
            return i
    raise AssertionError
