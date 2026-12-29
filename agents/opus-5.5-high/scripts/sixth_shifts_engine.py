# ruff: noqa: E501, E741
r"""One added left shift delta of order n = 2, 3 on a supersymmetric string of the right turn (1/6, 1/6, 1/3)  (task sixth-shifts)

Structure.  A shift (delta_L; delta_R) commutes with the turn when (1 - turn) delta_R is in E6; det(1 - turn) = 1 * 1 * 3, so delta_R is in E6*, and a vector (l*; delta_R) of the Narain lattice moves it to the left.
Hence every commuting shift is delta = (l / n; 0) with l in L.  Dividing by it gives the lattice  G_d = {P in G : P.d whole} + Z d  (d^2 even after d -> d + L, which needs n d^2 even); the turn still acts on the right only,
so the result is again a one-generator string of the same turn on L_d, another lattice of the genus of L.  The generator needs 6 V.d whole.  Discrete torsion = V -> V + k u, u in L with u.d = 1/n, k mod n.
Sector (a, b): p in L* + a V' + b d with (p - a V').d whole; massless states as in sixth_susy_engine.
"""
import itertools
from functools import lru_cache

import numpy as np
from nosusy_e6_engine import comp, lattice, vec
from sixth_susy_engine import FLOW, RIGHT, ST, TOL


def weight(t):
    return comp(t)[3]


@lru_cache(None)
def stabiliser(t, i):
    """Roots alpha of the component with alpha.V whole: they generate the reflections that keep V modulo the root lattice."""
    r, V = comp(t)[0], comp(t)[4][i][1]
    q = r @ V
    return r[np.abs(q - np.round(q)) < 1e-6]


def code(t, x, n):
    """Class of x (weight lattice of the component) modulo n times the root lattice: 3 x the coordinates in the simple roots, mod 3 n."""
    s = comp(t)[1]
    c = x @ np.linalg.pinv(s)
    z = np.round(3 * c)
    assert np.abs(3 * c - z).max() < 1e-4
    return z.astype(int) % (3 * n)


@lru_cache(None)
def orbits(t, i, n, keep=()):
    """[(representative x, class g, size)]: orbits of W(stabiliser) on (weight lattice) / n (root lattice); n = 2: class 0 only.  keep: roots (tuples) with x.root in n Z."""
    s = comp(t)[1]
    R = stabiliser(t, i)
    out = []
    for g in (range(3) if n == 3 and t != "E8" else (0,)):
        w = lattice(t, g)
        w0 = w[(w * w).sum(1).argmin()] if g else np.zeros(s.shape[1])
        X = np.array(list(itertools.product(range(n), repeat=len(s)))) @ s + w0
        for r in keep:
            q = X @ np.array(r)
            X = X[np.abs(q / n - np.round(q / n)) < 1e-6]
        C = code(t, X, n)
        B = (3 * n) ** np.arange(C.shape[1])
        key = C @ B
        at = {int(k): j for j, k in enumerate(key)}
        # union of the orbits
        lab = np.arange(len(X))
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components
        I, J = [], []
        for a in R[: len(R)]:
            Y = X - np.outer(X @ a, a)
            kk = code(t, Y, n) @ B
            m = np.array([at.get(int(k), -1) for k in kk])
            I.append(np.flatnonzero(m >= 0))
            J.append(m[m >= 0])
        if I:
            I, J = np.concatenate(I), np.concatenate(J)
            _, lab = connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(len(X), len(X))), directed=False)
        for l in np.unique(lab):
            m = np.flatnonzero(lab == l)
            out.append((X[m[0]], g, len(m)))
    return out


def short(t, s):
    """Shortest vector of s + root lattice."""
    big = lattice(t, 0)
    big = big[(big * big).sum(1) < 4.1]
    while True:
        x = big + s
        y = x[(x * x).sum(1).argmin()]
        if y @ y > s @ s - 1e-9:
            return s
        s = y


@lru_cache(400000)
def near(t, g, s):
    """Vectors of (class g) + s with norm <= 2; s in units 1/216."""
    x = lattice(t, g) + short(t, np.array(s) / 216)
    n = (x * x).sum(1)
    x = x[n < 2 + 1e-6]
    return x, (x * x).sum(1)


class Shifted:
    """String (V, delta, k)."""

    def __init__(self, L, V, d=None, n=1, k=0):
        self.L, self.n = L, n
        self.v = vec(L, V) if not isinstance(V, np.ndarray) else V
        self.d = np.zeros(L.off[-1]) if d is None else np.array(d, float)
        if n > 1:
            self.d = even(L, self.d, n)
            self.u = dual(L, self.d, n)
            q = 6 * self.v @ self.d
            assert abs(q - round(q)) < 1e-6, "generator does not act on the new lattice"
            self.v = self.v + k * self.u
        self.V2 = float(self.v @ self.v) - ST.x @ ST.x - ST.s @ ST.s
        z = 3 * self.V2
        assert abs(z - round(z)) < 1e-6, "level"

    def coset(self, w, a, b):
        """All p in word + a V + b d with p^2 = 2 and (p - a V).d whole."""
        L = self.L
        s = a * self.v + b * self.d
        out, no = np.zeros((1, 0)), np.zeros(1)
        for c, (t, g) in enumerate(zip(L.types, w, strict=True)):
            x, n = near(t, g, tuple(np.round(216 * s[L.off[c]:L.off[c + 1]]).astype(int).tolist()))
            i, j = np.nonzero(no[:, None] + n[None] < 2 + 1e-6)
            out, no = np.hstack([out[i], x[j]]), no[i] + n[j]
        p = out[np.abs(no - 2) < 1e-6]
        if self.n > 1:
            q = p @ self.d - a * (self.v @ self.d)
            p = p[np.abs(q - np.round(q)) < 1e-5]
        return p

    def sector(self, a, only):
        rows, out = {}, []
        for c, k, r, b, e, ph in RIGHT[a]:
            if abs(e) < TOL and only(b, r):
                rows.setdefault((c, round(36 * ph) % 36 / 36), []).append((k, r))
        by = {}
        for (c, ph), rr in rows.items():
            by.setdefault(c, []).append((ph, rr))
        for w, j in self.L.star:
            for b in range(self.n) if j in by else ():
                p = self.coset(w, a, b)
                if not len(p):
                    continue
                pv = p @ self.v
                for ph, rr in by[j]:
                    t = pv + ph - a * self.V2 / 2
                    out += [(x, *y) for x in p[np.abs(t - np.round(t)) < 1e-5] for y in rr]
        return out

    def gauge(self):
        return np.array([p for p, _, r in self.sector(0, lambda b, r: b and abs(r[0]) > .6) if r[0] > 0]).reshape(-1, self.L.off[-1])

    def chirals(self):
        out = []
        for a in range(6):
            for p, k, r in self.sector(a, lambda b, r: not b and r[0] > 0):
                h = r + FLOW
                if a == 0 and h[1:].sum() > 2.9:
                    continue
                out.append((a, p, k, h[1:]))
        return out


@lru_cache(None)
def generators(L):
    """Vectors that generate L: roots of the components and short glue vectors."""
    out = []
    for c, t in enumerate(L.types):
        out += [np.pad(r, (L.off[c], L.off[-1] - L.off[c + 1])) for r in comp(t)[1]]
    for w in sorted(L.words):
        if any(w):
            out.append(np.concatenate([(lambda y: y[(y * y).sum(1).argmin()])(lattice(t, g)) if g else np.zeros(comp(t)[1].shape[1]) for t, g in zip(L.types, w, strict=True)]))
    return np.array(out)


def even(L, d, n):
    """d + l with even norm."""
    q = d @ d
    assert abs(n * q / 2 - round(n * q / 2)) < 1e-6, "n d^2 must be even"
    G = generators(L)
    for m in range(4):
        for c in itertools.combinations(range(len(G)), m):
            for s in itertools.product((1, -1), repeat=m):
                x = d + (np.array(s) @ G[list(c)] if m else 0)
                if abs(x @ x / 2 - round(x @ x / 2)) < 1e-6:
                    return x
    raise ValueError("no even representative")


def dual(L, d, n):
    """u in L with u.d = 1/n mod 1."""
    for g in generators(L):
        for s in (1, -1):
            q = s * n * (g @ d)
            if round(q) % n == 1:
                return s * g
    raise ValueError("d is trivial")


def shifts(L, V, n, keep=None):
    """[(l, size)]: representatives l (delta = l / n) of all classes with n d^2 even and 6 V.d whole, up to reflections that fix V (some repetitions by glue symmetries stay).
    keep: roots of L that must stay unbroken."""
    v = vec(L, V)
    O = []
    for c, (t, i) in enumerate(zip(L.types, V, strict=True)):
        ks = tuple(tuple(r[L.off[c]:L.off[c + 1]].tolist()) for r in (keep if keep is not None else []) if np.abs(r[L.off[c]:L.off[c + 1]]).max() > 1e-6)
        O.append([(x, g, m, float(x @ x) / n, float(6 * x @ v[L.off[c]:L.off[c + 1]]) / n) for x, g, m in orbits(t, i, n, ks)])
    out = []
    for w in sorted(L.words) if n == 3 else [(0,) * len(L.types)]:
        Z = [[o for o in O[c] if o[1] == g] for c, g in enumerate(w)]
        N = [np.array([o[3] for o in z]) for z in Z]
        S = [np.array([o[4] for o in z]) for z in Z]
        a, b = np.zeros((1, 0), int), (np.zeros(1), np.zeros(1))
        for c in range(len(Z)):
            i, j = (x.ravel() for x in np.meshgrid(np.arange(len(a)), np.arange(len(Z[c])), indexing="ij"))
            a, b = np.c_[a[i], j], (b[0][i] + N[c][j], b[1][i] + S[c][j])
        ok = (np.abs(b[0] / 2 - np.round(b[0] / 2)) < 1e-5) & (np.abs(b[1] - np.round(b[1])) < 1e-5)
        for r in a[ok]:
            l = np.concatenate([Z[c][j][0] for c, j in enumerate(r)])
            out.append((l, int(np.prod([Z[c][j][2] for c, j in enumerate(r)]))))
    return out
