# ruff: noqa: E501
r"""Can the frozen internal planes grow? (task origin-4, mechanism A)

At a point of the lattice moduli space where an asymmetric twist leaves no neutral modulus, the only marginal operators of the untwisted
sector are J(z) dbar X^j, with J a current of the left algebra g whose eigenvalue under the twist cancels the one of the right plane j.
They are the massless untwisted fields of plane j and fill the eigenspace V_j of g.  One plane alone has D = F = 0 for commuting currents
[x, x^+] = 0, and commuting currents are an exact deformation of the lattice (another choice of Cartan torus).  For a graded algebra the number of
complex directions is (Vinberg)  c_j = dim V_j - max_x dim [g_0, x],  g_0 = the unbroken algebra.  c_j = 0: plane j is frozen for good (in this sector).
c_j > 0: the twist can be rewritten as a rotation of c_j left planes together with the right plane j, and the plane has a volume modulus.
sm=True repeats the count with currents that commute with colour, weak force and hypercharge.
Models: T3, SU(3)^7, M1 = 551D40AD725A in D = 4; the SU(9)^2 string in D = 8 and the symmetric Z3 on two planes in D = 6 as controls.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import gzip
import itertools
import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent.parent / "data"
A2 = np.array([[2, -1], [-1, 2]])
E6 = 2 * np.eye(6, dtype=int)
for _i, _j in [(0, 2), (2, 3), (1, 3), (3, 4), (4, 5)]:
    E6[_i, _j] = E6[_j, _i] = -1
E8 = 2 * np.eye(8, dtype=int)
for _i, _j in [(0, 2), (2, 3), (1, 3), (3, 4), (4, 5), (5, 6), (6, 7)]:
    E8[_i, _j] = E8[_j, _i] = -1


def roots_of(gram):
    """All roots of the root lattice with Cartan matrix gram, in simple-root coordinates (reflections of the simple roots)."""
    seen = {tuple(r) for r in np.eye(len(gram), dtype=int)}
    todo = list(seen)
    while todo:
        r = np.array(todo.pop())
        for i, k in enumerate(gram @ r):
            if k:
                q = r.copy()
                q[i] -= k
                if tuple(q) not in seen:
                    seen.add(tuple(q))
                    todo.append(tuple(q))
    return np.array(sorted(seen))


class Algebra:
    """Simply laced algebra: Cartan directions (rank, may exceed the root span) and root vectors.  R: roots in simple-root coordinates."""

    def __init__(self, gram, extra=0):
        self.gram = np.array(gram)
        self.l = len(gram)
        self.R = roots_of(self.gram)
        self.rank = self.l + extra
        self.chol = np.linalg.cholesky(self.gram.astype(float))
        self.eu = self.R @ self.chol
        self.n = self.rank + len(self.R)
        self.ix = {tuple(r): i for i, r in enumerate(self.R)}
        # cocycle on the simple-root basis: eps(a, b) = (-1)^(a B b), B + B^T = gram mod 2, a B a = a.a / 2
        self.B = np.tril(self.gram, -1) + np.eye(self.l, dtype=int)
        m = self.rank
        self.brackets = []
        for i, a in enumerate(self.R):
            for j in np.nonzero(self.eu @ self.eu[i] < -0.5)[0]:
                s = self.R[j] + a
                e = self.eps(a, self.R[j])
                if not s.any():
                    self.brackets += [(m + i, m + j, k, e * v) for k, v in enumerate(self.eu[i]) if abs(v) > 1e-12]
                else:
                    self.brackets.append((m + i, m + j, m + self.ix[tuple(s)], e))
            for k, v in enumerate(self.eu[i]):
                if abs(v) > 1e-12:
                    self.brackets += [(k, m + i, m + i, v), (m + i, k, m + i, -v)]
        b = np.array(self.brackets)
        self.bi = b[:, :3].astype(int)
        self.bv = b[:, 3]

    def eps(self, a, b):
        return 1 - 2 * (int(a @ self.B @ b) % 2)

    def ad(self, x):
        """Matrix of y -> [x, y]."""
        out = np.zeros((self.n, self.n), complex)
        np.add.at(out, (self.bi[:, 2], self.bi[:, 1]), self.bv * x[self.bi[:, 0]])
        return out

    def dag(self, x):
        """Compact conjugation: E_a -> eps(a, -a) E_-a, H -> H, complex conjugate."""
        y = np.zeros(self.n, complex)
        y[: self.rank] = x[: self.rank].conj()
        for i, a in enumerate(self.R):
            y[self.rank + self.ix[tuple(-a)]] = self.eps(a, -a) * x[self.rank + i].conjugate()
        return y

    def shift(self, h):
        """Diagonal automorphism e(p.h), h in simple-root coordinates (h outside the span does not act)."""
        return np.diag(np.r_[np.ones(self.rank), np.exp(2j * np.pi * (self.R @ self.gram @ h))])

    def lift(self, nu):
        """Automorphism of the isometry nu (rows = images of simple roots, a permutation of them) that is 1 on every E_a with nu a = a."""
        m = self.rank
        out = np.zeros((self.n, self.n), complex)
        c = np.eye(self.rank)
        inv = np.linalg.inv(self.chol)
        c[: self.l, : self.l] = (inv @ nu @ self.chol).T
        out[:m, :m] = c
        u = {tuple(r): 1 for r in np.eye(self.l, dtype=int)}  # simple root vectors go to simple root vectors; the rest by brackets
        pos = [r for r in self.R if (r >= 0).all()]
        for r in sorted(pos, key=lambda r: r.sum()):
            if tuple(r) in u:
                continue
            i = next(i for i in range(self.l) if r[i] and tuple(r - np.eye(self.l, dtype=int)[i]) in u)
            e = np.eye(self.l, dtype=int)[i]
            u[tuple(r)] = u[tuple(r - e)] * self.eps(e, r - e) * self.eps(e @ nu, (r - e) @ nu)
        # correct by a sign character so that fixed vectors get 1:  u(a) (-1)^(chi . a) with chi invariant
        fixed = [r for r in pos if (r @ nu == r).all()]
        chi = next(c for w in range(self.l + 1) for c in itertools.combinations(range(self.l), w) if all(u[tuple(r)] * (-1) ** sum(r[list(c)]) == 1 for r in fixed))
        for r in pos:
            s = u[tuple(r)] * (-1) ** int(sum(r[list(chi)]))
            t = r @ nu
            out[m + self.ix[tuple(t)], m + self.ix[tuple(r)]] = s
            out[m + self.ix[tuple(-t)], m + self.ix[tuple(-r)]] = s * self.eps(r, -r) * self.eps(t, -t)
        return out


def null(m, tol=1e-7):
    """Orthonormal basis (columns) of the kernel."""
    _, s, vh = np.linalg.svd(m)
    return vh[int((s > tol).sum()) :].conj().T


def eigenspace(maps, phases):
    n = len(maps[0])
    return null(np.vstack([g - np.exp(2j * np.pi * f) * np.eye(n) for g, f in zip(maps, phases, strict=True)]))


def commutant(alg, space, gens):
    """Part of the span of the columns of space that commutes with the elements gens."""
    if not len(gens):
        return space
    return space @ null(np.vstack([alg.ad(g) @ space for g in gens]))


def flat(alg, g0, v, rng):
    """(dim V, c = dim V - generic orbit)."""
    if not v.shape[1]:
        return 0, 0
    best = 0
    for _ in range(3):
        x = v @ (rng.normal(size=v.shape[1]) + 1j * rng.normal(size=v.shape[1]))
        s = np.linalg.svd(alg.ad(x) @ g0, compute_uv=False)
        best = max(best, int((s > 1e-7 * s[0]).sum()) if len(s) and s[0] > 1e-12 else 0)
    return v.shape[1], v.shape[1] - best


def settle(alg, v, rng, steps=6000):
    """A generic point of V with [x, x^+] = 0: steepest descent of |x|^2 along the complexified gauge orbit."""
    x = v @ (rng.normal(size=v.shape[1]) + 1j * rng.normal(size=v.shape[1]))
    x /= np.linalg.norm(x)
    for _ in range(steps):
        d = alg.ad(x) @ alg.dag(x)
        r = np.linalg.norm(d) / np.linalg.norm(x) ** 2
        if r < 1e-12:
            break
        x = x - 0.25 / np.linalg.norm(x) ** 2 * (alg.ad(d) @ x)
    return x, r


def together(alg, g0, vs, order, rng):
    """Commuting directions in several planes at once, added plane by plane in the given order (a lower bound of the best one)."""
    g, w, got = g0, list(vs), {}
    for j in order:
        _, c = flat(alg, g, w[j], rng)
        got[j] = c
        if c:
            x, r = settle(alg, w[j], rng)
            assert r < 1e-9, r
            gens = [x, alg.dag(x)]
            g = commutant(alg, g, gens)
            w = [commutant(alg, y, gens) for y in w]
    return [got[j] for j in range(len(vs))], g.shape[1]


def block(*ms):
    n = sum(map(len, ms))
    out, k = np.zeros((n, n), int), 0
    for m in ms:
        out[k : k + len(m), k : k + len(m)] = m
        k += len(m)
    return out


# ------------------------------------------------------------------ models: algebra, twist maps, phases of the right planes, SM elements
def su3_seven():
    alg = Algebra(block(E6, E6, E6, A2, A2))
    w = np.linalg.inv(E6)[3] / 3
    nu = np.zeros((22, 22), int)
    for a, b, s, n in ((0, 0, 1, 6), (6, 12, 1, 6), (12, 6, 1, 6), (18, 20, 1, 2), (20, 18, 1, 2)):
        nu[a : a + n, b : b + n] = s * np.eye(n, dtype=int)
    nu[18:20, 20:22] = nu[20:22, 18:20] = np.array([[0, 1], [1, 0]])  # -1 on A2 up to a Weyl reflection: same class of automorphism
    g = alg.shift(np.r_[w, w, w, np.zeros(4)]) @ alg.lift(nu)
    # reading CNcNNW.  su3-7-breaking.md calls Y1 and X1 by the conjugate name, so in the raw roots of su3_7_check.TRIPLES colour is the straight diagonal
    # of Y1 and Y3 and the hypercharge on X1 is minus (4, -2, -2) / 6; weak = X3
    theta = np.array([1, 2, 2, 3, 2, 1])
    i6 = np.eye(6, dtype=int)
    tri = [(i6[0], i6[2]), (i6[4], i6[5]), (i6[1], -theta)]

    def vec(r, where):
        x = np.zeros(alg.n, complex)
        q = np.zeros(22, int)
        q[where : where + 6] = r
        x[alg.rank + alg.ix[tuple(q)]] = 1
        return x

    y1, y3, x1, x3 = tri[0], tri[2], tri[0], tri[2]
    col = [vec(y1[0], 0) + vec(y3[0], 0), vec(y1[1], 0) + vec(y3[1], 0)]
    weak = [vec(x3[0], 6) + vec(x3[0], 12)]
    # hypercharge: 6Y = (4, -2, -2) on X1 and (-1, -1, 2) on X3: Y = lam . H
    def lab(t, y):
        return ((y[0] - y[1]), (y[1] - y[2]), t)
    yv = np.zeros(6)
    pair = [lab(x1, (-4, 2, 2)), lab(x3, (-1, -1, 2))]
    for p, q, t in pair:  # the vector y in the span of t with y.t0 = p, y.t1 = q (per copy of E6 halves are equal)
        yv = yv + np.linalg.solve(A2.astype(float), [p, q]) @ np.array(t)
    full = np.r_[np.zeros(6), yv, yv, np.zeros(4)]
    hy = np.zeros(alg.n, complex)
    hy[: alg.l] = full @ alg.chol
    sm = col + weak + [hy]
    return alg, [g], [[1 / 6], [1 / 6], [-1 / 3]], sm + [alg.dag(x) for x in sm]


def m1():
    d = json.loads((DATA / "a2cubed_wide.json").read_text())
    m = next(x for x in d["models"] if x["key"] == "551D40AD725A")
    c = d["cases"][m["case"]]
    kinds, perm, sign = c["blocks"], c["perm"], c["sign"]
    assert kinds == "6" + "2" * 8
    alg = Algebra(block(E6, *[A2] * 8))
    off = [0, *range(6, 22, 2)]
    nu = np.zeros((22, 22), int)
    flip6 = [5, 1, 4, 3, 2, 0]
    for i, k in enumerate(kinds):
        n = 6 if k == "6" else 2
        fl = range(n) if sign[i] == 1 else (flip6 if k == "6" else (1, 0))
        for x, y in enumerate(fl):
            nu[off[i] + x, off[perm[i]] + y] = 1
    h, s = np.array(m["432 h"]) / 432, np.array(m["432 s"]) / 432
    th, ph = alg.shift(h) @ alg.lift(nu), alg.shift(s)
    a, b, w, f = [np.array(x) / 432 for x in m["432 frame a, b, w, F"]]
    y = f - (4 * a + 2 * b) / 3 - w
    sm = []
    for r in (a, b, w):  # level-2 roots: E_p + E_(nu p) for the two exchanged roots p with projection r
        x = np.zeros(alg.n, complex)
        hit = [i for i, p in enumerate(alg.R) if np.abs((p + p @ nu) / 2 - r).max() < 1e-9 and not (p @ nu == p).all()]
        assert len(hit) == 2, hit
        e = np.zeros(alg.n, complex)
        e[alg.rank + hit[0]] = 1
        x = e + th @ e
        sm.append(x)
    hy = np.zeros(alg.n, complex)
    hy[:22] = y @ alg.chol
    sm.append(hy)
    return alg, [th, ph], [[1 / 6, 1 / 3], [1 / 6, -1 / 3], [-1 / 3, 0]], sm + [alg.dag(x) for x in sm]


def t3():
    """Left lattice of T3: roots of I (planes u, w removed from A4^6); the shift s and the charges of the stored table."""
    from t3_vacuum_check import lattice

    d = json.loads((DATA / "t3_vacuum_defs.json").read_text())
    def six(z):
        return np.array([float(Fr(x)) for x in z])
    root, _ = lattice(six(d["u"]), six(d["w"]))
    u, w, s = (six(d[k]) @ root for k in ("u", "w", "s"))
    rs = [np.eye(5)[i] - np.eye(5)[j] for i in range(5) for j in range(5) if i != j]
    rs = np.array([np.r_[np.zeros(5 * f), r, np.zeros(25 - 5 * f)] for f in range(6) for r in rs])
    keep = rs[(np.abs(rs @ u) < 1e-9) & (np.abs(rs @ w) < 1e-9)]
    # simple roots of the kept system
    dirn = np.random.default_rng(0).normal(size=30)
    pos = keep[keep @ dirn > 0]
    known = {tuple(np.round(x).astype(int)) for x in pos}
    simple = np.array([r for r in pos if not any(tuple(np.round(r - q).astype(int)) in known for q in pos)])
    alg = Algebra(np.round(simple @ simple.T).astype(int), extra=22 - len(simple))
    assert len(alg.R) == len(keep)
    g = np.diag(np.r_[np.ones(alg.rank), np.exp(2j * np.pi * (alg.R @ simple @ s))])
    t = json.loads(gzip.decompress((DATA / "t3_vacuum_table.json.gz").read_bytes()))
    bas = np.array([[float(Fr(x)) for x in r] for r in d["charge basis"]]) @ root
    gi = np.array([[float(Fr(x)) for x in r] for r in t["gi"]])
    def vec(q):
        return np.array([float(Fr(x)) for x in q]) @ gi @ bas
    sm = []
    for r in t["colour and weak"]:
        p = vec(r)
        i = [i for i, x in enumerate(alg.R) if np.abs(x @ simple - p).max() < 1e-6]
        assert len(i) == 1
        x = np.zeros(alg.n, complex)
        x[alg.rank + i[0]] = 1
        sm.append(x)
    y = vec(t["Y"])
    hy = np.zeros(alg.n, complex)
    hy[: alg.l] = np.linalg.solve(simple @ simple.T, simple @ y) @ alg.chol  # the part of Y outside the roots commutes with all
    sm.append(hy)
    return alg, [g], [[1 / 6], [1 / 3], [-1 / 2]], sm + [alg.dag(x) for x in sm]


def d8():
    alg = Algebra(block(E8, E8, A2))
    e = next(np.linalg.inv(E8)[i] / 3 for i in range(8) if (roots_of(E8)[:, i] % 3 == 0).sum() == 72)  # E8 -> SU(9)
    return alg, [alg.shift(np.r_[e, e, np.linalg.inv(A2).sum(0) / 3])], [[1 / 3]], []


def d6():
    alg = Algebra(block(E8, E8, A2, A2))
    r = np.array([2, 3, 4, 6, 5, 4, 3, 2])  # highest root: shift theta / 3 gives E7 x U(1)
    assert r @ E8 @ r == 2
    x = np.linalg.inv(A2).sum(0) / 3
    return alg, [alg.shift(np.r_[r / 3, np.zeros(8), x, x])], [[1 / 3], [-1 / 3]], []


MODELS = {"T3": t3, "SU(3)^7": su3_seven, "M1": m1, "D=8 SU(9)^2 U(1)^2": d8, "D=6 E7 E8 U(1)": d6}


def study(name, seed=5):
    rng = np.random.default_rng(seed)
    alg, maps, phases, sm = MODELS[name]()
    for g in maps:  # automorphism check on a random pair
        x, y = (rng.normal(size=alg.n) for _ in range(2))
        assert np.abs(g @ (alg.ad(x) @ y) - alg.ad(g @ x) @ (g @ y)).max() < 1e-9
    g0 = eigenspace(maps, [0] * len(maps))
    vs = [eigenspace(maps, p) for p in phases]
    out = {"dim g_0": g0.shape[1], "roots of the left lattice": len(alg.R)}
    out["(dim V_j, c_j)"] = [flat(alg, g0, v, rng) for v in vs]
    out["neutral moduli"] = [int(round(np.linalg.norm(v[: alg.rank]) ** 2)) for v in vs]
    best = [together(alg, g0, vs, o, rng) for o in itertools.permutations(range(len(vs)))]
    out["all planes at once: c by order, dim of what is left"] = best
    if sm:
        k0 = commutant(alg, g0, sm)
        kv = [commutant(alg, v, sm) for v in vs]
        out["commutant of the SM in g_0 (hypercharge included)"] = k0.shape[1]
        out["SM neutral (dim, c_j)"] = [flat(alg, k0, v, rng) for v in kv]
        out["SM neutral, all planes at once"] = [together(alg, k0, kv, o, rng) for o in itertools.permutations(range(len(vs)))]
    return out


if __name__ == "__main__":
    for name in sys.argv[1:] or MODELS:
        print(name)
        for k, v in study(name).items():
            print("  ", k, ":", v)
