# ruff: noqa: E501, E731, E741
r"""Exact test of the end of the four-letter ray (task origin-11, step 1): spectrum of the (0,2) Landau-Ginzburg family by Hamiltonian truncation.

Family J_i = x_i^2 + l (monomial of two other letters), n letters.  At l = 0 it is n free bosons on each side; the left current along (1..1) and the R current decouple, so the
interacting part has central charges (n - 1, n - 1).  The deformation is a sum of (1, 1) vertex operators
  V = sum_i sum_{a in T_i} eps  exp(i p_i X_L + i q_ia X_R) + h.c.,   p_i = left charge, q_ia = R_i - sqrt3 e_a  (G^- acting on the chiral field), all of norm 2.
H = L0 + Lbar0 + g V on the unit circle, on all states with L0 = Lbar0 <= cut.  Nothing about a line, a sphere or a limit is put in.
Units: the scale of H is fixed by the chiral fields x_a, whose weights are protected; quadratic monomials are the second protected set and measure the error.
"""
import itertools
from functools import cache

import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh

S3 = np.sqrt(3)
RAYS = {"triangle": [(-2, 1, 1), (1, -2, 1), (1, 1, -2)], "four": [(-2, 1, 1, 0), (0, -2, 1, 1), (1, 0, -2, 1), (1, 1, 0, -2)]}


def partitions(n, m=None):
    m = n if m is None else m
    if n == 0:
        yield ()
    for k in range(min(n, m), 0, -1):
        for r in partitions(n - k, k):
            yield (k, *r)


class Fock:
    """d free bosons; states of level N as tuples of occupations ((n, axis) -> count); vertex exp(i v X) between levels, zero modes removed."""

    def __init__(self, d, cut):
        self.d, self.cut = d, cut
        self.one = {}  # single boson: list of partitions by level
        self.parts = [list(partitions(n)) for n in range(cut + 1)]
        self.lv = []
        for N in range(cut + 1):
            s = []
            for c in itertools.product(range(N + 1), repeat=d):
                if sum(c) == N:
                    s += [tuple(zip(c, w, strict=True)) for w in itertools.product(*[range(len(self.parts[x])) for x in c])]
            self.lv.append(s)
        self.dim = [len(s) for s in self.lv]

    @cache  # noqa: B019
    def single(self, a, b, x):
        """<level a| exp(x sum a_-n/n) exp(-x sum a_n/n) |level b> for one boson, momentum x."""
        out = np.empty((len(self.parts[a]), len(self.parts[b])))
        for i, u in enumerate(self.parts[a]):
            for j, w in enumerate(self.parts[b]):
                t = 1.0
                for n in set(u) | set(w):
                    t *= mode(u.count(n), w.count(n), x / np.sqrt(n))
                out[i, j] = t
        return out

    @cache  # noqa: B019
    def vertex(self, a, b, v):
        r = np.ones((self.dim[a], self.dim[b]))
        A, B = self.lv[a], self.lv[b]
        for k in range(self.d):
            la, ia = np.array([s[k][0] for s in A]), np.array([s[k][1] for s in A])
            lb, ib = np.array([s[k][0] for s in B]), np.array([s[k][1] for s in B])
            t = np.empty_like(r)
            for x in set(la):
                for y in set(lb):
                    I, J = np.nonzero(la == x)[0], np.nonzero(lb == y)[0]
                    t[np.ix_(I, J)] = self.single(int(x), int(y), v[k])[np.ix_(ia[I], ib[J])]
            r *= t
        return r


@cache
def mode(m, n, y):
    """<m| exp(y a^+) exp(-y a) |n> for one oscillator."""
    from math import factorial as f

    return sum(y ** (m - k) * (-y) ** (n - k) * np.sqrt(f(m) * f(n)) / (f(m - k) * f(n - k) * f(k)) for k in range(min(m, n) + 1))


class Ray:
    def __init__(self, name, cut):
        self.P = np.array(RAYS[name])  # sqrt3 * p_i
        n = self.n = self.P.shape[1]
        self.cut = cut
        Q, _ = np.linalg.qr(np.c_[np.ones(n), np.eye(n)[:, :n - 1]])
        self.fr = Q[:, 1:].T  # frame orthogonal to (1..1)
        self.F = Fock(n - 1, int(cut + 1e-9))
        # lattice generators (sqrt3 * left, sqrt3 * right) : v_i chiral fields and g_a = supercurrent
        T = [tuple(np.nonzero(r)[0]) for r in self.P]
        self.v = [np.r_[r, np.isin(np.arange(n), t).astype(int)] for r, t in zip(self.P, T, strict=True)]
        self.g = [np.r_[np.zeros(n, int), -3 * np.eye(n, dtype=int)[a]] for a in range(n)]
        gen = np.array([*self.v, *self.g])
        self.basis = hnf(gen)
        eta = np.r_[np.ones(n), -np.ones(n)]
        self.B = np.round((self.basis * eta) @ self.basis.T / 3).astype(int)
        self.inv = np.linalg.pinv(self.basis.astype(float))
        self.ops = []
        for vi, t in zip(self.v, T, strict=True):
            for a in t:
                self.ops.append((tuple(int(x) for x in vi + self.g[a]), self.eps(self.g[a], vi)))

    def co(self, x):
        c = np.asarray(x) @ self.inv
        assert np.abs(c - np.round(c)).max() < 1e-6
        return np.round(c).astype(int)

    def eps(self, a, b):
        """Cocycle: eps(a, b) eps(b, a) = (-1)^(a.b + a^2 b^2)."""
        a, b = self.co(a), self.co(b)
        d = np.diag(self.B)
        M = np.tril(self.B + np.outer(d, d), -1)
        return 1 - 2 * int(a @ M @ b % 2)

    def sector(self, shift):
        """Momenta (sqrt3 left | sqrt3 right) = shift + even combinations of the operators; shift in letters, the same on both sides."""
        n = self.n
        self.s0 = np.r_[shift, shift].astype(float)
        self.off = float(sum(shift)) ** 2 / n / 6  # weight of the decoupled bosons
        start = tuple([0] * (2 * n))
        seen, new = {start}, [start]
        lvl = lambda a: (((np.array(a) + self.s0).reshape(2, n) ** 2).sum(1)) / 6 - self.off
        lim = self.cut + 2.01
        while new:
            nx = []
            for a in new:
                for o, _ in self.ops:
                    for s in (1, -1):
                        b = tuple(x + s * y for x, y in zip(a, o, strict=True))
                        if b not in seen and lvl(b).max() < lim:
                            seen.add(b)
                            nx.append(b)
            new = nx
        self.blocks, N = {}, 0
        for a in sorted(seen):
            hl, hr = lvl(a)
            if max(hl, hr) > self.cut + 1e-9:
                continue
            d = round(hl - hr)
            assert abs(hl - hr - d) < 1e-6
            for nl in range(int(self.cut - hl + 1e-6) + 1):
                nr = nl + d
                if 0 <= nr <= self.F.cut and hl + nl <= self.cut + 1e-6:
                    m = self.F.dim[nl] * self.F.dim[nr]
                    self.blocks[(a, nl)] = (N, nl, nr, hl + nl)
                    N += m
        self.N = N
        self.h0 = np.empty(N)
        for (o, nl, nr, h) in self.blocks.values():
            self.h0[o:o + self.F.dim[nl] * self.F.dim[nr]] = 2 * h
        by = {}
        for (a, nl) in self.blocks:
            by.setdefault(a, []).append(nl)
        self.terms = []
        proj = lambda x: tuple(np.round(self.fr @ np.array(x) / S3, 12))
        for o, e0 in self.ops:
            vl, vr = proj(o[:n]), proj(o[n:])
            for a in by:
                b = tuple(x + y for x, y in zip(a, o, strict=True))
                if b in by:
                    e = e0 * self.eps(o, a)
                    for x in by[a]:
                        for y in by[b]:
                            A, B = self.blocks[(a, x)], self.blocks[(b, y)]
                            self.terms.append((A, B, e, self.F.vertex(B[1], A[1], vl), self.F.vertex(B[2], A[2], vr)))
        return self

    def matvec(self, g, x):
        out = self.h0 * x
        d, gc = self.F.dim, np.conj(g)
        for (oa, la, ra, _), (ob, lb, rb, _), e, WL, WR in self.terms:
            na, nb = d[la] * d[ra], d[lb] * d[rb]
            X = x[oa:oa + na].reshape(d[la], d[ra])
            Y = x[ob:ob + nb].reshape(d[lb], d[rb])
            out[ob:ob + nb] += (g * e) * (WL @ X @ WR.T).ravel()
            out[oa:oa + na] += (gc * e) * (WL.T @ Y @ WR).ravel()
        return out

    def levels(self, g, k, tol=1e-8):
        dt = complex if abs(np.imag(g)) > 1e-14 else float
        g = g if dt is complex else float(np.real(g))
        if self.N < 400:
            m = np.array([self.matvec(g, r) for r in np.eye(self.N, dtype=dt)]).T
            assert np.abs(m - m.conj().T).max() < 1e-9
            return np.linalg.eigvalsh(m)[:k]
        A = LinearOperator((self.N, self.N), matvec=lambda x: self.matvec(g, x.ravel()), dtype=dt)
        v0 = np.random.default_rng(1).normal(size=self.N)
        return np.sort(eigsh(A, k=k, which="SA", tol=tol, v0=v0.astype(dt), ncv=max(3 * k, 30))[0])


def hnf(rows):
    """Integer row basis."""
    m = [list(map(int, r)) for r in rows]
    out, c = [], 0
    while m and c < len(m[0]):
        nz = [r for r in m if r[c]]
        z = [r for r in m if not r[c]]
        while len(nz) > 1:
            nz.sort(key=lambda r: abs(r[c]))
            p = nz[0]
            nz = [p] + [[x - (r[c] // p[c]) * y for x, y in zip(r, p, strict=True)] for r in nz[1:]]
            z += [r for r in nz if not r[c]]
            nz = [r for r in nz if r[c]]
        out += nz
        m = [r for r in z if any(r)]
        c += 1
    return np.array(out)


def table(name, cut, gs, k=6):
    n = len(RAYS[name][0])
    r = Ray(name, cut)
    e = {}
    for lab, sh in (("1", [0] * n), ("x", [1] + [0] * (n - 1)), ("xx", [1, 1] + [0] * (n - 2))):
        r.sector(sh)
        e[lab] = r.N, [r.levels(g, k if lab == "1" else 3) for g in gs]
    return e


if __name__ == "__main__":
    import sys

    name, cut, ph = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    gs = [float(x) * np.exp(2j * np.pi * ph) for x in sys.argv[4].split(",")]
    n = len(RAYS[name][0])
    wx = 2 * (1 / 6 - 1 / 6 / n)
    e = table(name, cut, gs)
    print(name, "cut", cut, "states", {k: v[0] for k, v in e.items()}, "free gap of x", wx)
    for i, g in enumerate(gs):
        a, x, y = (np.array(e[k][1][i]) for k in ("1", "x", "xx"))
        v = (x[0] - a[0]) / wx
        print(f"|g| {abs(g):.3f} E0 {a[0]:.4f} v {v:.4f} xx {(y[0] - a[0]) / v:.4f} (free {2 * (1 / 3 - 4 / 6 / n):.4f})  neutral h+hbar", np.round((a[1:] - a[0]) / v, 4), "x", np.round((x - a[0]) / v, 3))
