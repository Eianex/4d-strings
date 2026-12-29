# ruff: noqa: E501, E741
r"""D = 8, turns by 1/4 and 1/6: every shift v of every family of origin25_frames.py, and the tachyons of the turned sectors  (task origin-25).

g = tau^ e(v.w), tau^ the lift with e^w -> e^w on the vectors kept by tau.  g^N = 1 on II_(18,2) with N = 2 n, so N v is in I = vectors of C kept by tau.
Equivalences used: v ~ v + projection of C, and the affine reflections of the currents: an orbit of length l of roots a has a current kept by g if l v.a + [l even] a.tau^(l/2) a / 2 is whole.
So v runs over the points of a product of simplices (one for each orbit of simple factors) times a finite set along the U(1) directions: a finite and complete list.
Sector k:  E_L = -1 + sum t (1 - t)/4 + p^2/2 + oscillators,  p in (projection of C*) + k v + beta_k,  beta_k.w = w.tau^(k/2) w/2 on the vectors kept by tau^k (k even).
Sectors with k prime to N: every state on the right levels is physical.  Run: python FILE quarter|sixth|..
"""
import itertools
import sys
from collections import defaultdict
from fractions import Fraction as Fr

import numpy as np
from origin20_energy import lll
from origin21_quarter import basis
from origin25_frames import FAM, families, order
from scipy.optimize import linprog

TOL = 1e-6


def right_levels(k, n):
    """{energy < 0: [(r_1 + k/n, oscillator phase)]} of the right side in sector k of the turn by 1/n (even parent: weights of V and S)."""
    out = defaultdict(list)
    ph = Fr(k, n)
    f = ph % 1
    rs = [(a, b) for a in range(-4, 5) for b in (0, 1, 2, 3) if (a + b) % 2] + [(Fr(a, 2), Fr(3, 4)) for a in range(-9, 10, 2)]
    mult = {0: 1, 1: 6, 2: 12, 3: 8, Fr(3, 4): 4}
    for a, b in rs:
        E = (a + ph)**2 / Fr(2) + Fr(b) / 2 - Fr(1, 2) + f * (1 - f) / 2
        for i, j, l in itertools.product(range(8), repeat=3):
            if f == 0 and (i or j):
                continue
            x = E + i * f + j * (1 - f) + l
            if x < 0:
                out[x] += [(a, i - j)] * mult[b]
    return dict(out)


def line(gen):
    """Basis of the lattice spanned by parallel vectors."""
    k = int(np.argmax((gen * gen).sum(1)))
    x = gen @ gen[k] / (gen[k] @ gen[k])
    f = [Fr(float(t)).limit_denominator(5000) for t in x]
    assert max(abs(float(a) - t) for a, t in zip(f, x, strict=True)) < 1e-9
    den = int(np.lcm.reduce([a.denominator for a in f]))
    return gen[k][None] * int(np.gcd.reduce([int(a * den) for a in f])) / den


class Coset:
    """Short vectors of x + lattice, for many x."""

    def __init__(self, B):
        self.n = len(B)
        if not self.n:
            return
        self.B = lll(B @ B.T) @ B
        self.G = self.B @ self.B.T
        self.L = np.linalg.cholesky(self.G)
        self.inv = np.linalg.solve(self.G, self.B)

    def __call__(self, x, bound):
        if not self.n:
            return x[None] if x @ x <= bound + TOL else x[None][:0]
        c = self.inv @ x
        n, L = self.n, self.L
        X, R = np.zeros((1, 0)), np.array([float(bound) + TOL])
        for j in range(n - 1, -1, -1):
            m = X @ L[j + 1:, j][::-1] / L[j, j] if j < n - 1 else np.zeros(1)
            r = np.sqrt(np.maximum(R, 0)) / L[j, j]
            lo, hi = np.ceil(-m - r - c[j] - 1e-9), np.floor(-m + r - c[j] + 1e-9)
            k = np.maximum(hi - lo + 1, 0).astype(int)
            i = np.repeat(np.arange(len(X)), k)
            if not len(i):
                return np.zeros((0, self.B.shape[1]))
            y = lo[i] + np.arange(len(i)) - np.repeat(np.cumsum(k) - k, k) + c[j]
            X, R = np.c_[X[i], y], R[i] - ((y + m[i]) * L[j, j])**2
        return X[:, ::-1] @ self.B


class Family:
    def __init__(self, L, m, n, extra=()):
        """extra: angles (turns) of more left directions turned by g outside of C (Lam_n not reduced to the right plane)."""
        self.L, self.n, self.N, self.extra = L, n, 2 * n, extra
        d = L.C.shape[1]
        P = np.linalg.pinv(L.C) @ L.C
        self.T = L.dual.T @ m @ L.C                                     # x -> x T
        self.P = P
        self.m = m
        self.pw = [P]
        for _ in range(self.N):
            self.pw.append(self.pw[-1] @ self.T)
        self.ord = order(m)
        self.proj = [sum(self.pw[(k * j) % self.ord] for j in range(self.ord)) / self.ord for k in range(self.N)]       # on the vectors kept by tau^k
        tr = [np.trace(self.pw[j]) for j in range(self.ord)]
        self.mult = [round(sum(tr[j] * np.exp(-2j * np.pi * j * a / self.ord) for j in range(self.ord)).real / self.ord) for a in range(self.ord)]   # directions with angle a/ord
        self.sec = {}
        self.I = self.kept(1)
        self.d = d
        self.dual1 = basis(L.dual @ self.proj[1])
        self.blocks()

    def kept(self, k):
        """Basis of the vectors of C kept by tau^k."""
        F = basis(self.L.dual @ self.proj[k])
        return np.linalg.solve(F @ F.T, F)

    def sector(self, k):
        if k not in self.sec:
            ang = [Fr(a * k, self.ord) % 1 for a in range(self.ord) for _ in range(self.mult[a])] + [Fr(x) * k % 1 for x in self.extra]
            E0 = -1 + sum(t * (1 - t) for t in ang) / Fr(4)
            K = self.kept(k)
            beta = np.zeros(self.d)
            if k % 2 == 0:
                t = np.einsum("ij,ij->i", K, K @ self.pw[k // 2]) / 2
                beta = np.linalg.solve(K @ K.T, t) @ K
            osc = defaultdict(int)                                     # oscillators below 1
            modes = [t for t in ang if t]
            osc[Fr(0)] = 1
            for t in modes:
                new = defaultdict(int)
                for e, z in osc.items():
                    i = 0
                    while e + i * t <= 1:
                        new[e + i * t] += z
                        i += 1
                osc = new
            osc[Fr(1)] += 24 - len(modes) if len(osc) else 0
            nk = 20 + 0
            # degeneracy^2 = det(1 - phi^k) on the turned part / its discriminant
            p = Fr(k, self.n) % 1
            det = np.prod([abs(1 - np.exp(2j * np.pi * float(t))) for t in modes] or [1.]) * (abs(1 - np.exp(2j * np.pi * float(p)))**2 if p else 1)
            self.sec[k] = E0, Coset(np.linalg.solve(K @ K.T, K)), beta, dict(osc), det / np.linalg.det(K @ K.T) if nk else 0
        return self.sec[k]

    def left(self, k, v, levels):
        """{level: list of (momenta, oscillator energy, number of oscillator states)} of the left states of sector k on the given levels."""
        E0, C, beta, osc, _ = self.sector(k)
        top = 2 * float(max(levels) - E0)
        if top < -TOL:
            return {}
        w = C(k * v + beta, top)
        e = float(E0) + (w * w).sum(1) / 2
        out = {}
        for l in levels:
            r = [(w[np.abs(e + float(o) - float(l)) < TOL], o, z) for o, z in osc.items()]
            r = [x for x in r if len(x[0])]
            if r:
                out[l] = r
        return out

    def blocks(self):
        """Simplices of the affine reflections, one for each orbit of simple factors, and the U(1) part."""
        L, N = self.L, self.N
        owner = {}
        for i, c in enumerate(L.comp):
            for a in c:
                owner[tuple(np.round(a, 5) + 0.)] = i
        nxt = [owner[tuple(np.round(L.comp[i][0] @ self.T, 5) + 0.)] for i in range(len(L.comp))]
        left, self.block = set(range(len(nxt))), []
        while left:
            o = [min(left)]
            while nxt[o[-1]] != o[0]:
                o.append(nxt[o[-1]])
            left -= set(o)
            self.block.append((o, *self.simplex(np.concatenate([L.comp[i] for i in o]))))
        # U(1) part: projection of I / N modulo the projection of C
        S = np.concatenate([L.Sall @ self.proj[1]]) if len(L.Sall) else np.zeros((0, self.d))
        Q = self.proj[1] - (np.linalg.pinv(S, rcond=1e-8) @ S if len(S) else 0)
        r = round(np.trace(Q))
        self.upts = [np.zeros(self.d)]
        if r:
            span = basis if r > 1 else line
            big, sm = span(self.I @ Q) / N, span(self.L.C @ self.proj[1] @ Q)
            k = np.round(sm @ np.linalg.pinv(big)).astype(int)
            pts = {}
            m = abs(round(np.linalg.det(k)))
            inv = np.linalg.pinv(sm)
            for c in itertools.product(range(m), repeat=r):
                x = np.array(c) @ big
                y = np.round((x @ inv) % 1, 6) % 1
                pts.setdefault(tuple(y), (x @ inv) @ sm)
                if len(pts) == m:
                    break
            assert len(pts) == m
            self.upts = list(pts.values())

    def simplex(self, R):
        """(walls, points v of the simplex with N v.a whole for the restricted roots a)."""
        N, seen = self.N, {}
        for a in R:
            x, l = a @ self.T, 1
            while np.abs(x - a).max() > TOL:
                x, l = x @ self.T, l + 1
            off = 0. if l % 2 else float(np.round(a @ self.pw[l // 2] @ a) % 2) / 2
            b = a @ self.proj[1]
            if b @ b < TOL:
                continue
            seen[tuple(np.round(b, 6) + 0.), l] = (b, l, off)
        items = list(seen.values())
        B = np.array([x[0] for x in items])
        F = lll_frame(B)
        x0 = np.random.default_rng(3).normal(size=len(F)) @ F
        x0 *= .013 / np.linalg.norm(x0)
        lo = []
        for b, l, off in items:                                        # b.v > h, h the greatest hyperplane (whole - off)/l below x0
            lo.append((np.floor(l * (b @ x0) + off) - off) / l)
        A, h = B @ F.T, np.array(lo)
        # the constraints for b and -b give both sides; one for each direction and value
        uni = {}
        for a, t in zip(A, h, strict=True):
            s = np.linalg.norm(a)
            uni[tuple(np.round(np.r_[a / s, t / s], 6) + 0.)] = (a, t)
        A, h = np.array([x[0] for x in uni.values()]), np.array([x[1] for x in uni.values()])
        keep, z0 = [], F @ x0
        act = np.ones(len(A), bool)
        for i in range(len(A)):
            act[i] = False
            res = linprog(A[i], A_ub=-A[act], b_ub=-h[act], bounds=[(z0[j] - 9, z0[j] + 9) for j in range(len(F))], method="highs")
            if res.status == 0 and res.fun >= h[i] - 1e-7:
                continue
            act[i] = True
            keep.append(i)
        A, h = A[act], h[act]
        assert len(A) == len(F) + 1, (len(A), len(F))
        u, s, vt = np.linalg.svd(A.T)
        rel = vt[-1] / vt[-1][np.argmax(np.abs(vt[-1]))]
        rel = np.abs(rel)
        rel = rel / rel.min()
        tot = -(rel @ h) * N                                           # sum rel_j n_j = tot, n_j = N (a_j.v - h_j)
        rel_, F_, A_, h_ = rel, F, A, h
        inv = np.linalg.pinv(A).T @ F

        def gen():
            """Points in chunks."""
            for n in solutions(rel_, tot):
                X = (n / N + h_) @ inv
                assert np.abs(X @ F_.T @ A_.T - n / N - h_).max() < 1e-6
                yield X
        return [round(float(x), 3) for x in rel], gen, float(tot)

    def shifts(self):
        """All v with N v in I and whole levels in sector 1."""
        N, D = self.N, self.dual1
        e0 = float(self.sector(1)[0] - min(right_levels(1, self.n)))
        parts = [(count(b[1], b[3]), b[2]) for b in self.block] + [(len(self.upts), lambda: iter([np.array(self.upts)]))]
        parts = [p[1] for p in sorted(parts, key=lambda x: x[0])]
        den = int(np.lcm(240, self.L.det))
        hsh = np.random.default_rng(11).integers(1, 2**31, len(D))

        def keys(X, sign=1):
            z = N * X @ D.T * den                                        # products are rational with a denominator that divides den
            r = np.round(z).astype(np.int64)
            assert np.abs(z - r).max() < 1e-3, "denominator"
            return (sign * r % den) @ hsh
        cur, ck = np.zeros((1, self.d)), np.zeros(1, np.int64)
        for i, g in enumerate(parts):
            if i < len(parts) - 1:
                X = np.concatenate(list(g()))
                cur = (cur[:, None] + X[None]).reshape(-1, self.d)
                continue
            ck = keys(cur, -1)
            o = np.argsort(ck, kind="stable")
            cur, ck = cur[o], ck[o]
            nc = (cur * cur).sum(1) / 2
            for X in g():
                k = keys(X)
                lo, hi = np.searchsorted(ck, k, "left"), np.searchsorted(ck, k, "right")
                m = hi - lo
                j = np.repeat(np.arange(len(X)), m)
                if not len(j):
                    continue
                c = np.arange(len(j)) - np.repeat(np.cumsum(m) - m, m) + lo[j]
                x = N * (e0 + nc[c] + (X[j] * X[j]).sum(1) / 2)
                ok = np.abs(x - np.round(x)) < 1e-5
                yield from cur[c[ok]] + X[j[ok]]


def count(rel, tot):
    """Number of whole n_j >= 0 with sum rel_j n_j = tot."""
    r, t = np.round(np.array(rel) * 2).astype(int), round(2 * tot)
    c = np.zeros(t + 1, dtype=object)
    c[0] = 1
    for x in r:
        for i in range(x, t + 1):
            c[i] += c[i - x]
    return c[t]


def solutions(rel, tot, block=200_000):
    """The same solutions, as arrays of at most about `block` rows."""
    r, t = np.round(np.asarray(rel) * 2).astype(int), round(2 * tot)
    assert np.abs(np.asarray(rel) * 2 - r).max() < 1e-6 and abs(2 * tot - t) < 1e-5
    can = [np.array([count(np.array(r[j:]) / 2, x / 2) if j < len(r) else int(x == 0) for x in range(t + 1)], float) for j in range(len(r) + 1)]
    stack = [(0, np.zeros((1, 0), np.int64), np.array([t]))]
    while stack:
        j, X, left = stack.pop()
        if j == len(r):
            yield X
            continue
        if len(X) > 1 and can[j][left].sum() > block:
            h = len(X) // 2
            stack += [(j, X[h:], left[h:]), (j, X[:h], left[:h])]
            continue
        m = left // r[j] + 1
        i = np.repeat(np.arange(len(X)), m)
        n = np.arange(len(i)) - np.repeat(np.cumsum(m) - m, m)
        l2 = left[i] - n * r[j]
        ok = can[j + 1][l2] > 0
        stack.append((j + 1, np.c_[X[i[ok]], n[ok]], l2[ok]))


def lll_frame(B):
    u, s, vt = np.linalg.svd(B, full_matrices=False)
    return vt[s > 1e-8]


EXTRA = {"quarter2": (Fr(1, 4), Fr(3, 4)), "fifth": (Fr(2, 5), Fr(3, 5))}
GEN = {3: (1, 5), 5: (1, 3), 4: (1, 3), 6: (1, 5)}

if __name__ == "__main__":
    kind = sys.argv[1]
    n = FAM[kind][1]
    lev = {k: sorted(right_levels(k, n)) for k in range(1, 2 * n)}
    print("right levels", {k: [str(x) for x in v] for k, v in lev.items()})
    for L, _, _, ok in families(kind):
        for m, _ in ok:
            F = Family(L, m, n, EXTRA.get(kind, ()))
            deg = [round(float(F.sector(k)[4]), 4) for k in range(1, n + 1)]
            print(L.name, "|", L.label(), "order", F.ord, "angles", F.mult, "| simplices", [(len(b[0]), b[1], count(b[1], b[3])) for b in F.block], "U1", len(F.upts), "| degeneracy^2", deg, flush=True)
            if abs(np.sqrt(deg[0]) - round(np.sqrt(deg[0]))) > 1e-3:
                print("    not whole: no such string")
                continue
            if "count" in sys.argv:
                print("    shifts", sum(1 for _ in F.shifts()), flush=True)
