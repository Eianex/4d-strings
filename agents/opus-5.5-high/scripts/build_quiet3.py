# ruff: noqa: E501, E731, E741, N803, N806
"""build-quiet: a string with a turn of order three, where the sector of the division never has a massless scalar (report build-quiet.md)

Left lattice L = vectors of the Niemeier lattice A7^2 D5^2 orthogonal to an A2 (inside the second A7, or inside the second D5); right lattice E6, turned by 1/3 in its three planes.
Division: h = (-1)^F e(p.z), z = the weight of class 4 of the first SU(8) (norm 2): no root is cut, and z is also the lock of the half charges.
Turn: shift v, 3v in the root lattice, zero on the first SU(8).
solve WHERE : all v (Kac labels) -> groups, families;  WHERE = A or D, the factor that loses the A2
one WHERE N : whole content of solution N
"""
import collections
import functools
import itertools
import sys
import time

import numpy as np
from nosusy_z3_class import algebra

C = collections.Counter
whole = lambda x: np.abs(x - np.round(x)) < 1e-6
GLUE = sorted({((a + b) % 8, (a - b) % 8, (a + 2 * b) % 4, (2 * a + b) % 4) for a in range(8) for b in range(8)})
S3 = 3**-.5


def boxes(f, s, top, norm=None):
    """points x in (f + Z)^n with |x + s|^2 <= top (coordinate i counted with weight norm[i])"""
    n = len(s)
    out, free = [()], [0.]
    for i in range(n):
        w = 1. if norm is None else norm[i]
        new, nf = [], []
        for x, u in zip(out, free, strict=True):
            r = ((top - u) / w)**.5 + 1e-7
            lo = int(np.ceil(-r - s[i] - f[i]))
            for m in range(lo, int(np.floor(r - s[i] - f[i])) + 1):
                y = f[i] + m + s[i]
                new.append((*x, y))
                nf.append(u + w * y * y - 1e-12)
        out, free = new, nf
    return np.array(out).reshape(-1, n)


def factor(kind, g, s, top=2.):
    """short vectors of class g of a factor, moved by s.  A: SU(8), 8 coordinates.  a: SU(8) without an A2, (t / sqrt 3, 5 coordinates).  D: SO(10), 5 coordinates.  d: SO(10) without an A2, (t / sqrt 3, 2 coordinates)"""
    if kind in "Aa":
        f = -g / 8
        if kind == "A":
            x = boxes([f] * 8, s, top)
            return x[np.abs((x - s).sum(1)) < 1e-6]
        x = boxes([3 * f] + [f] * 5, np.r_[s[0] / S3, s[1:]], top, [1 / 3] + [1.] * 5)
        x = x[np.abs(x.sum(1) - s[0] / S3 - s[1:].sum()) < 1e-6]
        return np.c_[x[:, 0] * S3, x[:, 1:]]
    f = (g % 2) / 2
    want = {0: 0, 1: 1, 2: 1, 3: 0}[g]                                      # parity of the sum minus 5 f
    n = 5 if kind == "D" else 3
    if kind == "D":
        x = boxes([f] * 5, s, top)
        return x[(np.round((x - s).sum(1) - 5 * f).astype(int) - want) % 2 == 0]
    x = boxes([3 * f] + [f] * 2, np.r_[s[0] / S3, s[1:]], top, [1 / 3, 1., 1.])
    x = x[(np.round(x.sum(1) - s[0] / S3 - s[1:].sum() - 5 * f).astype(int) - want) % 2 == 0]
    assert n == x.shape[1]
    return np.c_[x[:, 0] * S3, x[:, 1:]]


class Lat:
    def __init__(self, where):
        self.kinds = "AaDD" if where == "A" else "AADd"
        d = [dict(A=8, a=6, D=5, d=3)[k] for k in self.kinds]
        self.off = np.r_[0, np.cumsum(d)]
        self.z = np.zeros(self.off[-1])
        self.z[:8] = np.r_[[.5] * 4, [-.5] * 4]
        self.memo = {}
        self.L = self.short(np.zeros(self.off[-1]), True)
        self.roots = self.L

    def block(self, i, g, s):
        k = i, g, tuple(np.round(s * 360).astype(int).tolist())
        if k not in self.memo:
            self.memo[k] = factor(self.kinds[i], g, s)
        return self.memo[k]

    def short(self, s, only=False):
        """vectors of norm 2 of L* + s (ONLY: of L + s)"""
        X, sp = [], [s[self.off[i]:self.off[i + 1]] for i in range(4)]
        for g in GLUE:
            b = [self.block(i, g[i], sp[i]) for i in range(4)]
            if any(not len(m) for m in b):
                continue
            n = [np.round(360 * (x * x).sum(1)).astype(int) for x in b]
            if sum(m.min() for m in n) > 720:
                continue
            for q in itertools.product(*[np.unique(m) for m in n[:3]]):
                y = [np.flatnonzero(m == c) for m, c in zip(n, (*q, 720 - sum(q)), strict=True)]
                if sum(q) > 720 or not len(y[3]):
                    continue
                o = np.meshgrid(*y, indexing="ij")
                X.append(np.hstack([x[c.ravel()] for x, c in zip(b, o, strict=True)]))
        X = np.vstack(X) if X else np.zeros((0, self.off[-1]))
        if only:                                                            # t / 3 in the class of the other coordinates
            i = next(j for j, k in enumerate(self.kinds) if k in "ad")
            o = self.off[i]
            t, y = (X[:, o] - s[o]) / S3, X[:, o + 1] - s[o + 1]
            X = X[whole(t / 3 - y) if self.kinds[i] == "a" else whole(t / 3 - y)]
        return X


@functools.cache
def lat(where):
    return Lat(where)


def turns(where):
    """all v up to the symmetries of each factor: 3v in the root lattice, zero on the first SU(8), 3 v^2 even"""
    def so(n):                                                              # SO(10): entries 0, 1, and the sum even; one entry 2 stands for the other parity; halves not needed (3 x spinor is a spinor)
        out = []
        for k in range(n + 1):
            x = np.r_[np.zeros(n - k), np.ones(k)]
            if k % 2:
                x = x.copy()
                x[-1] = -2.
            out.append(x)
            if k == n:
                out.append(x * np.r_[-1, np.ones(n - 1)])
        return out
    D = so(5)
    if where == "A":
        E = []
        for m in range(3):
            for r in itertools.combinations_with_replacement((-1, 0, 1), 5):
                if sum(r) % 3 == 0:
                    y = np.array(r, float)
                    k = (-3 * m - sum(r)) // 3
                    y[0] += 3 * k
                    E.append(np.r_[3 * m / 3 * 3**.5, y])
        parts = [[np.zeros(8)], E, D, D]
    else:
        A = [np.array(r, float) for r in itertools.combinations_with_replacement((-1, 0, 1), 8) if sum(r) % 3 == 0]
        for a in A:
            a[0] -= a.sum()
        E = []
        for m in range(3):
            for r in itertools.combinations_with_replacement((-1, 0, 1), 2):
                y = np.array(r, float)
                if (3 * m + sum(r)) % 2:
                    y[0] += 3
                E.append(np.r_[m * 3**.5, y])
        parts = [[np.zeros(8)], A, D, E]
    for q in itertools.product(*parts):
        v = np.concatenate(q) / 3
        if whole(3 * v @ v / 2):
            yield v


class String:
    def __init__(self, where, v, sign=1):
        self.M = M = lat(where)
        self.v, z = v, M.z
        R = M.roots
        a = np.round(3 * (R @ v)).astype(int) % 3
        self.gauge = R[a == 0]
        H = self.H = M.short(z, True)
        T0, T1 = M.short(v), M.short(v + z)
        b = np.round(3 * (H @ v)).astype(int) % 3
        half = ~whole(T0 @ z)
        self.real = H[b == 0]                                               # fermions in the representation of lost gauge bosons
        # left-handed fermions, each row counts three times; half 0 = ordinary, 1 = division
        self.f = np.vstack([T0[half], -sign * H[b == 1], -T1])
        self.half = np.r_[np.zeros(half.sum(), int), np.ones((b == 1).sum() + len(T1), int)]
        self.b = np.vstack([sign * R[a == 1], T0[~half]])                   # complex scalars, each three times
        self.G = algebra(self.gauge)

    def anomaly(self):
        """left-handed fermions: for the SU(N) factors the cubic sum; for every pair of directions the form tr q^3 must be proportional to one vector (Green and Schwarz)"""
        out = []
        for n, s in self.G:
            if n[0] == "A" and len(s) > 1:
                k = len(s) + 1
                w = np.linalg.inv(s @ s.T) @ s                              # fundamental weights
                A = np.round(s @ s.T)
                ends = [i for i in range(len(s)) if (A[i] == -1).sum() == 1]
                o = [ends[0]]
                while len(o) < len(s):
                    o.append(next(j for j in range(len(s)) if A[o[-1], j] == -1 and j not in o))
                q = self.f @ w[o[0]] * k
                out.append((n, round(float((q**3).sum()) / (k * (k - 1) * (k - 2)), 3)))
        return out

    def form(self):
        P = self.f
        t = P.sum(0)
        C3 = np.einsum("ai,aj,ak->ijk", P, P, P)
        I = np.eye(len(t))
        B = np.einsum("ij,k->ijk", I, t) + np.einsum("ik,j->ijk", I, t) + np.einsum("jk,i->ijk", I, t)
        # directions inside L only
        x = np.linalg.svd(self.M.roots, full_matrices=False)
        Q = x[2][x[1] > 1e-6]
        pr = lambda Z: np.einsum("ijk,ai,bj,ck->abc", Z, Q, Q, Q)
        C3, B = pr(C3), pr(B)
        k = (C3 * B).sum() / max((B * B).sum(), 1e-9)
        return round(float(np.linalg.norm(Q @ t)), 3), round(float(np.abs(C3 - k * B).max()), 6), round(float(k), 4)


def check(where="A"):
    """counts of the lattice, and the sign of the unturned states fixed by the anomaly"""
    M = lat(where)
    print("roots", len(M.roots), [n for n, _ in algebra(M.roots)], "rank", np.linalg.matrix_rank(M.roots, tol=1e-6), "| division, norm 2:", len(M.short(M.z, True)), "| norm of z", M.z @ M.z)
    V = list(turns(where))
    print("turns", len(V))
    for sign in (1, -1):
        n = C()
        for v in V[::max(1, len(V) // 40)]:
            s = String(where, v, sign)
            t, err, k = s.form()
            n["ok" if err < 1e-4 else "bad"] += 1
        print("sign", sign, dict(n))


def places(s):
    """chains a, b, w, c of SU(5): a, b roots of colour, c the weak root, w a lost gauge boson (fermion of the division, whole charge, w = z modulo L, so the lock holds for every state).
    One per choice of factors and net numbers; gives (factors, nets of Q u d L e or as in KIND, by half, chain)"""
    from build_nolock import KIND
    K = np.round(2 * np.array(list(KIND.values()))).astype(int)
    of = {}
    for i, (_n, x) in enumerate(s.G):
        pr = np.linalg.pinv(x) @ x
        for j in np.flatnonzero(np.abs(s.gauge - s.gauge @ pr).max(1) < 1e-5):
            of[int(j)] = i
    g, out = s.gauge, {}
    simple = np.vstack([x for _, x in s.G])
    W = s.real[(s.real @ simple.T < 1e-5).all(1)]                           # lowest weights
    for w in W:
        q = np.round(g @ w).astype(int)
        down = np.flatnonzero(q == -1)
        for fb in {of[int(j)] for j in down}:
            b = next(j for j in down if of[int(j)] == fb)
            As = np.flatnonzero((q == 0) & np.array([of[int(j)] == fb for j in range(len(g))]) & (np.round(g @ g[b]) == -1))
            for c in down:
                if abs(g[c] @ g[b]) > .1 or not len(As):
                    continue
                for a in As:
                    if abs(g[a] @ g[c]) > .1:
                        continue
                    S = np.array([g[a], g[b], w, g[c]])
                    l = np.round(2 * s.f @ S.T).astype(int)
                    net = tuple(tuple(int((l[s.half == h] == y).all(1).sum() - (l[s.half == h] == -y).all(1).sum()) for y in K) for h in (0, 1))
                    key = s.G[fb][0], s.G[of[int(c)]][0], net
                    out.setdefault(key, S)
                    break
    return out


def solve(where, first="0", last="99999", clock="100"):
    t0, n = time.time(), C()
    V = list(turns(where))
    for i, v in list(enumerate(V))[int(first):int(last)]:
        if time.time() - t0 > float(clock):
            print("stopped at", i)
            break
        s = String(where, v)
        n["strings"] += 1
        names = "+".join(x for x, _ in s.G)
        pl = places(s)
        n["with a place for our forces"] += bool(pl)
        tot = {k: tuple(a + b for a, b in zip(*k[2], strict=True)) for k in pl}
        n["five equal nets"] += any(len(set(x)) == 1 for x in tot.values())
        good = [k for k, x in tot.items() if len(set(x)) == 1 and abs(x[0]) == 1]
        n["three families"] += bool(good)
        if good:
            print(i, names, "fermions", 3 * len(s.f), "scalars", 3 * len(s.b), "| anomalous", s.form(), good, flush=True)
        n["nets", tuple(sorted(set(tot.values())))[:3]] += 1
    for a, b in sorted(n.items(), key=lambda x: -x[1])[:25]:
        print("   ", b, a)


if __name__ == "__main__":
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print(round(time.time() - t0), "s")
