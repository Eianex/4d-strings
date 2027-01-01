# ruff: noqa: E501, E731, E741, N803, N806
"""build-nofall: a string with a turn of order three, where the sector of the division never has a massless scalar (report build-nofall.md)

Left lattice L = vectors of the Niemeier lattice A7^2 D5^2 orthogonal to an A2 (inside the second A7, or inside the second D5); right lattice E6, turned by 1/3 in its three planes.
Division: h = (-1)^F e(p.z), z = the weight of class 4 of the first SU(8) (norm 2): no root is cut, and z is also the lock of the half charges.
Turn: shift v, 3v in the root lattice, zero on the first SU(8).
WHERE = A or D, the factor that loses the A2; N = number of the turn; COEF = data/higgs_zero_counting.json
check WHERE : tachyons and anomalies;  solve WHERE FIRST LAST CLOCK : all the turns -> three families;  content, slopes, first, only, true, forces WHERE N COEF : content, one-loop masses, steepest directions, forces
fall WHERE N COEF WALL STARTS FREE LOCK : where the string goes alone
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

    def coset(self, X, s):
        """class (0, 1, 2) in L* / L of the rows X of L* + s"""
        i = next(j for j, k in enumerate(self.kinds) if k in "ad")
        o = self.off[i]
        return np.round(3 * ((X[:, o] - s[o]) / S3 / 3 - (X[:, o + 1] - s[o + 1]))).astype(int) % 3

    def short(self, s, only=False, norm=2.):
        """vectors of norm NORM of L* + s (ONLY: of L + s)"""
        top = round(360 * norm)
        X, sp = [], [s[self.off[i]:self.off[i + 1]] for i in range(4)]
        for g in GLUE:
            b = [self.block(i, g[i], sp[i]) for i in range(4)]
            if any(not len(m) for m in b):
                continue
            n = [np.round(360 * (x * x).sum(1)).astype(int) for x in b]
            if sum(m.min() for m in n) > top:
                continue
            for q in itertools.product(*[np.unique(m) for m in n[:3]]):
                y = [np.flatnonzero(m == c) for m, c in zip(n, (*q, top - sum(q)), strict=True)]
                if sum(q) > top or not len(y[3]):
                    continue
                o = np.meshgrid(*y, indexing="ij")
                X.append(np.hstack([x[c.ravel()] for x, c in zip(b, o, strict=True)]))
        X = np.vstack(X) if X else np.zeros((0, self.off[-1]))
        if only:
            X = X[self.coset(X, s) == 0]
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
        self.turned = np.r_[np.zeros((a == 1).sum(), bool), np.ones((~half).sum(), bool)]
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


def check(where="A", every="20"):
    """lattice, possible tachyons, and the anomalies of one turn in EVERY"""
    M = lat(where)
    low = {n: len(M.short(M.z, True, norm=n)) for n in (1., 0.)}
    print("L: roots", len(M.roots), [n for n, _ in algebra(M.roots)], "| L + z: norm 2", len(M.short(M.z, True)), "| tachyons would need norm 1 or 0:", low)
    V, n = list(turns(where)), C()
    for v in V[::int(every)]:
        s = String(where, v)
        _t, err, k = s.form()
        n["tr q^3 = k (q.q) (T.q) with k", k, "error below 1e-5", err < 1e-5, "SU(N)^3 zero", all(abs(x[1]) < 1e-3 for x in s.anomaly())] += 1
    print("turns", len(V), "checked", dict(n))


class Near:
    """light vectors of a string in the form nosusy_htypes_mass wants: get(k, a, n) = (vectors of norm n of L* + k v + a z, their class in L* / L)"""
    def __init__(self, s):
        self.s, self.v, self.d, self.cap = s, s.v, s.M.z, {}

    def get(self, k, a, n):
        if (k, a, n) not in self.cap:
            y = k * self.v + a * self.d
            X = self.s.M.short(y, norm=n)
            self.cap[k, a, n] = X, self.s.M.coset(X, y)
        return self.cap[k, a, n]


def masses(s, coef):
    """scalars (weights, class 0 to 3: unturned and the three cosets of the turned ones), one-loop mass^2 in units g^2 M_s^2 / 96 pi^2 from the counting of nosusy_htypes_mass: smooth part, anomalous part; True where the counting is fixed"""
    import nosusy_htypes_mass as N
    from nosusy_htypes_flat import Mass
    X = Near(s)

    def glue(_x, j):
        for n in (2., 4 / 3, 2 / 3):
            p, q = X.get(1, 0, n)
            if (q == j).any():
                p = p[q == j][0]
                break
        for r in (np.zeros((1, len(p))), s.M.roots, *(s.M.roots + r for r in s.M.roots)):
            y = p + r
            ok = whole((y * y).sum(1) / 2)
            if ok.any():
                return y[ok][0]
        raise ValueError
    N.glue, old = glue, N.glue
    T = N.table(X)
    N.glue = old
    mass = Mass(coef)
    cl = np.where(s.turned, 1 + s.M.coset(s.b, s.v), 0) if len(s.b) else np.zeros(0, int)
    m, known = np.zeros(len(s.b)), np.zeros(len(s.b), bool)
    for i in range(4):
        k = cl == i
        if k.any():
            m[k], known[k] = mass(T, i, s.b[k])
    fi = 2 * s.b.sum(0) + s.f.sum(0)
    return cl, m, s.b @ fi, known


def steep(W, m):
    """least mean mass^2 along D = 0 (linear program), and the weights that are on"""
    from scipy.optimize import linprog
    r = linprog(m, A_eq=np.vstack([W.T, np.ones(len(W))]), b_eq=np.r_[np.zeros(W.shape[1]), 1.], method="highs")
    return (None, None) if r.status else (round(float(r.fun), 2), np.flatnonzero(r.x > 1e-8))


def slopes(where, which, coef):
    """one-loop masses at the empty point and the steepest directions with D = 0"""
    V = list(turns(where))
    for i in map(int, which.split(",")):
        s = String(where, V[i])
        cl, m, fi, known = masses(s, coef)
        print(where, i, "+".join(x for x, _ in s.G), "fermions", 3 * len(s.f) + len(s.real), "scalars", 3 * len(s.b), "classes", dict(C(cl.tolist())), "| masses fixed by the counting", int(known.sum()), "of", len(m))
        print("    smooth", sorted(C(m.round(1).tolist()).items())[:14], "\n    with the anomalous part", sorted(C((m + fi).round(1).tolist()).items())[:14])
        a, on = steep(s.b, m)
        print("    steepest with D = 0:", a, None if on is None else dict(C(cl[on].tolist())))
        for c in range(4):
            k = cl == c
            if k.any():
                print("      class", c, "alone", steep(s.b[k], m[k])[0], "least", round(float(m[k].min()), 2))


def chain(x):
    A = np.round(x @ x.T)
    ends = [i for i in range(len(x)) if (A[i] == -1).sum() == 1] or [0]
    o = [ends[0]]
    while len(o) < len(x):
        o.append(next(j for j in range(len(x)) if A[o[-1], j] == -1 and j not in o))
    return x[o]


def table(s, P, *tags, copies=3):
    """multiplets of the rows P: dimension of every factor (b for the conjugate), TAGS, number of copies counting the three of the turn"""
    X = [chain(x) if n[0] == "A" else x for n, x in s.G]
    lab = [np.round(P @ x.T).astype(int) for x in X]
    top = np.flatnonzero(np.hstack([(l >= 0).all(1)[:, None] for l in lab]).all(1))

    def dim(n, l):
        if not l.any():
            return "1"
        if n[0] == "A":
            k, j = len(l) + 1, np.flatnonzero(l)
            if len(j) == 2:
                return f"{k * k - 1}"
            from math import comb
            j = int(j[0]) + 1
            return f"{comb(k, j)}" + ("b" if 2 * j > k else "")
        if n[0] == "D":
            return "D" + "".join(map(str, l))
        return "?"
    out = C()
    for i in top:
        out["(" + ",".join(dim(n, l[i]) for (n, _), l in zip(s.G, lab, strict=True)) + ")", *[t[i] for t in tags]] += copies
    return out


def content(where, which, coef):
    """multiplets with masses; every reading with three families: neutral scalars, group left when all of them are on with D = 0, what stays without partner"""
    from scipy.optimize import linprog
    V = list(turns(where))
    for i in map(int, which.split(",")):
        s = String(where, V[i])
        for n, x in enumerate(s.G):
            if x[0] == "D3":
                s.G[n] = "A3", x[1]
        cl, m, fi, _ = masses(s, coef)
        print("==", where, i, [n for n, _ in s.G])
        print("  fermions (half)", sorted(table(s, s.f, s.half).items()), "once:", sorted(table(s, s.real, copies=1).items()))
        print("  scalars (class, smooth, with anomalous part)", sorted(table(s, s.b, cl, m.round(1), (m + fi).round(1)).items(), key=lambda x: x[0][3]))
        from build_nolock import KIND
        K = {k: np.round(2 * y).astype(int) for k, y in KIND.items()}
        for key, S in places(s).items():
            tot = [a + b for a, b in zip(*key[2], strict=True)]
            if len(set(tot)) > 1 or tot[0] != 1:
                continue
            lb = np.round(2 * s.b @ S.T).astype(int)
            nu = np.flatnonzero((lb == 0).all(1))
            W = s.b[nu]
            k = len(nu)
            r = linprog(np.r_[np.zeros(k), -np.ones(k)], A_ub=np.hstack([-np.eye(k), np.eye(k)]), b_ub=np.zeros(k), A_eq=np.hstack([W.T, np.zeros((W.shape[1], k))]), b_eq=np.zeros(W.shape[1]), bounds=[(0, None)] * k + [(0, 1)] * k, method="highs")
            on = nu[r.x[k:] > .5]
            left = s.gauge[(np.abs(s.gauge @ s.b[on].T) < 1e-6).all(1)] if len(on) else s.gauge
            rank = np.linalg.matrix_rank(s.b[on], tol=1e-6) if len(on) else 0
            sc = {q: int(((lb == y).all(1)).sum() * 3) for q, y in K.items()} | {q + "b": int(((lb == -y).all(1)).sum() * 3) for q, y in K.items()}
            lf = np.round(2 * s.f @ S.T).astype(int)
            fe = {q: (3 * int((lf == y).all(1).sum()), 3 * int((lf == -y).all(1).sum())) for q, y in K.items()}
            print("  reading", key[:2], "neutral scalars", 3 * k, "on with D = 0", 3 * len(on), "classes", dict(C(cl[on].tolist())), "| left", [n for n, _ in algebra(left)], "U(1) left", 22 - rank - sum(len(x) for _, x in algebra(left)))
            print("     fermions (field, conjugate)", fe, "| scalars", sc)
            if len(on):
                a, o = steep(s.b[on], m[on])
                print("     steepest of the neutral ones with D = 0", a, dict(C(cl[on][o].tolist())))


class Force:
    """force part of the tree energy of all the scalars, three copies of each weight, with every generator: V = sum_Cartan D^2 / 2 + sum_(positive roots) |D_a|^2, D_a = sum conj(x_(p + a)) sign x_p.
    Signs: bilinear rule on the roots of the group, from one chosen weight of every class"""
    def __init__(self, s):
        self.s, W = s, s.b
        B = np.vstack([x for _, x in s.G])
        G, pin = np.round(B @ B.T).astype(int), np.linalg.pinv(B)
        rest = W - W @ pin @ B
        co = W @ pin
        key, base, be = {}, [], np.zeros_like(co)
        for i in range(len(W)):
            k = tuple(np.round(rest[i], 4) + 0.) + tuple(np.round(co[i] % 1, 3) % 1) + (bool(s.turned[i]),)
            j = key.setdefault(k, i)
            be[i] = co[i] - co[j]
            base.append(j)
        self.be = be = np.round(be).astype(int)
        T = np.tril(G, -1) + np.eye(len(G), dtype=int)
        at = {(*np.round(36 * w).astype(int).tolist(), bool(t)): i for i, (w, t) in enumerate(zip(W, s.turned, strict=True))}
        pos = s.gauge[s.gauge @ np.random.default_rng(1).normal(size=W.shape[1]) > 0]
        I, J, A, E = [], [], [], []
        for a, r in enumerate(pos):
            ra = np.round(r @ pin).astype(int)
            for i in np.flatnonzero(np.round(W @ r) == -1):
                j = at[(*np.round(36 * (W[i] + r)).astype(int).tolist(), bool(s.turned[i]))]
                I.append(i)
                J.append(j)
                A.append(a)
                E.append(1 - 2 * int(ra @ T @ be[i] % 2))
        self.I, self.J, self.A, self.E, self.na = np.array(I), np.array(J), np.array(A), np.array(E, float), len(pos)

    def energy(self, x):
        """x: copies x weights, complex; value and derivative by conj(x)"""
        W = self.s.b
        d = (np.abs(x)**2).sum(0) @ W
        t = (x[:, self.J].conj() * x[:, self.I]).sum(0) * self.E
        D = np.bincount(self.A, t.real, self.na) + 1j * np.bincount(self.A, t.imag, self.na)
        g = x * (W @ d)
        up = D[self.A].conj() * self.E                                      # |D|^2: d / d conj(x_J) = conj(D) x_I E ; d / d conj(x_I) = D x_J E
        for c in range(len(x)):
            y, z = up * x[c, self.I], up.conj() * x[c, self.J]
            g[c] += np.bincount(self.J, y.real, len(W)) + 1j * np.bincount(self.J, y.imag, len(W))
            g[c] += np.bincount(self.I, z.real, len(W)) + 1j * np.bincount(self.I, z.imag, len(W))
        return float(d @ d / 2 + (np.abs(D)**2).sum()), g


def true(where, which, coef, starts="6", hard="300,3000,30000", clock="60"):
    """least mean one-loop mass^2 over all directions with every D = 0 (not only the commuting ones), all copies free; F is not used, so the answer is a lower limit"""
    from scipy.optimize import minimize
    V = list(turns(where))
    for i in map(int, which.split(",")):
        t0 = time.time()
        s = String(where, V[i])
        cl, m, fi, _ = masses(s, coef)
        F, rng, n = Force(s), np.random.default_rng(4), len(s.b)
        x = rng.normal(size=(3, n)) + 1j * rng.normal(size=(3, n))         # control: derivative, and invariance of the force part under one finite rotation
        g, h = F.energy(x)[1], 1e-5 * (rng.normal(size=(3, n)) + 1j * rng.normal(size=(3, n)))
        a = F.A == 0
        y, th = x.copy(), .7
        y[:, F.I[a]] = np.cos(th) * x[:, F.I[a]] - np.sin(th) * F.E[a] * x[:, F.J[a]]
        y[:, F.J[a]] = np.cos(th) * x[:, F.J[a]] + np.sin(th) * F.E[a] * x[:, F.I[a]]
        print(where, i, "derivative", round((F.energy(x + h)[0] - F.energy(x - h)[0]) / (4 * (g.conj() * h).sum().real), 6), "| energy before and after a rotation", round(F.energy(x)[0], 4), round(F.energy(y)[0], 4))
        out = []
        for st in range(int(starts)):
            z = rng.normal(size=6 * n) * (rng.random(6 * n) < (1. if st % 2 else .2))
            for k in map(float, hard.split(",")):
                def fun(z, k=k, n=n, F=F, m=m):
                    x = (z[:3 * n] + 1j * z[3 * n:]).reshape(3, n)
                    N = (z * z).sum()
                    v, g = F.energy(x)
                    a = (np.abs(x)**2).sum(0) @ m / N
                    d = 2 * (x * m / N - x * a / N + k * (g / N**2 - 2 * v * x / N**3))
                    return a + k * v / N**2, np.r_[d.real.ravel(), d.imag.ravel()]
                r = minimize(fun, z, jac=True, method="L-BFGS-B", options=dict(maxiter=1500, maxfun=2500, ftol=1e-13, gtol=1e-7))
                z = r.x / np.linalg.norm(r.x)
            x = (z[:3 * n] + 1j * z[3 * n:]).reshape(3, n)
            u = (np.abs(x)**2).sum(0)
            out.append((round(float(u @ m), 2), round(F.energy(x)[0]**.5, 5), {int(c): round(float(u[cl == c].sum()), 2) for c in range(4)}))
            if time.time() - t0 > float(clock):
                break
        print("    Cartan only", steep(s.b, m)[0], "| all D = 0: (mean mass^2, what is left of D, share by class)", sorted(out, key=lambda q: q[0]), round(time.time() - t0), "s", flush=True)


def unbroken(s, F, x):
    """generators outside SU(8) that keep the values x: number, dimension of the centre, and the simple parts (dimension) from the commutators in the representation of all the scalars"""
    n = len(s.b)
    H = np.linalg.pinv(next(x for q, x in s.G if q == "A7"))
    H = H @ next(x for q, x in s.G if q == "A7")
    use = np.flatnonzero(np.abs(s.b @ H).max(1) < 1e-6)                     # scalars without SU(8): the other factors act on them faithfully
    T = [np.diag(c).astype(complex) for c in (s.b - s.b @ H).T if np.abs(c).max() > 1e-9]
    U = np.linalg.svd(np.array([t.diagonal() for t in T]))
    T = [sum(c * t for c, t in zip(u, T, strict=True)) for u, q in zip(U[0].T, U[1], strict=False) if q > 1e-6]
    for a in range(F.na):
        k = F.A == a
        if not np.isin(F.I[k], use).any():
            continue
        E = np.zeros((n, n), complex)
        E[F.J[k], F.I[k]] = F.E[k]
        T += [E + E.T, 1j * (E - E.T)]
    A = np.array([np.r_[(t @ x).real, (t @ x).imag] for t in T])
    u, q, _ = np.linalg.svd(A)
    q = np.r_[q, np.zeros(len(T) - len(q))]
    N = [sum(c * t for c, t in zip(v, T, strict=True) if abs(c) > 1e-9) for v in u.T[q < 1e-2 * max(q.max(), 1)]]
    if not N:
        return 0, 0, []
    if len(N) > 24:
        return len(N), None, None
    rng = np.random.default_rng(3)
    N = [y[np.ix_(use, use)] for y in N]
    M = np.array([y.ravel() for y in N])
    G = (M @ M.conj().T).real
    ad = lambda y: np.linalg.solve(G, np.array([(M.conj() @ (1j * (y @ z - z @ y)).ravel()).real for z in N]).T)
    K = np.array([ad(y) for y in N])
    Ki = np.einsum("aij,bji->ab", K, K)                                     # i [ , ] : Killing form, zero on the centre
    w = np.linalg.eigvals(np.linalg.solve(G, Ki)).real
    centre = int((np.abs(w) < 1e-6 * np.abs(w).max()).sum()) if np.abs(w).max() > 1e-9 else len(N)
    y = ad(sum(c * z for c, z in zip(rng.normal(size=len(N)), N, strict=True)))
    rank = int((np.abs(np.linalg.eigvals(y)) < 1e-6).sum())
    return len(N), centre, {"rank": rank, "Killing values (multiplicity = dimension)": sorted(C(w.round(4).tolist()).items())}


def first(where, which, coef):
    """the steepest direction with D = 0 among all the scalars: fields, charges under our forces, sum of the charges, and what is left"""
    V = list(turns(where))
    for i in map(int, which.split(",")):
        s = String(where, V[i])
        cl, m, fi, _ = masses(s, coef)
        S, lb = reading(s)
        for nm, k in (("all", np.arange(len(m))), ("neutral", np.flatnonzero((lb == 0).all(1))), ("with charge under our forces, least with one such field on", None)):
            if k is None:
                from scipy.optimize import linprog
                c = (lb != 0).any(1)
                r = linprog(m, A_eq=np.vstack([s.b.T, np.ones(len(m))]), b_eq=np.r_[np.zeros(s.b.shape[1]), 1.], A_ub=-c[None].astype(float), b_ub=[-.2], method="highs")
                print("    with a fifth of the sum on fields with our charges:", r.fun)
                continue
            a, on = steep(s.b[k], m[k])
            on = k[on]
            left = s.gauge[(np.abs(s.gauge @ s.b[on].T) < 1e-6).all(1)]
            print(where, i, nm, a, "| (class, mass, 2 x charge under a b w c)", [(int(cl[j]), round(float(m[j]), 1), tuple(lb[j].tolist())) for j in on], "| left", [q for q, _ in algebra(left)], "| anomalous sum", round(float(fi[on].sum()), 2))


def only(where, which, coef):
    """least mean mass^2 with D = 0 when some multiplets are left out: who is needed for the fall?"""
    V = list(turns(where))
    for i in map(int, which.split(",")):
        s = String(where, V[i])
        cl, m, fi, _ = masses(s, coef)
        _S, lb = reading(s)
        weak, col = lb[:, 3] != 0, (lb[:, :2] != 0).any(1)
        X = [x for _, x in s.G]
        mul = ["(" + ",".join("1" if np.abs(x @ p).max() < 1e-6 else "*" for x in X) + f") class {c} mass {round(float(q), 1)}" for p, c, q in zip(s.b, cl, m, strict=True)]
        mw = {x for x, k in zip(mul, weak, strict=True) if k}
        mc = {x for x, k in zip(mul, col, strict=True) if k}
        out = {"without the multiplets that hold a weak doublet": ~np.isin(mul, list(mw)), "without those that hold colour": ~np.isin(mul, list(mc)), "only multiplets with colour but no doublet, and neutral ones": ~np.isin(mul, list(mw))}
        print(where, i, [n for n, _ in s.G], "all", steep(s.b, m)[0], {k: steep(s.b[z], m[z])[0] for k, z in out.items()})
        for x in sorted(mw):
            z = np.array([y != x for y in mul])
            print("      without", x, "weak", "| least", steep(s.b[z], m[z])[0], "| own mass with the anomalous part", sorted({round(float(a), 1) for a in (m + fi)[~z]}))


def reading(s):
    """first chain with three complete families, and the charges of every scalar under it"""
    for key, S in places(s).items():
        tot = [a + b for a, b in zip(*key[2], strict=True)]
        if len(set(tot)) == 1 and abs(tot[0]) == 1:
            return S, np.round(2 * s.b @ S.T).astype(int)


def fall(where, which, coef, wall="43", starts="6", free="neutral", lock="1"):
    """one copy of each class (so no product of three acts): energy m^2 t + D^2 / 2 in units g^2 M_s^2 / 96 pi^2, all generators, a soft stop at t = WALL for each field (43 is phi = 0.3 M_s).
    FREE: neutral (under our forces), or all.  Then the masses of everything else, by kind"""
    from build_nolock import KIND
    from scipy.optimize import minimize
    V = list(turns(where))
    for i in map(int, which.split(",")):
        s = String(where, V[i])
        cl, m, fi, _ = masses(s, coef)
        S, lb = reading(s)
        F, rng, n = Force(s), np.random.default_rng(9), len(s.b)
        H = next(x for q, x in s.G if q == "A7")
        kind = np.array(["neutral" if not l.any() else "other" for l in lb], dtype=object)
        for q, y in KIND.items():
            y = np.round(2 * y).astype(int)
            kind[(lb == y).all(1)], kind[(lb == -y).all(1)] = q, q + "b"
        hid = np.abs(s.b @ H.T).max(1) > 1e-6
        color = np.abs(lb[:, :2]).max(1) > 0
        weak = np.abs(lb[:, 3]) > 0
        ok = np.ones(n, bool) if free == "all" else kind == "neutral"
        if lock == "1":
            ok &= ~hid
        if free == "steepest":
            nu = np.flatnonzero(kind == "neutral")
            ok = np.zeros(n, bool)
            ok[nu[steep(s.b[nu], m[nu])[1]]] = True
        fr, M0, W0 = np.flatnonzero(ok), m + fi, float(wall)

        def value(x, M0=M0, W0=W0, F=F):
            v, g = F.energy(x[None])
            u = np.abs(x)**2
            o = np.maximum(u - W0, 0)
            return v + u @ M0 + (o**2).sum(), g[0] + x * (M0 + 2 * o)
        for st in range(int(starts)):
            def fun(z, n=n, fr=fr, value=value):
                x = np.zeros(n, complex)
                x[fr] = z[:len(fr)] + 1j * z[len(fr):]
                v, g = value(x)
                return v, 2 * np.r_[g[fr].real, g[fr].imag]
            r = minimize(fun, 2 * rng.normal(size=2 * len(fr)), jac=True, method="L-BFGS-B", options=dict(maxiter=6000, maxfun=9000, ftol=1e-14, gtol=1e-6))
            x = np.zeros(n, complex)
            x[fr] = r.x[:len(fr)] + 1j * r.x[len(fr):]
            h, N = 1e-3, np.zeros((2 * n, 2 * n))
            for j in range(n):
                for b, z in enumerate((h, 1j * h)):
                    y, w = x.copy(), x.copy()
                    y[j] += z
                    w[j] -= z
                    d = (value(y)[1] - value(w)[1]) / (2 * h)
                    N[:, j + b * n] = np.r_[d.real, d.imag]
            N = (N + N.T) / 2
            low = {}
            for nm, k in (("colour", color), ("weak only", weak & ~color), ("other charged", ~color & ~weak & (kind != "neutral")), ("eights", hid & (kind == "neutral")), ("neutral", ~hid & (kind == "neutral"))):
                k2 = np.flatnonzero(np.r_[k, k])
                if len(k2):
                    low[nm] = np.linalg.eigvalsh(N[np.ix_(k2, k2)]).round(1)[:4].tolist()
            u = np.abs(x)**2
            print(where, i, "start", st, "V", round(float(r.fun), 1), "steps", r.nit, "| fields on", int((u > .05).sum()), "largest t", round(float(u.max()), 1), "by class", {int(c): round(float(u[cl == c].sum()), 1) for c in range(4)}, "| generators left (number, centre, parts)", unbroken(s, F, x), "| lowest masses^2", low, flush=True)


def ours(s, S, P):
    """highest weights of the rows P under SU(3) x SU(2): (colour labels, weak label, 6 Y, class mod 2 of the locked SU(8)) -> rows"""
    a, b, w, c = S
    e = s.M.z                                                               # phase of the lock
    col = (2 * a + b) / 3, (a + 2 * b) / 3
    y = w - (w @ a) * col[0] - (w @ b) * col[1] - (w @ c) * c / 2           # hypercharge direction
    lab = np.round(P @ np.array([a, b, c]).T).astype(int)
    out = collections.defaultdict(list)
    for i in np.flatnonzero((lab >= 0).all(1)):
        out[tuple(lab[i].tolist()), round(float(P[i] @ y * 6), 3), int(round(2 * float(P[i] @ e))) % 2].append(int(i))
    return out, y


def forces(where, which, coef):
    """what our forces see, one loop with every pair of free mass between 1 TeV and M_s; top coupling of first order; lightness of the coloured scalars"""
    from scipy.optimize import linprog
    V = list(turns(where))
    for i in map(int, which.split(",")):
        s = String(where, V[i])
        cl, m, fi, _ = masses(s, coef)
        S, _lb = reading(s)
        o, y = ours(s, S, s.f)
        r, _ = ours(s, S, s.real)
        print(where, i, "norm of the hypercharge direction (5/6 is k_Y = 5/3)", round(float(y @ y), 4))
        n = C({k: 3 * len(v) for k, v in o.items()})
        n.update({k: len(v) for k, v in r.items()})
        print("    fermions (colour, weak, 6Y, lock):", {k: v for k, v in sorted(n.items()) if any(k[0]) or k[1]})
        pairs = {}
        for (l, q, h), v in n.items():
            c = (-q + 0., (l[1], l[0], l[2]))
            k2 = (c[1], c[0], h)
            if (any(l) or q) and (k2 not in pairs):
                pairs[l, q, h] = min(v, n.get(k2, 0)) if k2 != (l, q, h) else v / 2
        d3, T3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8}, {(0, 0): 0, (1, 0): .5, (0, 1): .5, (1, 1): 3}
        sp = [(k, v) for k, v in pairs.items() if v]
        print("    pairs", sp)
        b = np.array([[4 / 3 * (q / 6)**2 * d3[l[:2]] * (l[2] + 1) * .6, 4 / 3 * d3[l[:2]] * l[2] * (l[2] + 1) * (l[2] + 2) / 12, 4 / 3 * T3[l[:2]] * (l[2] + 1)] for (l, q, h), v in sp]).T
        aem, sw, a3, ln = 127.95, .2312, .118, np.log(5.27e17 * .6 / 91.19)
        low = np.array([.6 * aem * (1 - sw), aem * sw, 1 / a3])
        up = low - np.array([41 / 10, -19 / 6, -7]) * ln / (2 * np.pi)
        L = np.log(5.27e17 * .6 / 1e3) / (2 * np.pi)
        k = len(sp)                                                         # unknowns: logs, 1 / alpha at M_s, miss
        A = np.vstack([np.c_[-b, -np.ones(3), -np.ones(3)], np.c_[b, np.ones(3), -np.ones(3)]])
        R = linprog(np.r_[np.zeros(k + 1), 1.], A_ub=A, b_ub=np.r_[-up, up], bounds=[(0, v * L) for _, v in sp] + [(4, None), (0, None)], method="highs")
        print("    1 / alpha (1, 2, 3) at 3e17 GeV without the pairs", up.round(1), "| miss with free masses", round(R.fun, 3), "| common 1 / alpha", round(R.x[k], 1), "| logs used / possible", [(q[0], round(z / (v * L), 2)) for (q, v), z in zip(sp, R.x, strict=False)])
        # first order: two left-handed fermions and the conjugate of a scalar (turn 2 + 2 + 2), or one of them unturned
        at = collections.defaultdict(list)
        for j, x in enumerate(s.b):
            at[tuple(np.round(36 * x).astype(int).tolist())].append(j)
        nT1 = len(s.M.short(s.v + s.M.z))
        turn = np.r_[np.ones(int((s.half == 0).sum()), int), np.zeros(int((s.half == 1).sum()) - nT1, int), 2 * np.ones(nT1, int)]
        for nm, (ka, kb) in {"top: Q u": ("Q", "u"), "Q d": ("Q", "d"), "L e": ("L", "e")}.items():
            q6 = {"Q": ((1, 0, 1), (0, 1, 1)), "u": ((0, 1, 0), (1, 0, 0)), "d": ((0, 1, 0), (1, 0, 0)), "L": ((0, 0, 1),) * 2, "e": ((0, 0, 0),) * 2}
            val = {"Q": 1, "u": 4, "d": 2, "L": 3, "e": 6}
            pick = lambda z, q6=q6, val=val, o=o: [j for l in set(q6[z]) for (a, b_, h), v in o.items() if a == l and abs(abs(b_) - val[z]) < .01 for j in v]
            lab = np.round(s.f @ np.array([S[0], S[1], S[3]]).T).astype(int)
            hit = C()
            for j in pick(ka):
                for j2 in pick_all(s, S, y, kb, lab, val):
                    x = s.f[j] + s.f[j2]
                    for sg, tb in ((1, 2), (-1, 1)):                        # field conj(b): weight -b, turn 2; field b: weight b, turn 1
                        for jb in at.get(tuple(np.round(36 * sg * x).astype(int).tolist()), ()):
                            t = (turn[j] + turn[j2] + (tb if s.turned[jb] else 0)) % 3
                            if t == 0:
                                hit[int(cl[jb]), round(float(m[jb]), 1), round(float(m[jb] + fi[jb]), 1), "conj" if sg == 1 else "field"] += 1
            print("    products of first order", nm, dict(hit))


def pick_all(s, S, y, kind, lab, val):
    """all the weights of a kind of fermion, either hand"""
    q = np.abs(np.abs(s.f @ y * 6) - val[kind]) < .01
    col, weak = np.abs(lab[:, :2]).max(1) > 0, np.abs(lab[:, 2]) > 0
    return np.flatnonzero(q & ((col & ~weak) if kind in "ud" else (weak & ~col) if kind == "L" else (~col & ~weak))).tolist()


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
