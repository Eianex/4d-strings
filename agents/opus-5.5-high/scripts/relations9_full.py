# ruff: noqa: E501, E741
r"""Pointed vacua with every product written out (task relations-9): one integer programme, no coefficient.

Unknown: S (fields on in the limit where every neutral product vanishes), y with y.c_i >= 1 on S, |v|^2 >= 0 with D = 0.
Masses: every heavy pair class by class, by a product of the fields of S of at most DEG vevs.   F: for every singlet of class t the products of S are none or at least two (one alone cannot vanish).
Products beyond DEG are asked afterwards by integer programmes: a missing mass there is added as a column, a lonely F product as a row.
"""

import itertools
from collections import Counter

import numpy as np
from relations9_lib import Case
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csr_matrix


class Products:
    """All products of at most DEG vevs of a case with a given charge."""

    def __init__(self, C, deg):
        self.C, self.n, self.deg = C, len(C), deg
        self.key = np.random.default_rng(1).integers(-(2**40), 2**40, C.shape[1])
        h, self.lev, self.srt = C @ self.key, [np.zeros((1, 0), np.int8)], []
        self.h = [np.zeros(1, np.int64)]
        for k in range(1, (deg + 1) // 2 + 1):
            a = self.lev[-1]
            last = a[:, -1] if k > 1 else np.zeros(1, int)
            rep = self.n - last
            i = np.repeat(np.arange(len(a)), rep)
            j = np.concatenate([np.arange(z, self.n) for z in last])
            self.lev.append(np.c_[a[i], j].astype(np.int8))
            self.h.append(self.h[-1][i] + h[j])
        for v in self.h:
            o = np.argsort(v, kind="stable")
            self.srt.append((v[o], o))

    def __call__(self, target, least=1):
        """Exponents (rows) of the products with charge TARGET and degree LEAST..DEG."""
        t, out = int(np.asarray(target) @ self.key), []
        for d in range(least, self.deg + 1):
            a, b = d - d // 2, d // 2
            v, o = self.srt[b]
            w = t - self.h[a]
            lo, hi = np.searchsorted(v, w, "left"), np.searchsorted(v, w, "right")
            for i in np.flatnonzero(hi > lo):
                for z in o[lo[i] : hi[i]]:
                    x, y = self.lev[a][i], self.lev[b][z]
                    if not b or x[-1] <= y[0]:
                        out.append(np.bincount(np.r_[x, y], minlength=self.n))
        out = np.array(out, dtype=int).reshape(-1, self.n)
        assert (out @ self.C == np.asarray(target)).all()
        return out


def minimal(m):
    """Products that are not multiples of another one."""
    m = m[np.argsort(m.sum(1), kind="stable")]
    m, out = m.astype(np.int8), []
    while len(m):                                                               # the first one left is minimal: its multiples go
        x = m[0]
        out.append(x)
        m = m[~(m >= x).all(1)]
    return np.array(out, dtype=int).reshape(-1, m.shape[1])


def another(C, h, a):
    """Is there a product of charge H other than the exponents A?  One of its exponents differs: below or above."""
    n = len(C)
    lp = [linprog(d, A_eq=C.T.astype(float), b_eq=h, bounds=[(0, None)] * n, method="highs") for d in np.r_[np.eye(n), -np.eye(n)]]
    span = [(z.fun, -w.fun if w.status == 0 else np.inf) for z, w in zip(lp[:n], lp[n:], strict=True)]
    if all(b - a < 1e-7 for a, b in span):
        return False
    for k in range(n):
        if span[k][1] - span[k][0] < 1e-7:
            continue
        for lo, hi in (((0, a[k] - 1),) if a[k] else ()) + ((a[k] + 1, 200),):
            L, U = np.zeros(n), np.full(n, 200)
            L[k], U[k] = lo, hi
            z = milp(np.ones(n), constraints=LinearConstraint(C.T.astype(float), h, h), integrality=np.ones(n), bounds=Bounds(L, U), options={"time_limit": 5})
            if z.x is not None:
                return True
    return False


def supports(m):
    s = {tuple(np.flatnonzero(x)) for x in m}
    return [z for z in sorted(s, key=len) if not any(set(w) < set(z) for w in s)] if len(s) < 400 else sorted(s, key=len)


def q0(f):
    return f[0]


class Full:
    def __init__(self, case: Case, deg=7):
        self.q, self.deg = case, deg
        self.p = Products(case.C, deg)
        f, memo = case.f, {}

        def get(t, least):
            k = (*t.tolist(), least)
            if k not in memo:
                memo[k] = minimal(self.p(t, least))
            return memo[k]
        self.mass = {(b, i, j): supports(get(-f[i] - f[j], 1)) for b, (_, _, R, S, _) in enumerate(case.blocks) for i in R for j in S}
        self.loops = supports(get(0 * q0(f), 2))                                # neutral products: S holds none
        self.F, seen, self.many = {}, {}, Counter()
        for X in case.tee:                                                      # equal charges: the same condition
            k = tuple(f[X])
            self.many[seen.get(k, X)] += 1
            if k not in seen:
                seen[k] = X
                self.F[X] = get(-f[X], 2)

    def deeper(self, X, deg):
        """Longer list of products for one F, up to DEG."""
        if deg > self.p.deg:
            self.p = Products(self.q.C, deg)
        self.F[X] = minimal(self.p(-self.q.f[X], 2))

    def lonely(self, S):
        """[(class t singlet, its only product, degree)]: F equations that S cannot solve, any degree."""
        q, out = self.q, []
        S = list(S)
        for X in self.F:
            h = -q.f[X]
            a = q.product(h, S)
            if a is None:
                continue
            if a.sum() < 2:                                                     # one field alone is no product of W: look for the next
                continue
            if not another(q.C[S], h, a):
                e = np.zeros(len(q.zero), int)
                e[S] = a
                out.append((X, e, int(a.sum())))
        return out

    def search(self, kinds=None, seconds=30, rounds=40, log=None, top=11, count=0):
        """Loop of solve() and lonely().  (status, S, y, rounds)"""
        bans = []
        for k in range(rounds):
            st, S, y, v = self.solve(kinds, True, seconds, ban=bans, count=count)
            if S is None:
                return st, None, None, k
            bad = self.lonely(S)
            felt = [X for X in self.F if self.q.product(-self.q.f[X], S) is not None]
            room = len(S) - np.linalg.matrix_rank(self.q.C[S])
            if log:
                print("   round", k, "S", len(S), "lonely", [(X, d) for X, _, d in bad], "felt", sum(self.many[X] for X in felt), "room", room, flush=True)
            if not bad and sum(self.many[X] for X in felt) <= room:
                return "found", S, y, k
            for X in felt:                                                      # products longer than the list
                if not any(set(np.flatnonzero(m)) <= set(S) for m in self.F[X]):
                    e = self.q.product(-self.q.f[X], S)
                    if e.sum() <= top:
                        self.deeper(X, int(e.sum()))
                    elif not bad:
                        return "undecided", S, y, k
            for X, e, d in bad:
                if d <= top:
                    self.deeper(X, d)
                off = [i for i in range(len(self.q.zero)) if i not in S]
                bans.append((np.flatnonzero(e).tolist(), off))
        return "undecided", None, None, rounds

    def solve(self, kinds=None, fs=True, seconds=120, cuts=(), ban=(), cap=400, count=None):
        q, (n, r) = self.q, self.q.C.shape
        rows, lo, hi, L, U, I, cost = [], [], [], [], [], [], []  # noqa: E741

        def var(a, b, i, c=0.0):
            L.append(a)
            U.append(b)
            I.append(i)
            cost.append(c)
            return len(L) - 1

        def add(d, a, b):
            rows.append(d)
            lo.append(a)
            hi.append(b)
        y = [var(-40, 40, 0) for _ in range(r)]
        s = [var(0, 1, 1, 1e-3) for _ in range(n)]
        x = [var(0, 300, 0) for _ in range(n)]
        for k in range(n):
            add({y[i]: float(q.C[k, i]) for i in range(r) if q.C[k, i]} | {s[k]: -150.0}, -149, np.inf)
            add({x[k]: 1.0, s[k]: -300.0}, -np.inf, 0)
            add({x[k]: 1.0, s[k]: -1e-2}, 0, np.inf)                             # every field of S is really on
        for i in range(r):
            add({x[k]: float(q.C[k, i]) for k in range(n) if q.C[k, i]}, -q.T[i] / 12, -q.T[i] / 12)
        for m in self.loops:
            add({s[v]: 1.0 for v in m}, -np.inf, len(m) - 1)
        for b, (k, _w, R, S, need) in enumerate(q.blocks):
            if kinds is not None and k not in kinds:
                continue
            a = {}
            for i in R:
                for j in S:
                    sup = self.mass[b, i, j]
                    if not sup:
                        continue
                    if (0,) * 0 in sup:
                        a[i, j] = var(0, 1, 1)
                        continue
                    a[i, j] = var(0, 1, 1)
                    zs = []
                    for m in sup[:cap]:
                        z = var(0, 1, 0)
                        zs.append(z)
                        for v in m:
                            add({z: 1.0, s[v]: -1.0}, -np.inf, 0)
                    add({a[i, j]: 1.0} | dict.fromkeys(zs, -1.0), -np.inf, 0)
            for i in R:
                add({a[i, j]: 1.0 for j in S if (i, j) in a}, -np.inf, 1)
            for j in S:
                add({a[i, j]: 1.0 for i in R if (i, j) in a}, -np.inf, 1)
            add(dict.fromkeys(a.values(), 1.0), need, np.inf)
        act = {}
        if fs:
            for X, ms in self.F.items():
                act[X] = var(0, 1, 1)
                w = [var(-60, 60, 0) for _ in range(r)]                          # any degree: X feels nothing if a charge w has w.c >= 0 on S and w.(-c_X) < 0
                for k in range(n):
                    add({w[i]: float(q.C[k, i]) for i in range(r) if q.C[k, i]} | {s[k]: -150.0}, -150, np.inf)
                add({w[i]: float(q.f[X][i]) for i in range(r) if q.f[X][i]} | {act[X]: 150.0}, 1, np.inf)
                if not len(ms):
                    continue
                ms = ms[:cap]
                sup = [tuple(np.flatnonzero(m)) for m in ms]
                z = [var(0, 1, 0) for _ in sup]
                for a, m in enumerate(sup):
                    for v in m:
                        add({z[a]: 1.0, s[v]: -1.0}, -np.inf, 0)
                for m in supports(ms):
                    add({act[X]: 1.0} | {s[v]: -1.0 for v in m}, 1 - len(m), np.inf)
                for m in {*sup}:                                                # S holds the fields of m: at least two products
                    add(dict.fromkeys(z, 1.0) | {s[v]: -2.0 for v in m}, 2 - 2 * len(m), np.inf)
        if fs and count is not None:                                            # equations that S feels, each field of class t one, against neutral combinations of S: |S| - rank + COUNT
            add({s[k]: 1.0 for k in range(n)} | {v: -float(self.many[X]) for X, v in act.items()}, r - count, np.inf)
        for c in cuts:
            add({s[k]: 1.0 for k in c}, 1, np.inf)
        for c in ban:                                                           # (product, others): alone is forbidden
            m, o = c
            add({s[k]: -1.0 for k in m} | {s[k]: 1.0 for k in o}, 1 - len(m), np.inf)
        R_, C_, V_ = zip(*((a, k, v) for a, d in enumerate(rows) for k, v in d.items()), strict=True)
        A = csr_matrix((V_, (R_, C_)), shape=(len(rows), len(L)))
        z = milp(np.array(cost), constraints=LinearConstraint(A, lo, hi), integrality=np.array(I), bounds=Bounds(L, U), options={"time_limit": seconds, "mip_rel_gap": 0.99})
        self.size = A.shape
        if z.x is None:
            return ("none" if z.status == 2 else "undecided"), None, None, None
        return "found", [k for k in range(n) if z.x[s[k]] > 0.5], z.x[:r], z.x[r + n : r + 2 * n]


__all__ = ["Full", "Products", "itertools", "minimal", "supports"]
