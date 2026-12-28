# ruff: noqa: E501, E741
r"""Pointed vacua with every product written out (task relations-9): one integer programme, no coefficient.

Unknown: S (fields on in the limit where every neutral product vanishes), y with y.c_i >= 1 on S, |v|^2 >= 0 with D = 0.
Masses: every heavy pair class by class, by a product of the fields of S of at most DEG vevs.   F: for every singlet of class t the products of S are none or at least two (one alone cannot vanish).
Products beyond DEG are asked afterwards by integer programmes: a missing mass there is added as a column, a lonely F product as a row.
"""

import itertools
import time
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


def wall(C, S, h):
    """Few fields of which at least one must join S for h to enter its cone, or None if h is inside: a charge w (w.h = -1, w.c >= 0 on S) with the least total of its negative values."""
    n, r = C.shape
    h = h / max(1, np.abs(h).max())
    o = [k for k in range(n) if k not in set(S)]
    A = np.zeros((n, r + len(o)))
    A[:, :r] = -C[[*S, *o]]
    A[len(S) :, r:] = -np.eye(len(o))
    z = linprog(np.r_[np.zeros(r), np.ones(len(o))], A_ub=A, b_ub=np.zeros(n), A_eq=np.r_[h, np.zeros(len(o))][None], b_eq=[-1], bounds=[(None, None)] * r + [(0, None)] * len(o), method="highs")
    return None if z.status else [k for k in range(n) if z.x[:r] @ C[k] < -1e-7]


def supports(m):
    s = {tuple(np.flatnonzero(x)) for x in m}
    return [z for z in sorted(s, key=len) if not any(set(w) < set(z) for w in s)] if len(s) < 400 else sorted(s, key=len)


def q0(f):
    return f[0]


class Full:
    @staticmethod
    def products(q, S, deg):
        return Products(q.C[list(S)], deg)

    def __init__(self, case: Case, deg=7, only=None):
        self.q, self.deg = case, deg
        self.p = Products(case.C, deg)
        f, memo = case.f, {}

        def get(t, least):
            k = (*t.tolist(), least)
            if k not in memo:
                memo[k] = minimal(self.p(t, least))
            return memo[k]
        self.mass = {(b, i, j): supports(get(-f[i] - f[j], 1)) for b, (_, _, R, S, _) in enumerate(case.blocks) for i in R for j in S}
        if only:
            return
        self.loops = supports(get(0 * q0(f), 2))                                # neutral products: S holds none
        self.F, seen, self.many = {}, {}, Counter()
        for X in case.tee:                                                      # equal charges: the same condition
            k = tuple(f[X])
            self.many[seen.get(k, X)] += 1
            if k not in seen:
                seen[k] = X
                self.F[X] = get(-f[X], 2)

    def solve(self, kinds=None, fs=True, seconds=120, cuts=(), cap=400, count=None, far=False, soft=False):
        q, (n, r) = self.q, self.q.C.shape
        longer = {}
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
                    if not sup and not far:
                        continue
                    if (0,) * 0 in sup:
                        a[i, j] = var(0, 1, 1)
                        continue
                    a[i, j] = var(0, 1, 1)
                    zs = []
                    if far:                                                     # a product longer than the list, until a cut forbids it
                        zs.append(var(0, 1, 1, 1e-2))
                        longer[b, i, j] = zs[0]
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
            if soft:                                                            # masses are counted, not asked
                miss = var(0, need, 0, 1.0)
                add(dict.fromkeys(a.values(), 1.0) | {miss: 1.0}, need, np.inf)
            else:
                add(dict.fromkeys(a.values(), 1.0), need, np.inf)
        act, extra = {}, {}
        if fs:
            for X, ms in self.F.items():
                act[X] = var(0, 1, 0)
                if not len(ms):
                    continue
                ms = ms[:cap]
                sup = [tuple(np.flatnonzero(m)) for m in ms]
                z = [var(0, 1, 0) for _ in sup]
                z.append(more := var(0, 1, 1, 1e-2))                             # another product beyond the list
                extra[X] = more
                for a, m in enumerate(sup):
                    for v in m:
                        add({z[a]: 1.0, s[v]: -1.0}, -np.inf, 0)
                for m in supports(ms):
                    add({act[X]: 1.0} | {s[v]: -1.0 for v in m}, 1 - len(m), np.inf)
                for m in {*sup}:                                                # S holds the fields of m: at least two products
                    add(dict.fromkeys(z, 1.0) | {s[v]: -2.0 for v in m}, 2 - 2 * len(m), np.inf)
        if fs and count is not None:                                            # equations that S feels, each field of class t one, against neutral combinations of S: |S| - rank + COUNT
            add({s[k]: 1.0 for k in range(n)} | {v: -float(self.many[X]) for X, v in act.items()}, r - count, np.inf)
        names = {"s": dict(enumerate(s)), "far": longer, "act": act, "more": extra}
        for c in cuts:                                                          # clause: [(sign, kind, index)]
            neg = sum(z < 0 for z, *_ in c)
            d = Counter()
            for z, k, i in c:
                if i in names[k]:
                    d[names[k][i]] += float(z)
                else:                                                           # the variable is not in this programme: it counts as zero
                    neg -= 0
            add(dict(d), 1 - neg, np.inf)
        R_, C_, V_ = zip(*((a, k, v) for a, d in enumerate(rows) for k, v in d.items()), strict=True)
        A = csr_matrix((V_, (R_, C_)), shape=(len(rows), len(L)))
        z = milp(np.array(cost), constraints=LinearConstraint(A, lo, hi), integrality=np.array(I), bounds=Bounds(L, U), options={"time_limit": seconds, "mip_rel_gap": 0.0 if soft else 0.99})
        self.size, self.bound = A.shape, z.mip_dual_bound
        if z.x is None:
            return ("none" if z.status == 2 else "undecided"), None, None
        return "found", [k for k in range(n) if z.x[s[k]] > 0.5], {k: {i for i, v in d.items() if z.x[v] > 0.5} for k, d in names.items()}

    def broken(self, S, on):
        """Clauses (valid for every S, any degree) that this solution breaks."""
        q, C, n, out = self.q, self.q.C, len(self.q.C), []
        off = [k for k in range(n) if k not in S]
        for b, i, j in on["far"]:
            h = -q.f[i] - q.f[j]
            w = wall(C, S, h)
            if w is None and q.product(h, S) is not None:
                continue
            out.append([(-1, "far", (b, i, j)), *((1, "s", k) for k in (off if w is None else w))])
        for X, ms in self.F.items():
            h = -q.f[X]
            ins = ms[~(ms[:, off] > 0).any(1)] if len(ms) else ms
            if len(ins) > 1 or not len(ins) and wall(C, S, h) is not None:
                continue
            a = ins[0][S] if len(ins) else q.product(h, S)
            if a is None or a.sum() < 2:
                continue
            m = [(-1, "s", k) for k, v in zip(S, a, strict=True) if v]
            if not len(ins) and X not in on["act"]:
                out.append([(1, "act", X), *m])
            if not another(C[S], h, a):
                out.append([*m, *((1, "s", k) for k in off)])
            elif len(ins) == 1:
                continue
        return out

    def search(self, kinds=None, fs=True, seconds=60, rounds=60, log=False, **kw):
        """Loop of solve() and broken().  (status, S, rounds)"""
        cuts, t0 = [], time.time()
        for k in range(rounds):
            left = seconds - (time.time() - t0)
            if left < 1:
                break
            st, S, on = self.solve(kinds, fs, left, cuts, **kw)
            if S is None:
                return st, None, k
            c = self.broken(S, on) if fs else [z for z in self.broken(S, on) if z[0][1] == "far"]
            if log:
                print("   round", k, "S", len(S), "cuts", len(c), round(time.time() - t0, 1), flush=True)
            if kw.get("soft") and log:
                print("      bound", self.bound, flush=True)
            if not c:
                return "found", S, k
            cuts += c
        return "undecided", None, k


__all__ = ["Full", "Products", "itertools", "minimal", "supports"]
