# ruff: noqa: E501
r"""Can sizes of the vevs give the masses that the forces ask for and still satisfy D = 0 and F = 0?  (task relations-4, parts 2a and 3)

Mixed-integer programme for one content and one character; no coefficient drawn: a product of k vevs has the size 2.5^(k-1) |v1| .. |vk| in a mass, 2.5^(k-2) in F.  u = -log |v|.
D    every charge, with the anomalous term; |v|^2 in one of four intervals (below 0.03; to 0.08; to 0.2; to ROOF) tied to u, so the condition is only loosened
F    in every equation of class t the largest product has a partner of at least 1/DELTA of its size (products to TOP vevs), unless all of them are below 1e-7
T    logarithm of the determinant of each mass matrix (relevant rank).  Q, u, d, e: T <= least matching (its linear dual); L, W, 8: T >= one matching.  The side left out would only raise the error.
     products of a mass: all to KM vevs, and the true largest ones at each solution are added until the least error stops rising
Objective: least largest error of the three forces, 1/alpha >= 4, superpartners and the pair from K at 1 to 10 TeV.  The least error is a lower bound up to those sizes of the coefficients: nonabelian D left out.
Run: python FILE DEFS CACHE HIDDEN SCRATCH KEY PATTERN CHARACTER OUT.jsonl TOP KM ROOF DELTA SECONDS ['noF'] [YUK]     YUK: least size of the second up quark (0: no condition); CHARACTER: position by free - F
"""

import json
import sys
import time
from collections import Counter
from math import log, pi, sqrt

import generic_count_rank as gr
import numpy as np
import scipy.sparse as sp
from relations3_forces import INV, LEVEL, MZ, SM, SUSY
from relations3_hidden import load
from relations3_sets import FI
from relations4_forces import B
from relations4_minors import BIG, Degrees, rank
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp

G = log(2.5)
CUT = [0.03, 0.08, 0.2]
PAIR = {"Q": ("Q", "Qb"), "u": ("u", "ub"), "d": ("d", "db"), "e": ("e", "eb"), "L": ("L", "H"), "W": ("T0,0,2,0", "T0,0,2,0"), "8": ("T1,1,0,0", "T1,1,0,0")}
HEAVY = ("L", "W", "8")
LAST = 9.2                                                                  # -log of the least vev that counts (1e-4); a field that is off has u = OFF
OFF = 14.0


class Program:
    def __init__(self, ct, lab, zero, X, light, top, km, roof, delta, use_f=True):
        self.ct, self.m, self.on, self.light, self.roof, self.delta = ct, ct.m, zero, light, roof, log(delta)
        t = gr.Terms(lab, 0, [ct.m.c.name[j] for j in zero])
        assert t.on == zero
        self.n, neu = len(zero), [int(j) for j in ct.neu]
        self.pos = [neu.index(j) for j in zero]
        g = Degrees(self.m, zero)
        st = {}
        for j, y in enumerate(self.m.type):
            st.setdefault(y, []).append(j)
        self.mass, self.rank, self.pool = {}, {}, {}
        for k, (a, b) in PAIR.items():
            if a in st and b in st:
                c = np.array([[g(i, j) for j in st[b]] for i in st[a]])
                self.rank[k] = rank(c)
                if self.rank[k]:
                    self.mass[k] = [[self.key(i, j) if c[p, q] < BIG else None for q, j in enumerate(st[b])] for p, i in enumerate(st[a])]
                    for p, i in enumerate(st[a]):
                        for q, j in enumerate(st[b]):
                            if c[p, q] < BIG and self.key(i, j) not in self.pool:
                                s = self.pool[self.key(i, j)] = {}
                                for d in range(1, km + 1):
                                    for w in t.rows(sorted([i, j]), d):
                                        s[self.vec(w)] = 1
                                if not s:                                  # the least degree is above KM
                                    s[self.best(g, i, j)[1]] = 1
        self.F = {}
        if use_f:
            for j in X:
                s = {self.vec(w): 1 for d in range(1, top + 1) for w in t.rows([j], d)}
                if s:
                    self.F[j] = [np.array(e) for e in s]

    def key(self, i, j):
        return tuple((self.m.x[i] + self.m.x[j]).tolist()), tuple((self.m.c.r[i] + self.m.c.r[j]).tolist())

    def vec(self, w):
        return tuple(np.bincount(np.asarray(w, int), minlength=self.n).tolist())

    def solve(self, seconds, extra=None):
        n, rows, lo, hi, ints = self.n, [], [], [], []

        def var(a, b, i=0):
            lo.append(a)
            hi.append(b)
            ints.append(i)
            return len(lo) - 1
        u = [var(-log(self.roof), OFF) for _ in range(n)]
        p = [var(0, self.roof**2) for _ in range(n)]
        edge = [0.0, *CUT, self.roof]
        for i in range(n):
            z = [var(0, 1, 1) for _ in range(4)]
            rows.append(([(v, 1) for v in z], 1, 1))
            rows.append(([(p[i], 1), *((z[k], -(edge[k + 1] ** 2)) for k in range(4))], -np.inf, 0))
            rows.append(([(p[i], 1), *((z[k], -(edge[k] ** 2)) for k in range(4))], 0, np.inf))
            top = [OFF, *(-log(c) for c in CUT)]                             # largest u of every interval
            rows.append(([(u[i], 1), *((z[k], -top[k]) for k in range(4))], -np.inf, 0))
            rows.append(([(u[i], 1), *((z[k], log(edge[k + 1])) for k in range(4))], 0, np.inf))
        for a, b in zip(self.ct.dq[self.pos].T, self.ct.dt * FI, strict=True):
            if np.abs(a).max() > 1e-12:
                rows.append(([(p[i], a[i]) for i in np.flatnonzero(np.abs(a) > 1e-12)], b, b))
        size = lambda e, k: ([(u[i], e[i]) for i in np.flatnonzero(e)], G * (e.sum() - k))  # noqa: E731    cost = sum u - G (degree - k)
        M = 120.0
        for ms in self.F.values():
            t, off = var(-5, 40), var(0, 1, 1)
            s = [var(0, 1, 1) for _ in ms]
            rows.append(([(v, 1) for v in s] + [(off, 2)], 2, np.inf))
            rows.append(([(t, 1), (off, -21.0)], -5, np.inf))                # all below 1e-7 when off = 1
            for v, e in zip(s, ms, strict=True):
                c, g = size(e, 2)
                rows.append(([(t, 1), *((a, -b) for a, b in c)], -np.inf, -g))
                rows.append(([*c, (t, -1), (v, M)], -np.inf, self.delta + M + g))
        T = {}
        for k, mat in self.mass.items():
            T[k], r = var(0, 300), self.rank[k]
            keys = {q for row in mat for q in row if q}
            if k in HEAVY:
                terms, y = [], {}
                for a, row in enumerate(mat):
                    for b, q in enumerate(row):
                        if q and k not in ("L",) and a > b:
                            continue
                        if q:
                            y[a, b] = var(0, 1, 1)
                            c = var(0, 60)
                            terms.append((c, 1))
                            pick = [var(0, 1, 1) for _ in self.pool[q]]
                            rows.append(([(v, 1) for v in pick] + [(y[a, b], -1)], 0, 0))
                            for v, e in zip(pick, self.pool[q], strict=True):
                                e = np.array(e)
                                s, g = size(e, 1)
                                rows.append(([(c, 1), *((i, -w) for i, w in s), (v, -M)], -M - g, np.inf))
                if k == "L":
                    rows.append(([(v, 1) for v in y.values()], r, r))
                    for a in range(len(mat)):
                        rows.append(([(v, 1) for (i, _), v in y.items() if i == a] + [(T[k], 0)], -np.inf, 1))
                    for b in range(len(mat[0])):
                        rows.append(([(v, 1) for (_, j), v in y.items() if j == b] + [(T[k], 0)], -np.inf, 1))
                else:                                                       # symmetric matrix: a pair (a, b) off the diagonal gives two masses
                    rows.append(([(v, 1 if a == b else 2) for (a, b), v in y.items()], r, r))
                    for f in range(len(mat)):
                        rows.append(([(v, 1) for (a, b), v in y.items() if f in (a, b)] + [(T[k], 0)], -np.inf, 1))
                    terms = [(c, 1 if a == b else 2) for (c, _), (a, b) in zip(terms, y, strict=True)]
                rows.append(([(T[k], 1), *((c, -w) for c, w in terms)], 0, np.inf))
            else:
                lam = var(-300, 300)
                A, C = [var(-300, 0) for _ in mat], [var(-300, 0) for _ in mat[0]]
                ent = {q: var(-300, 300) for q in keys}
                for q, v in ent.items():
                    for e in self.pool[q]:
                        s, g = size(np.array(e), 1)
                        rows.append(([(v, 1), *((i, -w) for i, w in s)], -np.inf, -g))
                for a, row in enumerate(mat):
                    for b, q in enumerate(row):
                        if q:
                            rows.append(([(lam, 1), (A[a], 1), (C[b], 1), (ent[q], -1)], -np.inf, 0))
                rows.append(([(T[k], 1), (lam, -r), *((v, -1) for v in A + C)], -np.inf, 0))
        x, lm, miss = var(4, 9), var(log(1e3), log(1e4)), var(0, 99)
        c0, c1 = log(5.27e17 * sqrt(4 * pi / 5)) + 0.5, -0.1                  # log string scale = c0 + c1 x near x = 5
        lt = SUSY / 2 / pi + sum((v * B[k] for k, v in self.light.items()), np.zeros(3))
        for q in range(3):
            const = INV[q] + SM[q] * log(MZ) / 2 / pi - (SM[q] / 2 / pi + lt[q]) * c0
            co = [(x, -(SM[q] / 2 / pi + lt[q]) * c1 - LEVEL[q]), (lm, lt[q]), *((T[k], -B[k][q]) for k in T)]
            rows.append(([*co, (miss, -1)], -np.inf, -const))
            rows.append(([*co, (miss, 1)], -const, np.inf))
        self.T, self.at = T, (x, lm, miss)
        R, C, V = zip(*((i, v, a) for i, (it, _, _) in enumerate(rows) for v, a in it if a), strict=True)
        A = sp.csr_matrix((V, (R, C)), shape=(len(rows), len(lo)))
        obj = np.zeros(len(lo))
        obj[miss] = 1
        s = milp(obj, constraints=LinearConstraint(A, [a for _, a, _ in rows], [b for *_, b in rows]), integrality=ints, bounds=Bounds(lo, hi), options={"time_limit": seconds, "mip_rel_gap": 0.02})
        return s, (None if s.x is None else s.x[u]), len(rows), len(lo), sum(ints)

    def true(self, u):
        """Masses with the largest products at this point (new ones go to the pool)."""
        g, new, out = Degrees(self.m, self.on, -np.asarray(u) + G), 0, {}
        full = {}
        st = {}
        for j, y in enumerate(self.m.type):
            st.setdefault(y, []).append(j)
        for k, mat in self.mass.items():
            a, b = (st[t] for t in PAIR[k])
            c = np.full((len(a), len(b)), BIG)
            for p, i in enumerate(a):
                for q, j in enumerate(b):
                    key = mat[p][q]
                    if key:
                        if key not in full:
                            w, e = self.best(g, i, j)
                            full[key] = w
                            old = min((float(np.dot(o, u) - G * (sum(o) - 1)) for o in self.pool[key]), default=BIG)
                            if e is not None and w < old - 1e-3:
                                self.pool[key][e] = 1
                                new += 1
                            full[key] = min(w, old)
                        c[p, q] = full[key]
            r = self.rank[k]
            N = len(a) + len(b) - r
            pad = np.zeros((N, N))
            pad[: len(a), : len(b)] = c
            pad[len(a) :, len(b) :] = BIG
            i, j = linear_sum_assignment(pad)
            out[k] = sorted(float(c[p, q]) for p, q in zip(i, j, strict=True) if p < len(a) and q < len(b))
        return out, new

    def best(self, g, i, j):
        x, r = self.m.x[[i, j]].sum(0), self.m.c.r[[i, j]].sum(0)
        h = (self.m.t - x).astype(float)
        s = milp(np.r_[np.maximum(g.cost, 1e-3), np.zeros(len(g.k))], constraints=LinearConstraint(g.a, np.r_[h, np.full(3, -np.inf)], np.r_[h, -6 - r]), integrality=np.ones(g.n + len(g.k)),
                 bounds=Bounds(np.r_[np.zeros(g.n), np.full(len(g.k), -1e4)], np.r_[np.full(g.n, 40), np.full(len(g.k), 1e4)]), options={"time_limit": 5})
        if s.x is None:
            return BIG, None
        e = np.rint(s.x[: g.n]).astype(int)
        return float(g.cost @ e) + G, tuple(e.tolist())


def error(masses, light):
    best = (99.0,)
    for x in np.arange(4, 15, 0.1):
        big = 5.27e17 * sqrt(4 * pi / x)
        for ms in (1e3, 3e3, 1e4):
            r = INV - SM * log(big / MZ) / 2 / pi - SUSY * log(big / ms) / 2 / pi - x * LEVEL - sum((n * B[k] * log(big / ms) for k, n in light.items()), np.zeros(3)) - sum((B[k] * max(w, 0) for k, v in masses.items() for w in v), np.zeros(3))
            best = min(best, (round(float(np.abs(r).max()), 3), round(float(x), 1), ms))
    return best


def main(defs, cache, hidden, tmp, key, pattern, which, out, top, km, roof, delta, seconds, nof=""):
    cs = next(x for x in map(json.loads, open(cache)) if x["key"] == key)
    h = next(x for x in map(json.loads, open(hidden)) if x["key"] == key)
    from relations3_order9 import Content
    from relations4_light import judge, left
    c, light = Content(cs), json.loads(pattern)
    xs = [z for z in h["kept"] if z["from K"] == light and z["D"] == "every charge broken" and z["free"] >= len(z["class t"]) and judge(left(c, np.array(z["x"])), z["classes"])[0] == "kept"]
    xs = sorted(xs, key=lambda z: len(z["class t"]) - z["free"])
    seen = []
    for z in xs:
        if z["zero"] not in [s["zero"] for s in seen]:
            seen.append(z)
    z, t0 = seen[int(which)], time.time()
    ct = load(defs, key, tmp)
    P = Program(ct, f"{tmp}/L_{key}.pkl", z["zero"], z["class t"], light, int(top), int(km), float(roof), float(delta), nof != "noF")
    print(key, "vevs", P.n, "F", {ct.m.c.name[j]: len(v) for j, v in P.F.items()}, "ranks", P.rank, "products", Counter(len(v) for v in P.pool.values()), f"{time.time() - t0:.0f} s", flush=True)
    rec = {"key": key, "from K": light, "character": int(which), "class 0": P.n, "TOP": int(top), "KM": int(km), "roof": float(roof), "delta": float(delta), "F used": nof != "noF", "steps": []}
    best = None
    while time.time() - t0 < float(seconds):
        s, u, a, b, ni = P.solve(max(20, float(seconds) - time.time() + t0))
        if u is None:
            rec["steps"].append({"status": s.message})
            print(s.message, flush=True)
            break
        ms, new = P.true(u)
        e = error(ms, light)
        rec["steps"].append({"bound": round(float(s.mip_dual_bound), 3), "programme": round(float(s.fun), 3), "with the true masses": e, "new products": new, "seconds": round(time.time() - t0)})
        print(rec["steps"][-1], "rows", a, "columns", b, "integer", ni, {k: [round(w, 1) for w in v] for k, v in ms.items()}, flush=True)
        if best is None or e[0] < best[0]:
            best = e[0], [round(float(v), 3) for v in u], {k: [round(w, 2) for w in v] for k, v in ms.items()}
        if not new or e[0] < s.fun + 0.05:
            break
    if best:
        rec |= {"best error with the true masses": best[0], "u": best[1], "on": [ct.m.c.name[j] for j in z["zero"]], "-log masses": best[2]}
    open(out, "a").write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
