# ruff: noqa: E501
"""28:666 with the baryon triality: maximal sets of vevs on which D = 0 (Cartan) can hold, only U(1)_Y is left and every F vanishes
term by term at any order (no product of the vevs completes any F equation), whatever the coefficients.

Branching: while some F equation has a product of vevs of the set, one of the fields of that product must be off. Cuts: D = 0 and rank,
the two ties, and at most MISS pairs in all that no product (with either sign of the powers) could make massive.
Run: PYTHONPATH=<repo>/src:. python FILE OUT.json SECONDS MISS
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np
from det192_filters_fields import KIND, bar
from det192_filters_masses import rank
from m8_common import M8
from m8_orders import INF, Least
from scipy.optimize import linprog

NM = {v: k for k, v in KIND.items()}


class Span:
    """Lattice spanned by labels (with 3 in the first place), integer echelon form."""

    def __init__(self, rows):
        a = [[3] + [0] * 16] + [[int(t) for t in r] for r in rows]
        self.r = []
        for j in range(17):
            while True:
                c = [r for r in a if r[j]]
                if len(c) < 2:
                    break
                p = min(c, key=lambda r: abs(r[j]))
                a = [r if r is p or not r[j] else [x - r[j] // p[j] * y for x, y in zip(r, p, strict=True)] for r in a]
            if c:
                self.r.append((j, np.array(c[0], np.int64)))
                a = [r for r in a if r is not c[0]]

    def has(self, t):
        """Boolean for every row of t."""
        t = np.array(t, np.int64).reshape(-1, 17)
        ok = np.ones(len(t), bool)
        for j, p in self.r:
            q = t[:, j] // p[j]
            ok &= t[:, j] == q * p[j]
            t = t - q[:, None] * p
        return ok & (t == 0).all(1)


class Search:
    def __init__(self, m, n, seconds, miss, deg=6):
        self.m, self.n, self.seconds, self.miss, self.t0 = m, n, seconds, miss, time.time()
        self.q, self.t = m.x[:, 1:].astype(float), m.trace.astype(float)
        self.st, self.seen, self.found = Counter(), set(), {}
        self.low = {i: self.products(m.w - m.x[i], deg) for i in n}
        g = m.g
        self.mass = {}
        for t in ("Q", "u", "d", "e", "L"):
            a, b = m.ids(t), m.ids(bar(NM[t]))
            ea = [m.w - np.array([int(z) for z in k]) for q, k in zip(g.et, g.ex, strict=True) if q == bar(NM[t])]
            eb = [m.w - np.array([int(z) for z in k]) for q, k in zip(g.et, g.ex, strict=True) if q == NM[t]]
            a, b = [m.x[i] for i in a] + ea, [m.x[i] for i in b] + eb
            self.mass[t] = np.array([[m.w - p - r for r in b] for p in a]), len(a) - (4 if t == "L" else 3)

    def products(self, t, deg):
        """Sets of fields of N whose products of at most `deg` factors complete t; minimal sets, as bit masks."""
        x, n = self.m.x, self.n
        if not hasattr(self, "half"):
            self.half = {}
            for k in range((deg + 1) // 2 + 1):
                c = [z for z in itertools.combinations_with_replacement(range(len(n)), k)]
                s = np.array([x[[n[i] for i in z]].sum(0) for z in c]) if k else np.zeros((1, 17), int)
                h = defaultdict(list)
                for z, v in zip(c, s, strict=True):
                    h[v[0] % 3, *v[1:].tolist()].append(z)
                self.half[k] = c, s, h
        out = set()
        for d in range(1, deg + 1):
            (_, _, h), (c, s, _) = self.half[d // 2], self.half[d - d // 2]
            r = t - s
            for z, v in zip(c, r.tolist(), strict=True):
                for y in h.get((v[0] % 3, *v[1:]), ()):
                    out.add(sum(1 << i for i in {*z, *y}))
        return [a for a in out if not any(b & ~a == 0 and b != a for b in out)]

    def flat(self, s):
        n = len(s)
        if n < 15 or np.linalg.matrix_rank(self.q[s]) < 15:
            return []
        z = linprog(np.r_[-np.ones(n), np.zeros(n), 0], A_eq=np.c_[self.q[s].T, self.q[s].T, self.t], b_eq=np.zeros(16),
                    bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)], method="highs")
        if z.status:
            return []
        k = [i for i, v in zip(s, z.x[:n] + z.x[n:2 * n], strict=True) if v > 1e-7]
        return k if np.linalg.matrix_rank(self.q[k]) >= 15 else []

    def missing(self, s):
        sp, out = Span(self.m.x[s]), {}
        for t, (a, want) in self.mass.items():
            r = rank(sp.has(a.reshape(-1, 17)).reshape(a.shape[:2]))
            out[t] = want - min(r, want)
            if t == "L":
                out["mu"] = a.shape[1] - r                                      # 0: H_u can also be massive
        return out

    def active(self, s):
        """A smallest product in some F equation, or None."""
        mask = sum(1 << k for k, i in enumerate(self.n) if i in s)
        best = None
        for i in self.n:
            for a in self.low[i]:
                if a & ~mask == 0 and (best is None or a.bit_count() < best.bit_count()):
                    best = a
        if best is not None:
            return [i for k, i in enumerate(self.n) if best >> k & 1]
        sp = Span(self.m.x[s])
        ls = Least(self.m, s)
        for i in self.n:
            if sp.has(self.m.w - self.m.x[i])[0]:
                self.st["programmes"] += 1
                b = ls.fields(self.m.w - self.m.x[i])
                if b:
                    return [s[j] for j in b]
        return None

    def go(self, s, keep):
        """s: fields that may be on; keep: fields that must stay on (branches do not repeat)."""
        self.st["nodes"] += 1
        if time.time() - self.t0 > self.seconds:
            self.st["out of time"] = 1
            return
        s = self.flat(s)
        if not s or not keep <= set(s) or 38 not in s or not {22, 24} & set(s):
            self.st["cut: D, rank or ties"] += 1
            return
        k = tuple(s), frozenset(keep)
        if k in self.seen:
            return
        self.seen.add(k)
        ms = self.missing(s)
        if sum(v for t, v in ms.items() if t != "mu") > self.miss:
            self.st["cut: masses"] += 1
            return
        a = self.active(s)
        if a is None:
            if tuple(s) not in self.found:
                self.found[tuple(s)] = ms
                print("found", len(s), s, ms, round(time.time() - self.t0), "s", flush=True)
            return
        # strongest cuts first: remove the field, earlier ones kept
        done = set(keep)
        for i in a:
            if i not in keep:
                self.go([j for j in s if j != i], frozenset(done))
                done.add(i)


if __name__ == "__main__":
    m = M8()
    n = m.neutral(m.kept[0])
    s = Search(m, n, float(sys.argv[2]), int(sys.argv[3]))
    print("low products per F equation", {i: len(v) for i, v in s.low.items() if v}, round(time.time() - s.t0), "s", flush=True)
    s.go(n, frozenset())
    mx = [k for k in s.found if not any(set(k) < set(q) for q in s.found)]
    print(dict(s.st), "sets", len(s.found), "maximal", len(mx), round(time.time() - s.t0), "s")
    json.dump([{"vevs": k, "missing": s.found[k]} for k in mx], open(sys.argv[1], "w"))
    assert INF == 999
