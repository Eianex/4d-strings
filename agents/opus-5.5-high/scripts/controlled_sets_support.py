# ruff: noqa: E501
r"""Supports inside an R-symmetric set on which F is under control for any coefficients and every pair is massive with few vevs (task controlled-sets, part 2, step 2).

Mixed integer programme.  y_i = field on, p_i = |x_i|^2.  Conditions, all at once:
  F        for every field j of class 1 and every product m of at most TOP - 1 vevs in F_j:  "flat": not every factor of m on;
           "balanced": m on only if another product of the same F_j with at most LOW - 1 vevs is on too (then F_j has two or more terms of low degree that can cancel, and the higher ones only move the zero);
  D        sum p q = - trace / 48 pi^2 (Cartan part), 0 <= p_i <= T^2 y_i;
  masses   in every block a matching of all the extra pairs, each entry fed by a product of at most K vevs that is on; the light H_u is left out;
  top      the factors of one coupling Q u H_u on (none if cubic).
Products of high degree are added lazily: solve, list the products of the solution to degree TOP, add the ones that break the rule, repeat.
Matching and "two terms" are necessary conditions; rank, all of D and F itself are done afterwards by controlled_sets_point.py.
Run: python FILE LABELS.pkl CLASSES.pkl OUT.jsonl K TOP LOW T SECONDS [FIRST] [MANY]      LOW = 0: flat; 3: balanced by cubic terms; 4: by cubic and quartic terms
"""

import json
import pickle
import sys
import time

import controlled_sets_classes as cc
import m1_m4_score as sc
import numpy as np
import scipy.sparse as sp
from generic_count_lib import Model
from generic_count_sets import Count
from scipy.optimize import Bounds, LinearConstraint, milp

FI = 1 / (48 * np.pi**2)


class Search:
    def __init__(self, labels, most, need=None):
        self.ct = Count(Model(labels))
        self.tb = cc.Tables(self.ct, most)
        self.c, self.most, self.need = self.tb.c, most, need or {}
        self.memo = {}
        self.strict = True                                        # the H_u of the top gets no mass entry at all; False: it may share one with another H of its class

    def products(self, j, k, pos):
        """Products of k vevs of the positions POS in F_j, as tuples of positions."""
        c = self.c
        keep = c.v
        key = j, k, tuple(pos)
        if key not in self.memo:
            c.v = [keep[i] for i in pos]
            tab, c.tab = c.tab, getattr(self, "tabs", {}).get(tuple(pos), {})
            r = c.terms([j], k)
            self.tabs = {tuple(pos): c.tab}
            c.v, c.tab = keep, tab
            self.memo[key] = [tuple(int(pos[i]) for i in x) for x in r]
            if len(self.memo) > 4000:
                self.memo.clear()
                return [tuple(int(pos[i]) for i in x) for x in r]
        return self.memo[key]

    def setup(self, rec, first=5):
        ct = self.ct
        self.on = rec["on"]
        b = ct.m.lattice(ct.neu[self.on])
        self.f = sc.feed(ct, ct.m, self.on, b)                    # fields that can have an equation at some degree
        self.f = [j for j in self.f]
        self.eq = {}
        for j in self.f:
            for k in range(2, first):
                for r in self.products(j, k, self.on):
                    self.eq[j, r] = k + 1
        s = cc.bits(self.on)
        self.mass = {k: (n, m, e, {ij: [z for z in v if not (z[1] & ~s)] for ij, v in t.items()}) for k, (n, m, e, t) in self.tb.mass.items()}
        self.tops = rec["tops"]

    def solve(self, low, t, reward=None, seconds=60, weight=None, fixed=None, gap=0.02, slack=0):
        """(positions on, |x|^2, matched pairs by block with their vevs, bound) or None."""
        on, ct, c = self.on, self.ct, self.c
        n = len(on)
        at = {p: i for i, p in enumerate(on)}
        t2 = t * t
        var = 2 * n
        z = {}                                                    # product (tuple of positions) -> variable
        prods = []

        def pv(r):
            nonlocal var
            r = tuple(sorted(set(r)))
            if len(r) == 1:
                return at[r[0]]
            if r not in z:
                z[r] = var
                prods.append(r)
                var += 1
            return z[r]

        rows = []
        byf = {}
        for (j, r), d in self.eq.items():
            byf.setdefault(j, []).append((d, r))
        for v in byf.values():
            lows = [r for d, r in v if d <= low]
            for _, r in v:
                s = set(r)
                others = [q for q in lows if q != r]
                if not low or not others:
                    rows.append(([(at[i], 1) for i in s], -np.inf, len(s) - 1))
                else:                                             # sum y - (|s| - 1) <= sum of the others
                    co = {}
                    for i in s:
                        co[at[i]] = co.get(at[i], 0) + 1
                    for q in others:
                        w = pv(q)
                        co[w] = co.get(w, 0) - 1
                    rows.append((list(co.items()), -np.inf, len(s) - 1))
        edges = []
        for k, (_, _, _, e) in self.mass.items():
            for (i, j), v in e.items():
                best = {}
                for m, _, r in v:
                    s = tuple(sorted(set(r)))
                    best[s] = min(m, best.get(s, 99))
                for m in sorted(set(best.values())):              # one edge variable for each number of vevs
                    ps = [s for s, q in best.items() if q == m]
                    if ps:
                        edges.append([k, i, j, m, ps, None])
        hu = None
        if self.tops:
            name = {c.name[j]: j for j in range(len(c.name))}
            hu = {ct.blocks["L"][0].index(name[x[2]]) for x in self.tops} if self.strict else None
        for e in edges:
            e[5] = var
            var += 1
            ps = [pv(s) for s in e[4] if s]
            if () not in e[4]:
                rows.append(([(e[5], 1), *((p, -1) for p in ps)], -np.inf, 0))
        for r in prods:
            for i in r:
                rows.append(([(z[r], 1), (at[i], -1)], -np.inf, 0))
        for i in range(n):
            rows.append(([(n + i, 1), (i, -1)], -np.inf, 0))
            rows.append(([(i, 1e-3), (n + i, -1)], -np.inf, 0))
        for q, d in zip(ct.dq[[*on]].T, ct.dt * FI, strict=True):
            if np.abs(q).max() > 1e-12:
                rows.append(([(n + i, q[i] * t2) for i in np.flatnonzero(np.abs(q) > 1e-12)], d, d))
        cost = {}
        for k, (a, b, eat, _) in self.mass.items():
            want = a - eat - (k == "L")
            es = [e for e in edges if e[0] == k]
            if want <= 0:
                continue
            sym = k in "8W"
            for ax in (1, 2):
                for w in range(a if ax == 1 else b):
                    it = [(e[5], 1) for e in es if e[ax] == w]
                    if it:
                        rows.append((it, -np.inf, 0 if k == "L" and ax == 1 and hu and len(hu) == 1 and w in hu else 1))
            if sym:                                               # a symmetric matching: entry (i, j) with (j, i)
                for e in es:
                    q = [g for g in es if g[1] == e[2] and g[2] == e[1]]
                    if q and e[1] < e[2]:
                        rows.append(([*((g[5], 1) for g in es if g[1:3] == e[1:3]), *((g[5], -1) for g in q)], 0, 0))
            rows.append(([(e[5], 1) for e in es], want - (slack or 0), want))
            for e in es:
                cost[e[5]] = 0.1 * e[3] - (slack and 5)
        w = np.zeros(var)
        for v, q in cost.items():
            w[v] = q
        w[:n] = -0.02 if reward is None else -reward
        R, C, V = [], [], []
        lo, hi = [], []
        for it, a, b in rows:
            for v, q in it:
                R.append(len(lo))
                C.append(v)
                V.append(q)
            lo.append(a)
            hi.append(b)
        A = sp.csr_matrix((V, (R, C)), shape=(len(lo), var))
        integ = np.ones(var)
        integ[n : 2 * n] = 0
        for v in z.values():
            integ[v] = 0
        b0, b1 = np.zeros(var), np.ones(var)
        for p, q in (fixed or {}).items():
            b0[at[p]] = b1[at[p]] = q
        s = milp(w, constraints=LinearConstraint(A, lo, hi), integrality=integ, bounds=Bounds(b0, b1), options={"time_limit": seconds, "mip_rel_gap": gap})
        self.status = s.status
        if s.x is None:
            return None
        got = {}
        for e in edges:
            if s.x[e[5]] > 0.5:
                got.setdefault(e[0], []).append(e[3])
        return [on[i] for i in range(n) if s.x[i] > 0.5], s.x[n : 2 * n] * t2, got, (float(s.fun), float(s.mip_dual_bound))

    def broken(self, s, low, top):
        """Products of the set S to degree TOP that break the rule, and what is in F."""
        bad, full = [], {}
        for j in self.f:
            v = [(k + 1, r) for k in range(2, top) for r in self.products(j, k, s)]
            if v:
                full[j] = v
            lows = [r for d, r in v if d <= low]
            for d, r in v:
                if (j, r) not in self.eq and not [q for q in lows if q != r]:
                    bad.append((j, r, d))
        return bad, full

    def lazy(self, low, top, t, seconds, log=True, **kw):
        """Repeat the programme with the products that its own solutions switch on."""
        t0, k = time.time(), 0
        while time.time() - t0 < seconds:
            k += 1
            r = self.solve(low, t, seconds=max(5, min(60, seconds - (time.time() - t0))), **kw)
            if r is None:
                return ("none" if self.status == 2 else "time"), None, k
            bad, full = self.broken(r[0], low, top)
            if not bad:
                return "found", (*r, full), k
            for j, q, d in bad:
                self.eq[j, q] = d
            if log and k % 10 == 0:
                print("      cuts", len(self.eq), "round", k, f"{time.time() - t0:.0f} s", flush=True)
        return "time", None, k


def main(labels, classes, out, most, top, low, t, seconds, first=0, many=10**6):
    with open(classes, "rb") as h:
        recs = pickle.load(h)
    s = Search(labels, int(most))
    top, low, t = int(top), int(low), float(t)
    nm = [s.c.name[j] for j in s.ct.neu]
    for i, rec in enumerate(recs):
        if not int(first) <= i < int(first) + int(many):
            continue
        t0 = time.time()
        s.setup(rec)
        st, r, k = s.lazy(low, top, t, float(seconds))
        line = {"class": i, "of": len(rec["on"]), "excess": rec["excess"], "low": low, "top": top, "K": int(most), "T": t, "result": st, "rounds": k, "seconds": round(time.time() - t0)}
        if r:
            ct = s.ct
            line |= {"on": [nm[q] for q in r[0]], "size": [float(x) for x, q in zip(r[1], rec["on"], strict=True) if q in set(r[0])], "vevs of the masses": r[2], "tops": rec["tops"],
                     "F": {s.c.name[j]: [[d, [nm[q] for q in w]] for d, w in v if d <= 4] for j, v in r[4].items()}, "F terms by field, all degrees": {s.c.name[j]: len(v) for j, v in r[4].items()},
                     "U(1) left": ct.leftover(r[0])}
        print({k: v for k, v in line.items() if k not in ("size", "F")}, flush=True)
        with open(out, "a") as h:
            h.write(json.dumps(line) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
