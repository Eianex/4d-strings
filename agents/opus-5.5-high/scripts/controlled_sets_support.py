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
Run: python FILE LABELS.pkl CLASSES.pkl OUT.jsonl K TOP LOW T SECONDS [FIRST] [MANY]      LOW = 0: flat; 3: balanced by cubic terms; 4: by cubic and quartic terms; -1: the lowest degree present in every F_j has two or more terms
"""

import json
import pickle
import sys
import time

import controlled_sets_classes as cc
import m1_m4_score as sc
import numpy as np
import scipy.sparse as sp
from generic_count_lib import Model, reduce
from generic_count_sets import Count
from scipy.optimize import Bounds, LinearConstraint, least_squares, milp

FI = 1 / (48 * np.pi**2)


class Search:
    def __init__(self, labels, most, need=None):
        self.ct = Count(Model(labels))
        self.tb = cc.Tables(self.ct, most)
        self.c, self.most, self.need = self.tb.c, most, need or {}
        self.memo, self.solved = {}, {}
        self.turn = False                                         # the D of the broken rotations by sizes, see solve()
        self.deep, self.high, self.doubt = False, [], 0           # DEEP: no field may be fed above the degree listed only; HIGH: the products forbidden for it
        self.least = 0                                            # least number of fields on
        self.lead = 99                                            # degrees above the first one of each equation whose terms count in group()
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
        self.high = []
        self.cuts = []                                            # (fields of a group of dependent equations, products that would free it)

    def solvable(self, g, full, extra=2, bound=0.35, draws=3, starts=8):
        """Do the equations of G have a zero with vevs below BOUND, true invariants, terms to EXTRA degrees above the first one of each, for every draw of the coefficients?  (Components of one multiplet
        can depend on each other, as the three of a cross product; the count of group() does not know it.)"""
        key = tuple(sorted(g)), tuple(sorted((j, tuple(sorted(r))) for j in g for d, r in full[j] if d <= min(q[0] for q in full[j]) + extra))
        if key in self.solved:
            return self.solved[key]
        c, neu = self.c, self.ct.neu
        rows, pos = [], sorted({i for j in g for _, r in full[j] for i in r})
        at = {p: i for i, p in enumerate(pos)}
        for a, j in enumerate(g):
            near = min(d for d, _ in full[j])
            for d, r in full[j]:
                if d <= near + extra:
                    f = [j, *(int(neu[i]) for i in r)]
                    rows.append((a, d, np.bincount([at[i] for i in r], minlength=len(pos)), tuple(sorted(c.comp[q][0] for q in f)), c.vector(f)))
        e, eq, n = np.array([r[2] for r in rows], float), np.array([r[0] for r in rows]), len(pos)
        m = np.equal.outer(np.arange(len(g)), eq).astype(float)
        good = 0
        for q in range(draws):
            rng, co = np.random.default_rng(q), {}
            for _, d, _, ids, v in rows:
                if ids not in co:
                    z = rng.normal(size=len(v)) + 1j * rng.normal(size=len(v))
                    co[ids] = z / np.linalg.norm(z) * 2.5 ** (d - 3)
            val = np.array([r[4] @ co[r[3]] for r in rows])

            def fun(y, val=val):
                w = np.exp(e @ (y[:n] + 1j * y[n:])) * val
                s = m @ np.abs(w) + 1e-300
                f = m @ w / s
                a, b = m @ (w[:, None] * e) / s[:, None], m @ (np.abs(w)[:, None] * e) / s[:, None]
                return f, a - f[:, None] * b, 1j * a

            ok = False
            for _ in range(starts):
                y = np.r_[np.log(bound * rng.uniform(0.1, 0.95, n)), rng.uniform(-3, 3, n)]
                r = least_squares(lambda y: (lambda f: np.r_[f.real, f.imag])(fun(y)[0]), y, lambda y: (lambda f, a, b: np.r_[np.c_[a.real, b.real], np.c_[a.imag, b.imag]])(*fun(y)), max_nfev=80,
                                  bounds=(np.r_[np.full(n, np.log(1e-3)), np.full(n, -30)], np.r_[np.full(n, np.log(bound)), np.full(n, 30)]))
                if 2 * r.cost < 1e-14:
                    ok = True
                    break
            good += ok
            if not ok:
                break
        self.solved[key] = good == draws
        return self.solved[key]

    def group(self, full, s, top, seed=0):
        """A least group of equations with fewer independent ratios of terms than equations (then no zero with every vev different from 0 for general coefficients:
        Bernstein 1975, Minkowski 1905; the group is a circuit of general vectors, one in the span of the ratios of each equation), with the products to degree TOP that leave the span; None if there is none."""
        rng, on = np.random.default_rng(seed), {p: i for i, p in enumerate(self.on)}

        def vec(r):
            return np.bincount([on[i] for i in r], minlength=len(on)).astype(float)

        js = sorted(j for j in full if full[j])
        if not js:
            return None
        near = {j: min(d for d, _ in full[j]) + self.lead for j in js}   # only the terms of the first degrees of each equation count
        full = {j: [z for z in full[j] if z[0] <= near[j]] for j in js}
        sp_ = {j: np.array([vec(r) for _, r in full[j]]) for j in js}
        sp_ = {j: v[1:] - v[0] for j, v in sp_.items()}
        v = np.array([(rng.normal(size=len(sp_[j])) @ sp_[j]) if len(sp_[j]) else np.zeros(len(on)) for j in js])
        v /= np.linalg.norm(v, axis=1, keepdims=True) + 1e-300
        if not js or np.linalg.matrix_rank(v, tol=1e-7) == len(js):
            return None
        keep = list(range(len(js)))
        for i in rng.permutation(len(js)).tolist():
            q = [k for k in keep if k != i]
            if q and np.linalg.matrix_rank(v[q], tol=1e-7) < len(q):
                keep = q
        g = [js[k] for k in keep]
        a = np.vstack([sp_[j] for j in g])
        _, w, u = np.linalg.svd(a, full_matrices=False) if len(a) else (0, np.zeros(0), np.zeros((0, len(on))))
        u = u[w > 1e-7]
        out = set()
        for j in g:
            z = vec(full[j][0][1])
            for k in range(2, min(top, near[j], 8)):          # to 7 vevs: beyond, a listing over the whole class is too long
                for r in self.products(j, k, self.on):
                    x = vec(r) - z
                    if np.linalg.norm(x - (x @ u.T) @ u) > 1e-7:
                        out.add(tuple(sorted(set(r))))
        least = [r for r in out if not any(set(q) < set(r) for q in out if len(q) < len(r))] if len(out) < 3000 else out
        return g, sorted(least)

    def solve(self, low, t, reward=None, seconds=60, weight=None, fixed=None, gap=0.02, slack=0, count=None):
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
        dead = {p for p, q in (fixed or {}).items() if q == 0}    # fields that stay off: their products are left out
        for (j, r), d in self.eq.items():
            if dead and not dead.isdisjoint(r):
                continue
            byf.setdefault(j, []).append((d, r))
        for v in byf.values():
            lows = [r for d, r in v if d <= low]
            for d, r in v:
                s = set(r)
                others = [q for q in lows if q != r] if low >= 0 else [q for e, q in v if 0 < e <= d and q != r]
                if not low or not d or not others:
                    rows.append(([(at[i], 1) for i in s], -np.inf, len(s) - 1))
                else:                                             # sum y - (|s| - 1) <= sum of the others
                    co = {}
                    for i in s:
                        co[at[i]] = co.get(at[i], 0) + 1
                    for q in others:
                        w = pv(q)
                        co[w] = co.get(w, 0) - 1
                    rows.append((list(co.items()), -np.inf, len(s) - 1))
        if count is not None:                                     # fields with an equation + COUNT <= fields on
            has = {}
            for j, v in byf.items():
                has[j] = var
                var += 1
                for s in {tuple(sorted(set(r))) for _, r in v}:
                    rows.append(([*((at[i], 1) for i in s), (has[j], -1)], -np.inf, len(s) - 1))
            rows.append(([*((v, 1) for v in has.values()), *((i, -1) for i in range(n))], -np.inf, -count))
            rows.append(([(i, 1) for i in range(n)], self.least, np.inf))
            for g, out in self.cuts:                              # an equation of the group absent, or a product outside of its span on
                if all(j in has for j in g):
                    ps = [r for r in out if not dead or dead.isdisjoint(r)]
                    rows.append(([*((pv(r), 1) for r in ps), *((has[j], -1) for j in g)], 1 - len(g), np.inf))
        for r in self.high:
            if not dead or dead.isdisjoint(r):
                rows.append(([(at[i], 1) for i in set(r)], -np.inf, len(set(r)) - 1))
        edges = []
        for k, (_, _, _, e) in self.mass.items():
            for (i, j), v in e.items():
                best = {}
                for m, _, r in v:
                    if dead and not dead.isdisjoint(r):
                        continue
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
        if self.turn:                                             # D of the broken rotations: sum conj(x_i) x_j e_ij = 0, so two sizeable partners need a second sizeable pair of the same rotation
            u = range(var, var + n)
            var += n
            for i in range(n):
                rows.append(([(n + i, 1), (u[i], -1)], -np.inf, (0.02 / t) ** 2))
                rows.append(([(u[i], (0.02 / t) ** 2), (n + i, -1)], -np.inf, 0))
            for _, e in ct.generators():
                pr = [(at[a], at[b]) for a, b in np.argwhere(np.abs(e) > 1e-9).tolist() if a in at and b in at]
                w0 = var
                var += len(pr)
                for q, (a, b) in enumerate(pr):
                    rows.append(([(w0 + q, 1), (u[a], -1)], -np.inf, 0))
                    rows.append(([(w0 + q, 1), (u[b], -1)], -np.inf, 0))
                    rows.append(([(u[a], 1), (u[b], 1), *((w0 + g, -1) for g in range(len(pr)) if g != q)], -np.inf, 1))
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

    def never(self, s, full, most=60):
        """Products of any degree that feed a field without a term to the degree listed (least number of vevs, by whole numbers from the charges and the rotations of the planes): they are forbidden as a whole."""
        m, c, on = self.ct.m, self.c, self.ct.neu[np.array(s)]
        b, out = m.lattice(on), []
        mod, n = np.array(m.mod), len(on)
        k = np.flatnonzero(mod > 0)
        a = np.zeros((len(mod) + 3, n + len(k)))
        a[: len(mod), :n] = np.array(m.x[on]).T
        a[k, n + np.arange(len(k))] = mod[k]
        a[len(mod) :, :n] = c.r[on].T
        for j in self.f:
            if j in full or reduce(b, m.x[j]) != reduce(b, m.t):
                continue
            r, top = (m.t - m.x[j]).astype(float), -6 - c.r[j]
            z = milp(np.r_[np.ones(n), np.zeros(len(k))], constraints=LinearConstraint(a, np.r_[r, np.full(3, -np.inf)], np.r_[r, top]), integrality=np.ones(n + len(k)),
                     bounds=Bounds(np.r_[np.zeros(n), np.full(len(k), -1e4)], np.r_[np.full(n, most), np.full(len(k), 1e4)]), options={"time_limit": 20})
            if z.x is not None:
                v = np.rint(z.x[:n]).astype(int)
                out.append((j, tuple(int(i) for i in np.repeat(s, v)), int(v.sum()) + 1))
            elif z.status != 2:
                self.doubt += 1
        return out

    def of(self, j, top):
        """Every product of the class in F_j to degree TOP."""
        return [(k + 1, r) for k in range(2, min(top, 8)) for r in self.products(j, k, self.on)]

    def broken(self, s, low, top, count=None):
        """Products of the set S to degree TOP that break the rule (those of the first degree where there are any), and what is in F."""
        bad, full = [], {}
        for k in range(2, top):
            for j in self.f:
                v = [(k + 1, r) for r in self.products(j, k, s)]
                if not v:
                    continue
                full.setdefault(j, []).extend(v)
                lows = [r for d, r in full[j] if d <= low]
                bad += [(j, r, d) for d, r in v if (j, r) not in self.eq and not ([q for q in lows if q != r] if low >= 0 else len(full[j]) > 1)]
            if bad and k >= low:
                break
        if count is not None and not bad and len(full) + count > len(s):
            have = {j for j, r in self.eq if set(r) <= set(s)}
            bad = [(j, r, d) for j, v in full.items() if j not in have for d, r in v if d == min(q[0] for q in v)]
        return bad, full

    def lazy(self, low, top, t, seconds, log=True, **kw):
        """Repeat the programme with the products that its own solutions switch on."""
        t0, k = time.time(), 0
        while time.time() - t0 < seconds:
            k += 1
            r = self.solve(low, t, seconds=max(5, min(60, seconds - (time.time() - t0))), **kw)
            if r is None:
                return ("none" if self.status == 2 else "time"), None, k
            bad, full = self.broken(r[0], low, top, kw.get("count"))
            if not bad and kw.get("count") is not None:
                gs = {tuple(g[0]): g for g in (self.group(full, r[0], top, q) for q in range(12)) if g and not self.solvable(g[0], full)}
                if gs:
                    for g, out in gs.values():
                        self.cuts.append((g, out))
                        for j in g:                               # their products of the first degree, for the variable "has an equation"
                            for d, q in full[j]:
                                self.eq.setdefault((j, q), d)
                    if log:
                        print("      groups", [([self.c.name[j] for j in g], len(o)) for g, o in gs.values()], "pairs", sum(map(len, r[2].values())), "on", len(r[0]), f"{time.time() - t0:.0f} s", flush=True)
                    continue
            if not bad and kw.get("count") is not None and full and not self.solvable(sorted(full), full):
                g = sorted(full)
                if log:
                    print("      all equations together have no small zero", len(g), "pairs", sum(map(len, r[2].values())), "on", len(r[0]), f"{time.time() - t0:.0f} s", flush=True)
                self.cuts.append((g, sorted({tuple(sorted(set(q))) for j in g for d, q in self.of(j, top) if not set(q) <= set(r[0])})))
                for j in g:
                    for d, q in full[j]:
                        self.eq.setdefault((j, q), d)
                continue
            if not bad and self.deep:
                far = self.never(r[0], full)
                if far:
                    self.high += [q for _, q, _ in far]
                    if log:
                        print("      fed later", sorted(d for _, _, d in far), "pairs", sum(map(len, r[2].values())), "on", len(r[0]), f"{time.time() - t0:.0f} s", flush=True)
                    continue
            if not bad:
                return "found", (*r, full), k
            for j, q, d in bad:
                self.eq[j, q] = d
            if log and k % 10 == 0:
                print("      cuts", len(self.eq), "round", k, f"{time.time() - t0:.0f} s", flush=True)
        return "time", None, k


    def climb(self, low, top, t, seconds, start=None, free=30, seed=0, want=99, log=True, step=15, score=None, count=None):
        """Large neighbourhood search: all but FREE random fields stay as they are, the programme decides the rest; its solutions obey the rule to degree TOP (products added as they appear).
        Returns (fields on, |x|^2, matched, bound of the last step, F)."""
        rng, t0, on = np.random.default_rng(seed), time.time(), self.on
        cur = None if start is None else (start, None, {}, None, {})
        sc_ = score or (lambda r: 5 * sum(map(len, r[2].values())) - 0.1 * sum(map(sum, r[2].values())))
        val, k = -1.0, 0
        while time.time() - t0 < seconds:
            k += 1
            if cur is None:                                       # a first set: a random reward, no masses asked
                m = self.mass
                self.mass = {}
                r = self.solve(low, t, reward=-0.2 * rng.exponential(size=len(on)), seconds=60, gap=0.5, count=count)
                self.mass = m
                if r is None:
                    return None
            else:
                n = min(free, len(on))
                s = set(cur[0])
                # half of the free fields at random, half from the products of one mass that is missing
                move = set(rng.choice(on, n // 2, replace=False).tolist())
                miss = [e for q, (_, _, _, z) in self.mass.items() for e in z.values()]
                for _ in range(40):
                    if len(move) >= n or not miss:
                        break
                    e = miss[int(rng.integers(len(miss)))]
                    move |= {int(i) for i in e[int(rng.integers(len(e)))][2]}
                r = self.solve(low, t, seconds=step, slack=99, count=count, fixed={p: float(p in s) for p in on if p not in move})
            if r is None:
                continue
            bad, full = self.broken(r[0], low, top, count)
            if bad:
                for j, q, d in bad:
                    self.eq[j, q] = d
                continue
            v = sc_((*r, full))
            if cur is None or v >= val - 1e-9:
                if v > val + 1e-6 and log:
                    print("      ", k, "pairs", sum(map(len, r[2].values())), r[2], "on", len(r[0]), "largest", round(float(r[1].max() ** 0.5), 2), "cuts", len(self.eq), f"{time.time() - t0:.0f} s", flush=True)
                val, cur = v, (*r, full)
                if sum(map(len, r[2].values())) >= want:
                    break
        return cur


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
