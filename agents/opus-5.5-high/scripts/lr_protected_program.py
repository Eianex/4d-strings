# ruff: noqa: E501
"""Integer programme: one set of step-1 vevs with everything at once, for a character of lr_protected_ceiling.py (task lr-protected).

On/off for every invariant singlet of SU(2)_R x U(1)_X; D = 0 (Cartan) with Fayet-Iliopoulos and |v| <= VMAX; every term checked with all rules.
 masses   the matrices of Q, u, d, e, L pairs with one generic number per entry have full rank (matching), H_u and H_d (pure components h, hd) left out,
          one e pair left out (charged partner of chi, chi'); entries with at most KM vevs. With LOW > 0, up to LOW entries may use chi (mass from v_R);
 Yukawas  rank 3 of the light up, down, lepton matrices: full matching of [[M_Q, 0], [Y_u, M_u]] and the same for down and leptons; entries with at most KY vevs;
 mu       no term H_u L_j with fewer than MU vevs, for any L_j;
 F        necessary condition: no F equation of W up to degree DEG has exactly one term that is on (also for the fields that are off).
 torus    (word "torus" in WHAT) stronger, for generic coefficients: with x_a = c_a v^{m_a} the equations of the fields that are on read sum_a m_a x_a = 0, so the exponents of the
          terms that are on need a linear relation with every x_a different from 0; and solutions in the torus have dimension n - rank(m) - (equations of fields that are off
          with terms on), which must be at least the rank of the charges (the orbits). In the programme rank(m) >= 1 if any term is on; the true rank is checked afterwards and
          the set is cut if the count fails. Coefficients tied by a hidden non-Abelian group are not generic: a caveat.
 blocks   (with torus) a direct summand (block of the matroid of the exponents) of the terms that are on whose W is quasi-homogeneous (weights q with q . m_a = 1 for all its
          terms) has no solution with all its fields different from 0: the linear space and the torus share the scaling, so the count is one short. Imposed by cuts.
 free     (word "free" in WHAT, instead of torus) if every term of W up to degree DEG has weight 1 for one choice of weights of the fields (checked first), no term with all its fields
          on can stay: none is allowed. The equation of a field that is off has no term on or at least two, and these equations have a common solution with every field of the set
          different from 0 for generic coefficients only if any k of them span at least k directions of exponent differences (Bernstein); imposed by cuts.
 base     (word "base") the safe part of the same: W of weight 1 and F = 0 give W = 0 (Euler), and by Bertini's theorem a generic member of a linear system is smooth outside its
          base locus, so every invariant of W is 0 by itself at the vacuum. Monomials of the same hidden multiplets may cancel inside one invariant: each needs a partner that is on.
          Hidden SU(2) (checked: only doublets, each root its own): by a rotation of SL(2, C) the doublets that are on have one direction (upper), or two (upper, lower), or more, and then
          some are only upper, some only lower and the others may have both. The rotated point has D = 0 for the Cartan part for some sizes, perhaps with fewer fields and larger sizes.
          No condition on the fields that are off, so what is impossible stays impossible for W up to every degree for which the weight exists.
The set is checked afterwards for the unbroken group; if a U(1) is left the programme asks for a field that breaks it.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE WIDE2.json CEILING.json LINE OUT.json KM KY MU DEG LOW SECONDS [WHAT = Q,u,d,e,L,up,down,lepton,mu,F,torus,free] [h hd]
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict
from math import pi
from pathlib import Path

import a2cubed_51_check_rules as ru
import lr_protected_ceiling as ce
import lr_protected_forces as fo
import lr_protected_survey as sv
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csr_matrix

VMAX = 0.3


class Prog:
    def __init__(self):
        self.lo, self.hi, self.int, self.r, self.a, self.b = [], [], [], [], [], []

    def var(self, n, hi=1.0, integer=1):
        i = len(self.lo)
        self.lo += [0.0] * n
        self.hi += [hi] * n
        self.int += [integer] * n
        return list(range(i, i + n))

    def add(self, idx, val, lo, hi):
        self.r.append((list(idx), list(val) if np.ndim(val) else [val] * len(idx)))
        self.a.append(lo)
        self.b.append(hi)

    def solve(self, seconds, cost=None):
        n = len(self.lo)
        rows = np.concatenate([[i] * len(x) for i, (x, _) in enumerate(self.r)])
        m = csr_matrix((np.concatenate([v for _, v in self.r]), (rows, np.concatenate([x for x, _ in self.r]))), (len(self.r), n))
        c = np.zeros(n)
        for i, v in (cost or {}).items():
            c[i] = v
        return milp(c, constraints=LinearConstraint(m, self.a, self.b), integrality=self.int, bounds=Bounds(self.lo, self.hi), options={"time_limit": float(seconds), "mip_rel_gap": 1e9})


class Task:
    def __init__(self, wide2, y, k):
        self.y, self.c = y, ce.case(y["name"], wide2)
        c = self.c
        self.con, self.st = ce.fields(y["name"], c), sv.Step(c)
        con = self.con
        self.w = self.st.weight(self.st.rho[y["rho"]])
        p = self.p = y["p"]
        v = c.co @ np.array(y["chi"]) % p
        self.x = {key: int(v[i]) for key, i in c.top.items()}
        self.keys = [z for z in con.by["1"] if not self.x[z] and not self.w[z]]
        self.chi = [z for z in con.by["1"] if not self.x[z] and self.w[z]]
        self.ids = [con.neutral[z] for z in self.keys]
        self.pos = {i: j for j, i in enumerate(self.ids)}
        self.f1 = ru.Finder(con, self.ids, (k + 1) // 2)
        self.cid = {con.neutral[z] for z in self.chi}
        self.f2 = ru.Finder(con, [*self.ids, *self.cid], (k + 1) // 2)
        self.memo = {}

    def terms(self, legs, k0, k1, low=False):
        """Minimal supports of the terms (sets of positions) with k0 to k1 vevs; low: those with exactly one or two chi."""
        out = {}
        for k in range(k0, k1 + 1):
            if (*legs, k, low) not in self.memo:
                if low:
                    t = [x for x in self.f2.terms(legs, k) if any(i in self.cid for i in x)]
                    self.memo[(*legs, k, low)] = {frozenset(self.pos[i] for i in x if i not in self.cid) for x in t}
                else:
                    self.memo[(*legs, k, low)] = {frozenset(self.pos[i] for i in x) for x in self.f1.terms(legs, k)}
            for s in self.memo[(*legs, k, low)]:
                out.setdefault(s, k)
        return {s: k for s, k in out.items() if not any(t < s for t in out)}


    def doublets(self):
        """For each neutral hidden root that acts on the invariant fields: its doublets (upper, lower)."""
        q, out, seen = self.con.q[self.ids], [], []
        for r in self.con.hroots:
            a = [(i, j) for i, x in enumerate(self.keys) for j, z in enumerate(self.keys) if x[0] == z[0] and (q[i] - q[j] == r).all()]
            if a:
                f = [i for x in a for i in x]
                assert len(set(f)) == len(f), "not only doublets"
                assert not set(f) & set(seen), "a field with two hidden roots"
                seen += f
                out.append(a)
        return out


class Build:
    def __init__(self, t, h, hd, km, ky, mu, deg, low, what):
        self.t, self.what = t, what
        p = self.p = Prog()
        n, big = len(t.keys), 3.0 if "base" in what else VMAX
        self.s = p.var(n)
        y = p.var(n, 1.0, 0)
        a = t.c.a[[t.c.top[z] for z in t.keys]]
        fi = -t.c.t / 48 / pi**2
        u, z, _ = np.linalg.svd(np.c_[a.T, fi], full_matrices=False)
        u = u[:, z > 1e-9 * z[0]]
        a, fi = a @ u, u.T @ fi
        sc = np.abs(fi).max()
        for j in range(a.shape[1]):
            r = np.r_[a[:, j]] * big**2 / sc
            k = np.abs(r) > 1e-10
            p.add([y[i] for i in np.flatnonzero(k)], r[k], fi[j] / sc, fi[j] / sc)
        for i in range(n):
            p.add([y[i], self.s[i]], [1, -1], -np.inf, 0)
            if "base" not in what:
                p.add([y[i], self.s[i]], [1, -1e-3], 0, np.inf)
        self.y, self.on, self.entry = y, {}, {}
        con, x, q = t.con, t.x, t.p
        self.low = []
        L, H = [z for z in con.by["L"] if z != hd], [z for z in con.by["H"] if z != h]

        def cell(op, z, k0, k1, tag):
            """Variable list [(var, order, uses chi)] of one entry."""
            if sum(x[i] for i in z) % q:
                return []
            legs = [con.comp(i, *wt) for i, (_, wt) in zip(z, ru.OPS[op], strict=True)]
            out = []
            for s, k in t.terms(tuple(legs), k0, k1).items():
                out.append((self.term(s), k, False, s))
            if low and tag:
                for s, k in t.terms(tuple(legs), k0, k1, True).items():
                    out.append((self.term(s), k, True, s))
            return out
        mass = {}
        for ty, op, rows, cols in (("Q", "Qb Q", con.by["Qb"], con.by["Q"]), ("u", "ub u", con.by["ub"], con.by["u"]), ("d", "db d", con.by["db"], con.by["d"]), ("e", "eb e", con.by["eb"], con.by["e"]), ("L", "H L", H, L),
                                   ("8", "octet octet", con.by["octet"], con.by["octet"]), ("3", "W3 W3", con.by["W3"], con.by["W3"]), ("6", "sixb six", con.by["sixb"], con.by["six"])):
            if rows and cols:
                mass[ty] = {(a, b): cell(op, (a, b), 1, km, True) for a in rows for b in cols}
        self.mass = mass
        need = {"up": [("Q", "u")], "down": [("Q", "d")], "lepton": [("L", "e")]}
        done = set()
        yu = {(a, b): cell("Q u H", (a, b, h), 0, ky, False) for a in con.by["Q"] for b in con.by["u"]}
        yd = {(a, b): cell("Q d L", (a, b, hd), 0, ky, False) for a in con.by["Q"] for b in con.by["d"]}
        ye = {(a, b): cell("L L e", (a, hd, b), 0, ky, False) for a in L for b in con.by["e"]}
        for name, tab, r1, b1, r2, b2 in (("up", yu, "Q", con.by["Qb"], "u", con.by["ub"]), ("down", yd, "Q", con.by["Qb"], "d", con.by["db"]), ("lepton", ye, "L", H, "e", con.by["eb"])):
            if name not in what:
                continue
            del need[name]
            done |= {r1, r2}
            A, C = [z for z in con.by[r1] if z != hd], con.by[r2]
            cells = {}
            for (a, b), v in tab.items():                                # Yukawa between A (rows) and C (columns)
                cells["y", a, b] = v
            for (a, b), v in mass.get(r1, {}).items():                   # b1 x A
                cells["1", b, a] = v
            for (a, b), v in mass.get(r2, {}).items():
                cells["2", a, b] = v
            skip = 1 if r2 == "e" else 0
            self.matching(cells, [*(("A", z) for z in A), *(("B2", z) for z in b2)], [*(("C", z) for z in C), *(("B1", z) for z in b1)], skip, name)
        for ty in mass:
            if ty not in done and ty in what:
                self.plain(mass[ty], ty, 1 if ty == "e" else 0)
        if "mu" in what:
            for b in con.by["L"]:
                if (x[h] + x[b]) % q == 0:
                    for s in t.terms((con.comp(h, 0, 0, 1), con.comp(b, 0, 0, -1)), 1, mu - 1):
                        p.add([self.s[i] for i in s], 1, -np.inf, len(s) - 1)
        self.wt = []
        if {"F", "base"} & set(what):
            for d in range(3, deg + 1):
                self.wt += [Counter(t.pos[i] for i in r) for r in t.f1.terms([], d)]
        if "F" in what:
            eq = defaultdict(list)
            for c in self.wt:
                for i, k in c.items():
                    eq[i].append(frozenset(c) if k > 1 else frozenset(c) - {i})
            for ts in eq.values():
                v = [self.term(s) for s in ts]
                for j in range(len(v)):
                    p.add([v[j], *(v[m] for m in range(len(v)) if m != j)], [-1, *[1] * (len(v) - 1)], 0, np.inf)
        if "torus" in what:
            self.torus(eq)
        if "base" in what:
            m = np.array([[c.get(i, 0) for i in range(n)] for c in self.wt], float)
            assert np.linalg.matrix_rank(m) == np.linalg.matrix_rank(np.c_[m, np.ones(len(m))]), "W is not quasi-homogeneous"
            group = defaultdict(list)
            for c in self.wt:
                group[tuple(sorted(t.keys[i][0] for i, k in c.items() for _ in range(k)))].append(self.term(frozenset(c)))
            for a in t.doublets():
                up, lo = p.var(len(a)), p.var(len(a))
                for (i, j), u, d in zip(a, up, lo, strict=True):
                    p.add([u, self.s[i]], [1, -1], -np.inf, 0)
                    p.add([u, self.s[j]], 1, -np.inf, 1)
                    p.add([d, self.s[j]], [1, -1], -np.inf, 0)
                    p.add([d, self.s[i]], 1, -np.inf, 1)
                    p.add([self.s[i], self.s[j], *up], [1, 1, *[-1] * len(up)], -np.inf, 1)
                    p.add([self.s[i], self.s[j], *lo], [1, 1, *[-1] * len(lo)], -np.inf, 1)
            for g in group.values():
                for v in g:
                    p.add([v, *(u for u in g if u != v)], [1, *[-1] * sum(u != v for u in g)], -np.inf, 0)
        if "free" in what:
            m = np.array([[c.get(i, 0) for i in range(n)] for c in self.wt], float)
            assert np.linalg.matrix_rank(m) == np.linalg.matrix_rank(np.c_[m, np.ones(len(m))]), "W is not quasi-homogeneous"
            for c in self.wt:
                p.add([self.s[i] for i in c], 1, 0, len(c) - 1)
            self.off = defaultdict(list)
            for c in self.wt:
                for i, k in c.items():
                    if k == 1:
                        self.off[i].append(Counter({j: a for j, a in c.items() if j != i}))
        if self.low:
            p.add(self.low, 1, 0, low)

    def term(self, s):
        """Variable that is 1 exactly when all fields of s are on."""
        s = frozenset(s)
        if s not in self.on:
            v, = self.p.var(1)
            for i in s:
                self.p.add([v, self.s[i]], [1, -1], -np.inf, 0)
            self.p.add([v, *(self.s[i] for i in s)], [1, *[-1] * len(s)], 1 - len(s), np.inf)
            self.on[s] = v
        return self.on[s]

    def torus(self, eq):
        p, n = self.p, len(self.s)
        rel, on = defaultdict(list), []
        for c in self.wt:
            o = self.term(frozenset(c))
            on.append(o)
            up, a, b = *p.var(1), *p.var(2, 1.0, 0)
            p.add([a, up], [1, -1], -np.inf, 0)
            p.add([b, up, o], [1, 1, -1], -np.inf, 0)
            p.add([a, b, o], [1, 1, -1e-2], 0, np.inf)
            for i, k in c.items():
                rel[i] += [(a, k), (b, -k)]
        for z in rel.values():
            p.add([i for i, _ in z], [k for _, k in z], 0, 0)
        off, any_on = p.var(n), p.var(1)[0]
        for i, ts in eq.items():
            for t in {t for t in ts if i not in t}:
                p.add([self.term(t), self.s[i], off[i]], [1, -1, -1], -np.inf, 0)
        for o in on:
            p.add([o, any_on], [1, -1], -np.inf, 0)
        st = self.t
        self.rank = int(np.linalg.matrix_rank(st.c.a[[st.c.top[z] for z in st.keys]], 1e-8))
        p.add([*self.s, *off, any_on], [*[1] * n, *[-1] * (n + 1)], self.rank, np.inf)
        self.eq = eq

    def dimension(self, on):
        """(n, rank of the exponents, equations of fields that are off, rank of the charges)."""
        x = set(on)
        m = np.array([[c.get(i, 0) for i in on] for c in self.wt if set(c) <= x])
        off = sum(any(t <= x for t in ts) for i, ts in self.eq.items() if i not in x)
        return len(on), int(np.linalg.matrix_rank(m)) if len(m) else 0, off, self.rank

    def clash(self, on):
        """Fields that are off whose equations have no common solution in the torus for generic coefficients (a smallest set found), or none; and the number of equations."""
        x, rng = set(on), np.random.default_rng(0)
        eqs = {i: t for i, ts in self.off.items() if i not in x and (t := [c for c in ts if set(c) <= x])}
        names, rows = list(eqs), []
        for i in names:
            m = np.array([[c.get(j, 0) for j in on] for c in eqs[i]], float)
            rows.append(rng.normal(size=len(m) - 1) @ (m[1:] - m[0]) if len(m) > 1 else np.zeros(len(on)))
        got = []
        for a, r in enumerate(rows):
            if got:
                y, *_ = np.linalg.lstsq(np.array([rows[b] for b in got]).T, r, rcond=None)
                if np.abs(np.array([rows[b] for b in got]).T @ y - r).max() < 1e-8:
                    return [names[a], *(names[b] for b, z in zip(got, y, strict=True) if abs(z) > 1e-8)], len(names)
            elif np.abs(r).max() < 1e-9:
                return [names[a]], len(names)
            got.append(a)
        return [], len(names)

    def blocks(self, on):
        """Quasi-homogeneous blocks of the terms that are on: lists of indices of self.wt."""
        x = set(on)
        t = [a for a, c in enumerate(self.wt) if set(c) <= x]
        if not t:
            return []
        m = np.array([[self.wt[a].get(i, 0) for i in on] for a in t], float)
        u, s, _ = np.linalg.svd(m.T)[2], np.linalg.svd(m.T, compute_uv=False), 0
        r = int((s > 1e-9).sum())
        q = u[r:].T @ u[r:]                                              # projector on the relations: its blocks are those of the matroid
        g = np.abs(q) > 1e-9
        out, left = [], set(range(len(t)))
        while left:
            b, new = set(), {left.pop()}
            while new:
                b |= new
                new = {int(j) for i in new for j in np.flatnonzero(g[i])} - b
            left -= b
            b = sorted(b)
            if np.abs(q[np.ix_(b, b)].sum(1)).max() < 1e-9:              # every relation has sum 0: all ones in the row space
                out.append([t[i] for i in b])
        return out

    def use(self, options, tag):
        """Entry variable of a matching: at most one of the options that are on."""
        e, = self.p.var(1)
        plain = [v for v, _, c, _ in options if not c]
        chi = [v for v, _, c, _ in options if c]
        if chi:
            z, = self.p.var(1)
            self.p.add([e, z, *plain], [1, -1, *[-1] * len(plain)], -np.inf, 0)
            self.p.add([z, *chi], [1, *[-1] * len(chi)], -np.inf, 0)
            self.low.append(z)
        else:
            self.p.add([e, *plain], [1, *[-1] * len(plain)], -np.inf, 0)
        self.entry[e] = (tag, options)
        return e

    def matching(self, cells, rows, cols, skip, name):
        by_r, by_c = defaultdict(list), defaultdict(list)
        for (kind, a, b), v in cells.items():
            if not v:
                continue
            e = self.use(v, (name, kind, a, b))
            r, c = {"y": (("A", a), ("C", b)), "1": (("A", a), ("B1", b)), "2": (("B2", a), ("C", b))}[kind]
            by_r[r].append(e)
            by_c[c].append(e)
        n = min(len(rows), len(cols))
        for group, count in ((by_r, len(rows)), (by_c, len(cols))):
            for key, g in group.items():                                 # the pair left out is an e pair: every L and H row is needed
                self.p.add(g, 1, -np.inf if count > n or (skip and key[0] in ("B2", "C")) else 1, 1)
        every = [e for g in by_r.values() for e in g]
        if len(by_r) < n - skip or len(by_c) < n - skip or any(z not in by_r for z in rows if z[0] == "A" and len(rows) == n) or any(z not in by_c for z in cols if z[0] == "B1" and len(cols) == n):
            self.bad = name
        if every:
            self.p.add(every, 1, n - skip, n)

    def plain(self, cells, ty, skip):
        by_r, by_c = defaultdict(list), defaultdict(list)
        for (a, b), v in cells.items():
            if v:
                e = self.use(v, (ty, "m", a, b))
                by_r[a].append(e)
                by_c[b].append(e)
        for g in [*by_r.values(), *by_c.values()]:
            self.p.add(g, 1, -np.inf, 1)
        rows, cols = {a for a, _ in cells}, {b for _, b in cells}
        n = min(len(rows), len(cols)) - skip
        every = [e for g in by_r.values() for e in g]
        if len(every) < n:
            self.bad = ty
        if every:
            self.p.add(every, 1, n, np.inf)


def solve(b, seconds, rounds=2000):
    """(status, on, |v|^2) with the unbroken group = Standard Model x SU(2)_R x U(1)_X, or the reason."""
    if hasattr(b, "bad"):
        return f"impossible: no entries for {b.bad}", None, None
    t, t0, st = b.t, time.time(), b.t.st
    for _ in range(rounds):
        r = b.p.solve(max(5, seconds - (time.time() - t0)))
        if r.x is None:
            return ("impossible" if r.status == 2 else "time"), None, None
        on = [i for i, v in enumerate(b.s) if r.x[v] > 0.5]
        a = t.c.a[[t.c.top[t.keys[i]] for i in on]]
        left = t.c.rk - 5 - np.linalg.matrix_rank(a, 1e-8)
        roots = [x for x in np.flatnonzero(np.abs(t.c.rootsf @ a.T).max(1) < 1e-6)] if len(on) else []
        if hasattr(b, "off"):
            bad, count = b.clash(on)
            b.count = len(on), count
            if bad:
                x, plus, minus = set(on), set(), set()
                for i in bad:
                    plus.add(b.s[i])
                    for c in b.off[i]:
                        (minus if set(c) <= x else plus).add(b.term(frozenset(c)))
                b.p.add([*minus, *plus], [*[-1] * len(minus), *[1] * len(plus)], 1 - len(minus), np.inf)
                b.cuts = getattr(b, "cuts", 0) + 1
                if b.cuts % 10 == 1:
                    print("   clash", bad, "on", len(on), "equations of fields that are off", count, round(time.time() - t0), "s", flush=True)
                if time.time() - t0 > seconds:
                    return "time", None, None
                continue
        if hasattr(b, "eq"):
            n, m, off, g = b.dimension(on)
            bad = b.blocks(on)
            if bad:
                x = set(on)
                new = [b.on[frozenset(c)] for c in b.wt if not set(c) <= x]
                for q in bad:
                    b.p.add([*{b.on[frozenset(b.wt[a])] for a in q}, *new], [*[-1] * len({b.on[frozenset(b.wt[a])] for a in q}), *[1] * len(new)], 1 - len({b.on[frozenset(b.wt[a])] for a in q}), np.inf)
                b.cuts = getattr(b, "cuts", 0) + 1
                if b.cuts % 10 == 1:
                    print("   blocks", [len(q) for q in bad], "on", n, "terms on", sum(set(c) <= x for c in b.wt), "count", n - m - off - g, round(time.time() - t0), "s", flush=True)
                if time.time() - t0 > seconds:
                    return "time", None, None
                continue
            if n - m - off < g:                                          # another set: at least one field changes
                print("   cut", n, m, off, g, round(time.time() - t0), "s", flush=True)
                x = set(on)
                b.p.add(b.s, [-1 if i in x else 1 for i in range(len(b.s))], 1 - n, np.inf)
                continue
        if not left and len(roots) == st.keep:
            return "found", on, [float(r.x[b.y[i]]) * VMAX**2 for i in on]
        if left:                                                         # one more field outside the span
            q = np.linalg.svd(a)[2][np.linalg.matrix_rank(a, 1e-8):]
            allq = t.c.a[[t.c.top[z] for z in t.keys]] @ q.T
            pick = [i for i in range(len(t.keys)) if abs(allq[i]).max() > 1e-6]
            b.p.add([b.s[i] for i in pick], 1, 1, np.inf)
        else:
            x = next(x for x in roots if not np.allclose(np.abs(st.r[x]), np.abs(st.r[st.rho[t.y["rho"]]])) and not st.is_sm[x])
            pick = [i for i, z in enumerate(t.keys) if abs(t.c.rootsf[x] @ t.c.a[t.c.top[z]]) > 1e-6]
            b.p.add([b.s[i] for i in pick], 1, 1, np.inf)
    return "rounds used up", None, None


def report(b, on):
    """Effective orders and singlets of the set, computed again without the programme."""
    con, x = b.t.con, set(on)
    out = {}
    for ty, m in b.mass.items():
        rows, cols = sorted({a for a, _ in m}), sorted({c for _, c in m})
        for tag in ("step 1", "with chi"):
            a = np.full((len(rows), len(cols)), np.inf)
            for (r, c), v in m.items():
                for _, k, chi, s in v:
                    if s <= x and (tag == "with chi" or not chi):
                        a[rows.index(r), cols.index(c)] = min(a[rows.index(r), cols.index(c)], k)
            out[f"{ty}, {tag}"] = fo.minors(a)
            if len(out[f"{ty}, {tag}"]) < min(a.shape):
                out[f"{ty}, {tag}"].append(None)
    assert con
    return out


def main(wide2, ceiling, line, out, km, ky, mu, deg, low, seconds, what="Q,u,d,e,L,up,down,lepton,mu,F,8,3,6", h=None, hd=None):
    y = json.load(open(ceiling))[int(line)]
    km, ky, mu, deg, low = int(km), int(ky), int(mu), int(deg), int(low)
    t = Task(wide2, y, max(km, ky, mu - 1, deg))
    con = t.con
    if h:
        hs = [tuple(int(a) for a in h.split("."))]
    else:
        hs = [z for z in con.by["H"] if any((t.x[z] + t.x[q] + t.x[u]) % t.p == 0 and ce.ce_cubic(con, q, u, z) for q in con.by["Q"] for u in con.by["u"])]
    print(y["name"], "rho", y["rho"], y["symmetry"], "N", y["net N"], "invariant", len(t.keys), "chi", len(t.chi), "cubic H_u", hs, flush=True)
    for a in hs:
        for b in [tuple(int(v) for v in hd.split("."))] if hd else [z for z in con.by["L"] if (t.x[z] + t.x[a]) % t.p == 0]:
            t0 = time.time()
            p = Build(t, a, b, km, ky, mu, deg, low, set(what.split(",")))
            s, on, v2 = solve(p, float(seconds))
            r = {"name": y["name"], "rho": y["rho"], "line": int(line), "symmetry": y["symmetry"], "net N": y["net N"], "H_u": a, "H_d": b, "KM KY MU DEG LOW": [km, ky, mu, deg, low], "what": what, "result": s, "seconds": round(time.time() - t0), "size": len(p.p.lo), "terms of W": len(p.wt)}
            if on and hasattr(p, "off"):
                r["fields on, equations of fields that are off"] = p.count
            if on and hasattr(p, "eq"):
                r["n, rank of W, off, rank of charges"] = p.dimension(on)
            if on:
                r |= {"set": [t.keys[i] for i in on], "|v|^2": v2, "orders": report(p, on), "chi": y["chi"], "phases": {str(k): v for k, v in t.x.items()}}
            print({k: v for k, v in r.items() if k not in ("set", "|v|^2", "chi", "phases", "what", "name", "symmetry")}, len(on or []), "vevs", flush=True)
            old = json.loads(Path(out).read_text()) if Path(out).exists() else []
            Path(out).write_text(json.dumps([*old, r], default=int, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
    assert itertools
