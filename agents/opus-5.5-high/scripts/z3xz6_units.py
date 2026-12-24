"""Vacuum programme on gauge multiplets: hidden doublets with any alignment (task z3xz6-yukawas).

z3xz6_vacua.higgs lets each component be on or off, which is exact only if all hidden doublets point
along one of two orthogonal directions. Here the unknowns are the multiplets, and for each pair of
doublets whether they are parallel. Conditions, all necessary:
  D = 0 of the U(1)s; of the hidden SU(2): no direction carries more than half of the doublet vevs;
  F: no equation with one leading term (a product of two parallel doublets is zero; two terms in the
  equation of a doublet need parallel doublets; terms with four or more doublets count as possible
  partners only); mode R2: no term of W with <= KW fields made of vevs;
  one light Higgs pair by a zero block; masses with <= KM vevs, by matching (an upper bound).
Run: PYTHONPATH=SCRIPTS python FILE KEY WHICH [KW KM MODE LIMIT NEED HIGGS TOP]
"""

import itertools
import sys
import time
from collections import defaultdict

import numpy as np
import scipy.sparse as ss
import z3xz6_check_orders as zo
import z3xz6_vacua as vc
from scipy.optimize import Bounds, LinearConstraint, milp


class Units:
    def __init__(self, e, kw, km, mode="weak", higgs=True, kh=99, clash_big=300.0, eps=0.02):
        self.e, self.mode, self.kh = e, mode, kh  # H H masses: only terms with <= kh vevs count
        n = len(e.ids)
        pos = {i: k for k, i in enumerate(e.ids)}
        self.unit, self.doub = {}, []
        for t in zo.lowering(e.m.f):
            for i, j in t.items():
                if i in pos and j in pos:
                    k = len(self.doub)
                    self.unit[pos[i]] = self.unit[pos[j]] = ("d", k)
                    self.doub.append((pos[i], pos[j]))
        for i in range(n):
            self.unit.setdefault(i, ("s", i))
        self.names = sorted(set(self.unit.values()))
        self.var, self.kind, self.rows = {}, [], []
        self.big, self.eps = clash_big, eps
        for u in self.names:
            self.new(u, 1)
        for u in self.names:
            self.new(("x", u), 0)
        self.flat()
        self.forces(kw)
        self.masses(km, higgs)

    def new(self, name, integer, ub=None):
        self.var[name] = len(self.kind)
        self.kind.append((integer, 1.0 if integer else np.inf if ub is None else ub))
        return self.var[name]

    def add(self, row, lo, hi):
        r = defaultdict(float)
        for k, v in row:
            r[k] += v
        self.rows.append((dict(r), lo, hi))

    def np_(self, k, ell):
        return self.var["np", min(k, ell), max(k, ell)]

    def flat(self):
        e, v = self.e, self.var
        q = np.array([e.m.f.f[i].charge for i in e.ids], float)
        rep = np.array([q[[p for p, u in self.unit.items() if u == w]].mean(0) for w in self.names])
        t = e.m.x.t.astype(float)
        a = np.vstack([rep, t]).T / 432
        u, s, _ = np.linalg.svd(a, full_matrices=False)
        a = u[:, : int((s > 1e-8 * s[0]).sum())].T @ a
        self.charge = rep
        self.rank = np.linalg.matrix_rank(rep / 432, tol=1e-8)
        for r in a:
            self.add([(v["x", w], c) for w, c in zip(self.names, r, strict=False)], -r[-1], -r[-1])
        for w in self.names:
            self.add([(v["x", w], 1), (v[w], -self.big)], -np.inf, 0)
            self.add([(v["x", w], 1), (v[w], -self.eps)], 0, np.inf)
        d = range(len(self.doub))
        for k, m in itertools.combinations(d, 2):
            i = self.new(("np", k, m), 1)
            self.add([(i, 1), (v["d", k], -1)], -np.inf, 0)
            self.add([(i, 1), (v["d", m], -1)], -np.inf, 0)
        for k, m, p in itertools.permutations(d, 3):
            if k < p:
                self.add(
                    [
                        (self.np_(k, p), 1),
                        (self.np_(k, m), -1),
                        (self.np_(m, p), -1),
                        (v["d", m], 1),
                    ],
                    -np.inf,
                    1,
                )
        for k in d:
            row = [(v["x", ("d", k)], 1), (v["d", k], self.big)]
            for m in d:
                row.append((v["x", ("d", m)], -0.5))
                if m != k:
                    y = self.new(("y", k, m), 0)
                    self.add(
                        [(y, 1), (v["x", ("d", m)], -1), (self.np_(k, m), self.big)], 0, np.inf
                    )
                    row.append((y, 1))
            self.add(row, -np.inf, self.big)

    def keys(self, rows):
        """{(singlets, doublets)} of component monomials."""
        out = set()
        for r in rows:
            u = [self.unit[i] for i in r]
            out.add(
                (
                    tuple(sorted(i for t, i in u if t == "s")),
                    tuple(sorted(k for t, k in u if t == "d")),
                )
            )
        return out

    def product(self, lits):
        """Variable that is 1 exactly when all the given 0-1 variables are 1."""
        lits = frozenset(lits)
        if len(lits) == 1:
            return next(iter(lits))
        if ("and", lits) not in self.var:
            v = self.new(("and", lits), 1)
            for a in lits:
                self.add([(v, 1), (a, -1)], -np.inf, 0)
            self.add([(v, 1), *((a, -1) for a in lits)], 1 - len(lits), np.inf)
        return self.var["and", lits]

    def forces(self, kw):
        e, v = self.e, self.var
        self.w = defaultdict(set)
        for d in range(3, kw + 1):
            rows = [r for r in e.mo.find((), d).tolist() if vc.present(e.mo, (), r)]
            self.w[d] = self.keys(rows)
        terms = defaultdict(set)
        for d, ks in self.w.items():
            for s, t in ks:
                for i in set(s):
                    x = list(s)
                    x.remove(i)
                    terms["s", i].add((tuple(x), t, d - 1))
                for k in set(t):
                    x = list(t)
                    x.remove(k)
                    terms["d", k].add((s, tuple(x), d - 1))
                if self.mode == "R2" and len(t) < 4:
                    lit = {v["s", i] for i in s} | {v["d", k] for k in t}
                    self.add([(a, 1) for a in lit], -np.inf, len(lit) - 1)
        self.terms, self.mark = terms, {}
        for u, ts in terms.items():
            self.mark[u] = set()  # rows that state the condition on this equation
            lst = []
            for s, t, d in ts:
                lit = {v["s", i] for i in s}
                sure = True
                if u[0] == "s":
                    if len(t) == 2:
                        if t[0] == t[1]:
                            continue
                        lit.add(self.np_(*t))
                    elif t:
                        lit |= {v["d", k] for k in t}
                        sure = False
                else:
                    lit |= {v["d", k] for k in t}
                    sure = len(t) == 1
                if lit:
                    lst.append((self.product(lit), d, sure, t))
            for a, (w, d, sure, _) in enumerate(lst):
                if not sure:
                    continue
                near = {x for b, (x, g, _, _) in enumerate(lst) if b != a and g <= d + 1}
                if w not in near:
                    self.mark[u].add(len(self.rows))
                    self.add([(w, 1), *((x, -1) for x in near)], -np.inf, 0)
            if u[0] == "d":
                for (w, d, s1, t), (x, g, s2, r) in itertools.combinations(lst, 2):
                    if s1 and s2 and t != r and abs(d - g) < 2:
                        rest = {y for y, h, _, _ in lst if h <= min(d, g) + 1} - {w, x}
                        self.mark[u].add(len(self.rows))
                        self.add(
                            [(w, 1), (x, 1), (self.np_(t[0], r[0]), 1), *((y, -1) for y in rest)],
                            -np.inf,
                            2,
                        )

    def masses(self, km, higgs=True):
        e, v = self.e, self.var
        self.of, self.entry = {}, defaultdict(list)
        f = e.m.f
        hidden = {
            i
            for t in zo.lowering(f)
            for p in t.items()
            for i in p
            if f.f[p[0]].lab == f.f[p[1]].lab
        }
        g = e.m.sets()
        pairs = {n: (g[a], g[b]) for n, (a, b) in vc.TYPES.items()} | vc.fractional(e.m)
        by, lits = defaultdict(list), {}
        for t, (rows, cols) in pairs.items():
            low, early = {}, {}
            if t == "D0":
                up = {}
                for m in zo.lowering(f):
                    up.update({j: rows.index(i) for i, j in m.items() if i in rows and j in cols})
                    up.update({i: rows.index(j) for i, j in m.items() if j in rows and i in cols})
            for (i, a), (j, b) in itertools.product(enumerate(rows), enumerate(cols)):
                sup, soon = set(), set()
                for k in range(1, km + 1):
                    for r in e.mo.find((a, b), k).tolist():
                        lit = {v[self.unit[p]] for p in r}
                        d = sorted(self.unit[p][1] for p in r if self.unit[p][0] == "d")
                        if len(d) == 2 and a not in hidden and b not in hidden:
                            if d[0] == d[1]:
                                continue
                            lit = {v[self.unit[p]] for p in r if self.unit[p][0] == "s"} | {
                                self.np_(*d)
                            }
                        lit = frozenset(lit)
                        if any(x <= lit for x in sup) or not vc.present(e.mo, (a, b), r):
                            continue
                        sup.add(lit)
                        if k <= self.kh:
                            soon.add(lit)
                if sup:
                    if t == "Hu L" and i in e.hu:
                        early[i, j] = soon
                    if t == "D0":
                        c = up[b]
                        if c == i:
                            continue
                        low.setdefault((min(i, c), max(i, c)), set()).update(sup)
                    else:
                        low[i, j] = sup
            for (i, j), sup in low.items():
                name, r, c = t, i, j
                if t == "Hu L":
                    name = "H H" if i in e.hu else "h l"
                    if (i in e.hu) != (j in e.hd):
                        raise AssertionError
                    self.entry[i, j] = vc.least(sup)
                z = self.new(("z", t, i, j), 1)
                row = [(z, 1)]
                for x in vc.least(early.get((i, j), sup)):
                    if x not in lits:
                        lits[x] = self.new(("p", x), 0, 1.0)
                        for y in x:
                            self.add([(lits[x], 1), (y, -1)], -np.inf, 0)
                    row.append((lits[x], -1))
                self.add(row, -np.inf, 0)
                self.of.setdefault(name, []).append(z)
                by[t, "r", r].append(z)
                by[t, "r" if t == "D0" else "c", c].append(z)
        for z in by.values():
            self.add([(x, 1) for x in z], -np.inf, 1)
        if not higgs:
            return
        # one light Higgs pair: zero block with |u| + |v| = n + 1
        n = len(e.hu)
        a = {i: self.new(("u", i), 1) for i in e.hu}
        b = {j: self.new(("v", j), 1) for j in e.hd}
        self.add([(x, 1) for x in [*a.values(), *b.values()]], n + 1, n + 1)
        for (i, j), sup in self.entry.items():
            if i in a:
                for x in sup:
                    self.add([(a[i], 1), (b[j], 1), *((y, 1) for y in x)], -np.inf, len(x) + 1)
        self.add([(z, 1) for z in self.of["H H"]], n - 1, n - 1)

    def top(self, h):
        """The light H_u contains the copy h: in the zero block and out of the matching."""
        self.add([(self.var["u", h], 1)], 1, 1)
        z = [(i, 1) for n, i in self.var.items() if n[:3] == ("z", "Hu L", h)]
        self.add(z, 0, 0)

    def solve(self, need="", limit=300):
        rows = list(self.rows)
        for x in filter(None, need.split(";")):
            t, k = x.split("=")
            z = [y for ys in self.of.values() for y in ys] if t == "all" else self.of.get(t, [])
            rows.append(({y: 1 for y in z}, int(k), np.inf))
        ri = [k for k, (r, _, _) in enumerate(rows) for _ in r]
        ci = [c for r, _, _ in rows for c in r]
        da = [x for r, _, _ in rows for x in r.values()]
        m = ss.csr_matrix((da, (ri, ci)), (len(rows), len(self.kind)))
        c = np.zeros(len(self.kind))
        for z in self.of.values():
            c[z] = -1
        r = milp(
            c,
            constraints=LinearConstraint(m, [x[1] for x in rows], [x[2] for x in rows]),
            integrality=[k for k, _ in self.kind],
            bounds=Bounds(np.zeros(len(self.kind)), [u for _, u in self.kind]),
            options={"time_limit": limit},
        )
        if r.x is None:
            return r.message, None
        on = [u for u in self.names if r.x[self.var[u]] > 0.5]
        npar = [k[1:] for k, i in self.var.items() if k[0] == "np" and r.x[i] > 0.5]
        got = {t: int(round(sum(r.x[z] for z in zs))) for t, zs in self.of.items()}
        return r.message, (on, npar, got, -r.fun, -(r.mip_dual_bound or 0))

    def positions(self, on):
        return sorted(p for p, u in self.unit.items() if u in set(on))

    def leading(self, on):
        """F equations with their terms made of vevs."""
        s = set(on)
        out = {}
        for u, ts in self.terms.items():
            r = [
                t
                for t in ts
                if all(("s", i) in s for i in t[0]) and all(("d", k) in s for k in t[1])
            ]
            if r:
                out[u] = sorted(r, key=lambda t: t[2])
        return out


def main(key, which, kw=8, km=8, mode="R2", limit=300, need="", higgs=1, top=""):
    t0, (c, par) = time.time(), vc.parities(key)
    e = vc.Even(c, par[int(which)], int(kw), 1)
    e.mo = vc.Monomials(e.m, (max(int(kw), int(km)) + 1) // 2, e.ids)
    p = Units(e, int(kw), int(km), mode, bool(int(higgs)))
    if top:
        p.top(int(top))
    print(
        key,
        which,
        mode,
        "units",
        len(p.names),
        "doublets",
        p.doub,
        "charge rank",
        p.rank,
        "variables",
        len(p.kind),
        "rows",
        len(p.rows),
        {t: len(z) for t, z in p.of.items()},
        round(time.time() - t0),
        "s",
        flush=True,
    )
    while True:
        msg, r = p.solve(need, float(limit))
        print(
            msg[-45:], r, "of", sum(e.full.values()) - 1, round(time.time() - t0), "s", flush=True
        )
        if r is None:
            return
        for u, t in p.leading(r[0]).items():
            print("  F", u, "on" if u in r[0] else "off", t[:6], len(t))
        q = p.charge / 432
        sel = [p.names.index(u) for u in r[0]]
        if np.linalg.matrix_rank(q[sel], tol=1e-8) == p.rank:
            print("  positions", p.positions(r[0]), flush=True)
            return
        _, s, vh = np.linalg.svd(q[sel])
        null = vh[int((s > 1e-8).sum()) :]
        null = null[np.abs(q @ null.T).max(0) > 1e-8]
        off = [u for u, x in zip(p.names, q, strict=True) if np.abs(null @ x).max() > 1e-8]
        print("  a force is left; one of", len(off), "fields must be on")
        p.add([(p.var[u], 1) for u in off], 1, np.inf)


def core(key, which, need, kw=8, km=8, higgs=0):
    """A minimal set of F equations that already excludes `need`, with D = 0 (mode weak)."""
    t0, (c, par) = time.time(), vc.parities(key)
    e = vc.Even(c, par[int(which)], int(kw), 1)
    e.mo = vc.Monomials(e.m, (max(int(kw), int(km)) + 1) // 2, e.ids)
    p = Units(e, int(kw), int(km), "weak", bool(int(higgs)))
    full = p.rows

    def possible(us):
        off = set().union(*(k for u, k in p.mark.items() if u not in us))
        p.rows = [r for k, r in enumerate(full) if k not in off]
        msg, r = p.solve(need, 60)
        if r is None and "Infeasible" not in msg:
            raise RuntimeError(msg)
        return r is not None

    us = set(p.mark)
    print(
        key,
        which,
        need,
        "no F equation: possible",
        possible(set()),
        "| all: possible",
        possible(us),
        round(time.time() - t0),
        "s",
        flush=True,
    )
    if possible(us):
        return
    for u in list(us):
        if not possible(us - {u}):
            us.discard(u)
    for u in sorted(us):
        print(
            "  F", u, sorted({(s, t, d) for s, t, d in p.terms[u]}, key=lambda x: x[2]), flush=True
        )
    print(round(time.time() - t0), "s")


if __name__ == "__main__":
    if sys.argv[1] == "core":
        core(*sys.argv[2:])
    else:
        main(*sys.argv[1:])
