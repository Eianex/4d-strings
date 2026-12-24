"""Vacua of the three-family Z3 x Z6 models with Standard Model singlets (task z3xz6-yukawas).

A = set of neutral components with a vev. Labels (z3xz6_labels.py) turn every selection rule into
sums in one abelian group, so the terms made of A are integer points.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODE KEY [ARGS]
"""

import itertools
import json
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import scipy.sparse as ss
import z3xz6_check_orders as zo
import z3xz6_labels as lb
import z3xz6_yukawas as yk
from scipy.optimize import Bounds, LinearConstraint, milp

RNG = np.random.default_rng(7)
M1, M2 = RNG.integers(-(2**62), 2**62, 14), RNG.integers(-(2**62), 2**62, 16)


class Monomials:
    """Lattice-allowed monomials in the neutral fields, times given fields, by degree."""

    def __init__(self, model, half=3, ids=None):
        self.m, self.lab = model, lb.Labels(model.f)
        self.ids = np.array(model.s if ids is None else ids)
        self.mod = np.array([a or 1 for a in self.lab.mods])
        assert all(self.lab.mods)
        self.lev = {0: (np.zeros((1, 14), int), np.zeros((1, len(self.mod)), int),
                        np.zeros((1, 0), int), np.zeros((1, 3), int))}
        n = len(self.ids)
        f, t, r = self.lab.free[self.ids], self.lab.tors[self.ids], self.lab.r[self.ids]
        for k in range(1, half + 1):
            f0, t0, i0, r0 = self.lev[k - 1]
            last = i0[:, -1] if k > 1 else np.zeros(len(i0), int)
            reps = n - last
            base = np.repeat(np.arange(len(i0)), reps)
            new = np.repeat(last, reps) + np.arange(len(base)) - np.repeat(
                np.cumsum(reps) - reps, reps)
            self.lev[k] = (f0[base] + f[new], (t0[base] + t[new]) % self.mod,
                           np.column_stack([i0[base], new]).astype(np.int16), r0[base] + r[new])
        self.key = {}
        with np.errstate(over="ignore"):
            for k, (f1, t1, _, _) in self.lev.items():
                h = f1 @ M1 + t1 @ M2[: len(self.mod)]
                o = np.argsort(h, kind="stable")
                self.key[k] = h[o], o

    def find(self, extra, k):
        """Sorted index rows (positions in ids) of the k neutral fields that complete `extra`."""
        extra = list(extra)
        fe = self.lab.free[extra].sum(0)
        te = self.lab.tors[extra].sum(0)
        re = self.lab.r[extra].sum(0)
        a, b = k // 2, k - k // 2
        fa, ta, ia, ra = self.lev[a]
        _, _, ib, rb = self.lev[b]
        hb, ob = self.key[b]
        with np.errstate(over="ignore"):
            want = (-(fe + fa)) @ M1 + ((self.lab.wt - te - ta) % self.mod) @ M2[: len(self.mod)]
        lo, hi = np.searchsorted(hb, want), np.searchsorted(hb, want, "right")
        c = hi - lo
        if not c.any():
            return np.zeros((0, k), np.int16)
        w = np.repeat(np.arange(len(ia)), c)
        j = ob[np.repeat(lo, c) + np.arange(len(w)) - np.repeat(np.cumsum(c) - c, c)]
        ok = (re + ra[w] + rb[j] >= 3).all(1)
        out = np.sort(np.column_stack([ia[w[ok]], ib[j[ok]]]), 1)
        return np.unique(out, axis=0)


def supports(rows):
    """Minimal supports (frozensets) of index rows."""
    s = sorted({frozenset(r) for r in rows.tolist()}, key=len)
    return least(s)


def least(sets):
    out = []
    for x in sorted(set(sets), key=len):
        if not any(y <= x for y in out):
            out.append(x)
    return out


def flat_clauses(mo, kmax):
    """Minimal sets of vevs that switch on W or a derivative of W (degree of the term <= kmax)."""
    bad, count = set(), {}
    for k in range(3, kmax + 1):
        rows = mo.find((), k)
        count[k] = len(rows)
        for r in rows.tolist():
            c = Counter(r)
            one = [i for i, n in c.items() if n == 1]
            s = frozenset(c)
            if one:
                bad.update(s - {i} for i in one)
            else:
                bad.add(s)
        bad = set(least(bad))
    return sorted(map(sorted, bad)), count


TYPES = {"D d": ("D", "d"), "Hu L": ("Hu+", "L-"), "E e": ("E", "e")}


def fractional(m):
    """{name: (rows, columns)} of the pairs with fractional charge, and the weak triplet."""
    t = m.t
    return {"T3": (t[1, 0, 0, -1], t[-1, 0, 0, 1]), "D0": (t[0, 0, 1, 0], t[0, 0, -1, 0]),
            "S1": (t[0, 0, 0, 3], t[0, 0, 0, -3])}


def mass_tables(mo, kmax, rule=True):
    """{name: (shape, {(i, j): minimal supports of the terms with <= kmax vevs})}."""
    m, out, g = mo.m, {}, mo.m.sets()
    pairs = {n: (g[a], g[b]) for n, (a, b) in TYPES.items()} | fractional(m)
    for n, (a, b) in pairs.items():
        ent = {}
        for (i, u), (j, v) in itertools.product(enumerate(a), enumerate(b)):
            sup = []
            for k in range(1, kmax + 1):
                rows = mo.find((u, v), k)
                for r in rows.tolist():
                    s = frozenset(r)
                    if any(y <= s for y in sup):
                        continue
                    if rule and not present(mo, (u, v), r):
                        continue
                    sup.append(s)
            if sup:
                ent[i, j] = least(sup)
        out[n] = (len(a), len(b)), ent
    return out


def present(mo, extra, r):
    idx = (*extra, *(int(mo.ids[i]) for i in r))
    return mo.m.f.allowed(idx) and zo.invariant(mo.m.f, idx)


class Program:
    """Mixed-integer program for A: no term of W or dW, D = 0, masses by matching."""

    def __init__(self, mo, bad, tables, need, big=300.0, eps=0.02):
        self.mo, self.n = mo, len(mo.ids)
        self.tables, self.need = tables, need
        self.sup = {}
        for _, ent in tables.values():
            for ss_ in ent.values():
                for x in ss_:
                    self.sup.setdefault(x, len(self.sup))
        self.z = [(t, i, j) for t, (_, ent) in tables.items() for i, j in ent]
        n = self.n
        self.op = 2 * n
        self.oz = self.op + len(self.sup)
        self.size = self.oz + len(self.z)
        self.rows = []
        for b in bad:
            self.add({i: 1 for i in b}, -np.inf, len(b) - 1)
        pos = {f: i for i, f in enumerate(mo.ids.tolist())}
        for i, j in mo.m.x.clash:
            if i in pos and j in pos:
                self.add({pos[i]: 1, pos[j]: 1}, -np.inf, 1)
        q, t = mo.m.x.system(mo.ids.tolist())
        for r, v in zip(q, t, strict=True):
            self.add({n + i: x for i, x in enumerate(r) if abs(x) > 1e-12}, v, v)
        for i in range(n):
            self.add({n + i: 1, i: -big}, -np.inf, 0)
            self.add({n + i: 1, i: -eps}, 0, np.inf)
        for x, k in self.sup.items():
            for i in x:
                self.add({self.op + k: 1, i: -1}, -np.inf, 0)
        by = defaultdict(list)
        for c, (t, i, j) in enumerate(self.z):
            self.add({self.oz + c: 1} | {self.op + self.sup[x]: -1 for x in tables[t][1][i, j]},
                     -np.inf, 0)
            by[t, "r", i].append(c)
            by[t, "r" if t == "D0" else "c", j].append(c)
        for v in by.values():
            self.add({self.oz + c: 1 for c in v}, -np.inf, 1)
        self.of = {t: [self.oz + c for c, z in enumerate(self.z) if z[0] == t] for t in tables}
        for t, k in need.items():
            self.add({c: 1 for c in self.of[t]}, k, np.inf)

    def add(self, row, lo, hi):
        self.rows.append((row, lo, hi))

    def solve(self, goal, limit=120, gap=0.0):
        """goal: {variable: weight} to maximise. Returns (status text, set, value, bound)."""
        data, ri, ci, lo, hi = [], [], [], [], []
        for k, (row, a, b) in enumerate(self.rows):
            for c, v in row.items():
                ri.append(k), ci.append(c), data.append(v)
            lo.append(a), hi.append(b)
        a = ss.csr_matrix((data, (ri, ci)), (len(self.rows), self.size))
        c = np.zeros(self.size)
        for i, v in goal.items():
            c[i] = -v
        ub = np.ones(self.size)
        ub[self.n: 2 * self.n] = np.inf
        integ = np.zeros(self.size)
        integ[: self.n] = 1
        integ[self.oz:] = 1
        r = milp(c, constraints=LinearConstraint(a, lo, hi), integrality=integ,
                 bounds=Bounds(np.zeros(self.size), ub),
                 options={"time_limit": limit, "mip_rel_gap": gap})
        if r.x is None:
            return r.message, None, None, None
        on = [i for i in range(self.n) if r.x[i] > 0.5]
        return r.message, on, -r.fun, -r.mip_dual_bound if r.mip_dual_bound is not None else None

    def ranks(self, on):
        import networkx as nx

        a, out = set(on), {}
        for t, (sh, ent) in self.tables.items():
            g = nx.Graph()
            for (i, j), s in ent.items():
                if any(x <= a for x in s):
                    g.add_edge(("r", i), ("r" if t == "D0" else "c", j))
            out[t] = len(nx.max_weight_matching(g, maxcardinality=True)), min(sh)
        return out


def doublet_table(mo, tab):
    """D0 columns renamed by the copy of the doublet they belong to (antisymmetric matrix)."""
    a, b = fractional(mo.m)["D0"]
    of = {}
    for t in zo.lowering(mo.m.f):
        of.update({i: j for i, j in t.items() if i in b and j in a})
        of.update({j: i for i, j in t.items() if j in b and i in a})
    col = [a.index(of[j]) for j in b]
    sh, ent = tab["D0"]
    new = defaultdict(set)
    for (i, j), s in ent.items():
        if i != col[j]:
            new[min(i, col[j]), max(i, col[j])] |= set(s)
    tab["D0"] = (sh[0] // 2, sh[0] // 2), {k: least(v) for k, v in new.items()}
    return tab


def first(key, kw=7, km=3, limit=100):
    t0, m = time.time(), yk.Model(key)
    mo = Monomials(m, (max(int(kw), int(km)) + 1) // 2)
    bad, _ = flat_clauses(mo, int(kw))
    tab = doublet_table(mo, mass_tables(mo, int(km)))
    p = Program(mo, bad, tab, {})
    print(key, "clauses", len(bad), "supports", len(p.sup), {t: (s, len(e)) for t, (s, e) in tab.items()},
          round(time.time() - t0), "s", flush=True)
    for name, goal in (("size", {i: 1 for i in range(p.n)}),
                       *((t, {c: 1 for c in p.of[t]}) for t in tab),
                       ("sum", {c: 1 for t in tab for c in p.of[t]})):
        msg, on, v, bound = p.solve(goal, float(limit))
        print(name, msg[:60], "value", v, "bound", bound, "|A|", on and len(on),
              on and p.ranks(on), on and np.linalg.matrix_rank(mo.lab.free[mo.ids[on]]), on,
              round(time.time() - t0), "s", flush=True)


def count(key, kmax=7):
    t0, kmax = time.time(), int(kmax)
    m = yk.Model(key)
    mo = Monomials(m, (kmax + 1) // 2)
    print(key, "neutral", len(mo.ids), {k: len(v[2]) for k, v in mo.lev.items()}, round(time.time() - t0))
    for k in range(3, kmax + 1):
        b, c = flat_clauses(mo, k)
        print("degree", k, c, "minimal sets", len(b), Counter(map(len, b)), round(time.time() - t0),
              flush=True)


if __name__ == "__main__":
    {"count": count, "first": first}[sys.argv[1]](*sys.argv[2:])
