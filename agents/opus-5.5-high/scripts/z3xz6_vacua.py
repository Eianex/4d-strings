"""Vacua of the three-family Z3 x Z6 models with Standard Model singlets (task z3xz6-yukawas).

A = set of neutral components with a vev. Labels (z3xz6_labels.py) turn every selection rule into
sums in one abelian group, so the terms made of A are integer points.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE MODE KEY [ARGS]
"""

import itertools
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
        self.lev = {
            0: (
                np.zeros((1, 14), int),
                np.zeros((1, len(self.mod)), int),
                np.zeros((1, 0), int),
                np.zeros((1, 3), int),
            )
        }
        n = len(self.ids)
        f, t, r = self.lab.free[self.ids], self.lab.tors[self.ids], self.lab.r[self.ids]
        for k in range(1, half + 1):
            f0, t0, i0, r0 = self.lev[k - 1]
            last = i0[:, -1] if k > 1 else np.zeros(len(i0), int)
            reps = n - last
            base = np.repeat(np.arange(len(i0)), reps)
            new = (
                np.repeat(last, reps)
                + np.arange(len(base))
                - np.repeat(np.cumsum(reps) - reps, reps)
            )
            self.lev[k] = (
                f0[base] + f[new],
                (t0[base] + t[new]) % self.mod,
                np.column_stack([i0[base], new]).astype(np.int16),
                r0[base] + r[new],
            )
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
    return {
        "T3": (t[1, 0, 0, -1], t[-1, 0, 0, 1]),
        "D0": (t[0, 0, 1, 0], t[0, 0, -1, 0]),
        "S1": (t[0, 0, 0, 3], t[0, 0, 0, -3]),
        "W3": (t.get((0, 0, 2, 0), []), t.get((0, 0, -2, 0), [])),
    } | ({"X": (t[1, 0, 1, 2], t[-1, 0, -1, -2])} if (1, 0, 1, 2) in t else {})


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

    def __init__(self, mo, bad, tables, need, big=300.0, eps=0.02, clash=True):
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
        self.rows, self.sup_f, self.eqs = [], {}, []
        for b in bad:
            self.add({i: 1 for i in b}, -np.inf, len(b) - 1)
        pos = {f: i for i, f in enumerate(mo.ids.tolist())}
        for i, j in mo.m.x.clash if clash else ():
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
            self.add(
                {self.oz + c: 1} | {self.op + self.sup[x]: -1 for x in tables[t][1][i, j]},
                -np.inf,
                0,
            )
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
        ub[self.n : 2 * self.n] = np.inf
        integ = np.zeros(self.size)
        integ[: self.n] = 1
        integ[self.oz :] = 1
        r = milp(
            c,
            constraints=LinearConstraint(a, lo, hi),
            integrality=integ,
            bounds=Bounds(np.zeros(self.size), ub),
            options={"time_limit": limit, "mip_rel_gap": gap},
        )
        if r.x is None:
            return r.message, None, None, None
        on = [i for i in range(self.n) if r.x[i] > 0.5]
        return r.message, on, -r.fun, -r.mip_dual_bound if r.mip_dual_bound is not None else None

    def light_higgs(self, tab):
        """Exactly one massless pair in the even H_u H_d block: zero block u x v, |u| + |v| = n + 1,
        for every support in `tab`, and rank n - 1."""
        (n, k), ent = tab
        assert n == k
        u = self.size
        self.size += 2 * n
        self.add({u + i: 1 for i in range(2 * n)}, n + 1, n + 1)
        for (i, j), sup in ent.items():
            for x in sup:
                self.add({a: 1 for a in x} | {u + i: 1, u + n + j: 1}, -np.inf, len(x) + 1)
        self.need_h = u

    def cancel(self, terms, count=False):
        """terms: {neutral field: [supports of the monomials of dW/dfield]}, W has no other terms.
        No F equation with exactly one term."""
        for sup in terms.values():
            w = []
            for x, _ in sup:
                if x not in self.sup_f:
                    self.sup_f[x] = self.size
                    self.size += 1
                    v = self.sup_f[x]
                    for a in x:
                        self.add({v: 1, a: -1}, -np.inf, 0)
                    self.add({v: 1} | {a: -1 for a in x}, 1 - len(x), np.inf)
                w.append(self.sup_f[x])
            # the partner has at most one field more: a balance that small vevs can satisfy
            deg = [len(m) for _, m in sup]
            for a, (v, d) in enumerate(zip(w, deg, strict=True)):
                near = {
                    k for b, (k, g) in enumerate(zip(w, deg, strict=True)) if b != a and g <= d + 1
                }
                if v not in near:
                    self.add({v: 1} | {k: -1 for k in near}, -np.inf, 0)
            if count:
                y = self.size
                self.size += 1
                self.eqs.append(y)
                for v in w:
                    self.add({v: 1, y: -1}, -np.inf, 0)
        if count:  # not more equations than free moduli of the D-flat set
            self.add({y: 1 for y in self.eqs} | {i: -1 for i in range(self.n)}, -np.inf, -10)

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


def parities(key):
    """[(character of order 2 as a Z_4 record, positions of its even neutral fields)]: no u d d,
    Q L d, L L e between light fields, D-flat, only hypercharge left, all pairs massive."""
    c, res = characters(key, "2")
    return c, [r for r in res[2] if not (r["udd"] or r["Q L d"] or r["L L e"])]


class Even:
    """One matter parity: even neutral fields, Higgs doublets and the mass tables among them."""

    def __init__(self, c, rec, kw, km):
        m = c.mo.m
        self.m, self.rec = m, rec
        x, _ = c.values(np.array(rec["chi"]), rec["n"])
        n, g = rec["n"], m.sets()
        self.phase = x
        self.ids = [int(c.mo.ids[i]) for i in rec["even"]]
        self.mo = Monomials(m, (max(kw, km) + 1) // 2, self.ids)
        q, u = rec["Q"][0], rec["u"][0]
        self.hu = [i for i, f in enumerate(g["Hu+"]) if (q + u + x[f]) % n == 0]
        ph = {int(x[g["Hu+"][i]]) for i in self.hu}
        self.hd = [j for j, f in enumerate(g["L-"]) if -x[f] % n in ph]
        self.bad, self.count = flat_clauses(self.mo, kw)
        tab = doublet_table(self.mo, mass_tables(self.mo, km))
        sh, ent = tab.pop("Hu L")
        odd = (
            [i for i in range(sh[0]) if i not in self.hu],
            [j for j in range(sh[1]) if j not in self.hd],
        )
        assert not any((i in self.hu) != (j in self.hd) for i, j in ent)
        self.tab = {
            "H H": (
                (len(self.hu), len(self.hd)),
                {
                    (self.hu.index(i), self.hd.index(j)): v
                    for (i, j), v in ent.items()
                    if i in self.hu
                },
            ),
            "h l": (
                (len(odd[0]), len(odd[1])),
                {
                    (odd[0].index(i), odd[1].index(j)): v
                    for (i, j), v in ent.items()
                    if i not in self.hu
                },
            ),
        } | tab
        self.full = {t: min(s) for t, (s, _) in self.tab.items()}


def derivatives(mo, kmax):
    """{position i: [(support, monomial)] of dW/dphi_i, degree of W <= kmax}."""
    out = defaultdict(list)
    for k in range(3, kmax + 1):
        for r in mo.find((), k).tolist():
            c = Counter(r)
            for i in c:
                x = list(r)
                x.remove(i)
                out[i].append((frozenset(x), tuple(x)))
    return out


def two_circuits(der, full, n):
    """All pairs of F equations with two terms each that fix the same ratio of monomials, as
    (supports on, other supports of the two equations)."""

    def can(x, i):
        return i not in x and not any(f <= x for f in full)

    g, terms = defaultdict(list), {}
    for i, t in der.items():
        t = sorted({(tuple(sorted(x)), m) for x, m in t if can(x, i)})
        terms[i] = {(frozenset(x), len(m)) for x, m in t}
        for (x, m), (y, k) in itertools.combinations(t, 2):
            u = frozenset(x) | frozenset(y)
            if can(u, i) and abs(len(m) - len(k)) < 2:
                d = np.bincount(m, minlength=n) - np.bincount(k, minlength=n)
                d = tuple((d // max(np.gcd.reduce(d), 1)).tolist())
                g[max(d, tuple(-a for a in d))].append(
                    (i, frozenset(x), frozenset(y), u, min(len(m), len(k)) + 1)
                )
    for v in g.values():
        for a, b in itertools.combinations(v, 2):
            u = a[3] | b[3]
            if a[0] != b[0] and can(u, a[0]) and can(u, b[0]):
                on = {a[1], a[2], b[1], b[2]}
                yield on, {x for t in (a, b) for x, d in terms[t[0]] if d <= t[4]} - on


def circuit(der, on):
    """(supports on, supports off) of a dependent set of F equations (outside A), or None. One with
    two terms fixes the ratio of two monomials: dependent ratios have no solution for generic
    coefficients. For equations with more terms: the terms of a set of k equations must span at
    least k independent ratios."""
    s, eq = set(on), []
    pos = {i: k for k, i in enumerate(on)}
    for i, sup in der.items():
        rows = {(x, m) for x, m in sup if x <= s}
        if i in s or not rows:
            continue
        low = min(len(m) for _, m in rows) + 1  # leading terms only
        rows = {(x, m) for x, m in rows if len(m) <= low}
        v = np.zeros((len(rows), len(on)), int)
        for r, (_, m) in enumerate(sorted(rows, key=lambda y: y[1])):
            for a in m:
                v[r, pos[a]] += 1
        eq.append(
            (
                v[1:] - v[0],
                [x for x, _ in rows],
                {x for x, m in sup if not x <= s and len(m) <= low},
            )
        )
    if not eq or _rank([t[0] for t in eq]) >= len(eq) and _greedy(eq) is None:
        return None
    bad = _greedy(eq) or list(range(len(eq)))
    return {x for k in bad for x in eq[k][1]}, {x for k in bad for x in eq[k][2]}


def _rank(d):
    return np.linalg.matrix_rank(np.vstack(d)) if d else 0


def _greedy(eq):
    """A minimal set of equations whose ratios have rank smaller than the number of equations."""
    for size in range(1, min(len(eq), 5) + 1):
        for t in itertools.combinations(range(len(eq)), size):
            if _rank([eq[k][0] for k in t]) < size:
                return list(t)
    return None


def higgs(key, which=0, kw=9, km=8, mode="strict", limit=200, want="", total=0):
    """Largest number of massive pairs with one light Higgs pair, D = 0, only hypercharge left and
    one condition on F, W up to degree kw:
    strict  no term of W or dW made of vevs;
    R       no term of W made of vevs; the F equations of the other fields have two or more terms
            of nearly equal degree, are independent and not more than the D-flat moduli;
    R2      as R, without the last two conditions, and both members of a hidden doublet may be on;
    weak    only: no F equation has a single leading term. Both members of a hidden doublet may be
            on. This is necessary for F = 0 with small vevs, whatever the coefficients."""
    t0, (c, par) = time.time(), parities(key)
    e = Even(c, par[int(which)], int(kw), int(km))
    print(
        key,
        "even",
        len(e.ids),
        "clauses",
        len(e.bad),
        {t: len(v[1]) for t, v in e.tab.items()},
        e.full,
        round(time.time() - t0),
        "s",
        flush=True,
    )
    strict = mode == "strict"
    p = Program(e.mo, e.bad if strict else [], e.tab, {}, clash=mode not in ("weak", "R2"))
    der = derivatives(e.mo, int(kw))
    if mode == "weak":
        p.cancel(der)
    if mode in ("R", "R2"):  # W = 0 on A, F of the fields outside solvable
        full = set()
        for k in range(3, int(kw) + 1):
            full.update(frozenset(r) for r in e.mo.find((), k).tolist())
        full = least(full)
        for x in full:
            p.add({i: 1 for i in x}, -np.inf, len(x) - 1)
        p.cancel(der, mode == "R")
        for a, b in two_circuits(der, full, len(e.ids)) if mode == "R" else ():
            p.add({p.sup_f[x]: 1 for x in a} | {p.sup_f[x]: -1 for x in b}, -np.inf, len(a) - 1)
    p.light_higgs(e.tab["H H"])
    p.add({v: 1 for v in p.of["H H"]}, 6, 6)
    for x in filter(None, want.split(";")):
        t, n = x.split("=")
        p.add({v: 1 for v in p.of[t]}, int(n), np.inf)
    if int(total):
        p.add({v: 1 for t in e.tab for v in p.of[t]}, int(total), np.inf)
    print("  supports", len(p.sup), "variables", p.size, "rows", len(p.rows), flush=True)
    while True:
        msg, on, v, bound = p.solve({v: 1 for t in e.tab for v in p.of[t]}, float(limit))
        print(
            "  ",
            msg[-60:],
            "value",
            v and round(v),
            "bound",
            bound and round(bound, 2),
            "of",
            sum(e.full.values()) - 1,
            "|A|",
            on and len(on),
            on and p.ranks(on),
            on,
            round(time.time() - t0),
            "s",
            flush=True,
        )
        if not on:
            return e, p, None
        if mode == "R" and (cut := circuit(der, on)):
            print("   circuit", len(cut[0]), len(cut[1]), flush=True)
            p.add(
                {p.sup_f[x]: 1 for x in cut[0]} | {p.sup_f[x]: -1 for x in cut[1] - cut[0]},
                -np.inf,
                len(cut[0]) - 1,
            )
            continue
        q = e.mo.lab.free[e.mo.ids]
        if np.linalg.matrix_rank(q[on]) == 10:
            return e, p, on
        # a force besides hypercharge is left: some field charged under it has to be on
        _, s, vt = np.linalg.svd(q[on].astype(float))
        null = vt[int((s > 1e-8).sum()) :]
        off = [i for i in range(len(q)) if np.abs(null @ q[i]).max() > 1e-6]
        p.add({i: 1 for i in off}, 1, np.inf)


def allon(key, km=9):
    """Rank of every mass matrix by order when all even neutral fields have a vev; W by degree."""
    t0, (c, par) = time.time(), parities(key)
    for r in par:
        e = Even(c, r, 10, 1)
        g = e.m.sets()
        print(
            key,
            "even",
            len(e.ids),
            "Hu",
            e.hu,
            "Hd",
            e.hd,
            "W by degree",
            e.count,
            round(time.time() - t0),
            "s",
        )
        for d in (3, 4, 5, 6):
            for m in e.mo.find((), d).tolist():
                print("   W", d, m, present(e.mo, (), m))
        import networkx as nx

        pairs = {n: (g[a], g[b]) for n, (a, b) in TYPES.items()} | fractional(e.m)
        for t, (a, b) in pairs.items():
            low = {}
            col = list(range(len(b)))
            if t == "D0":
                of = {}
                for q in zo.lowering(e.m.f):
                    of.update({i: j for i, j in q.items() if i in b and j in a})
                    of.update({j: i for i, j in q.items() if j in b and i in a})
                col = [a.index(of[j]) for j in b]
            for (i, u), (j, v) in itertools.product(enumerate(a), enumerate(b)):
                if t == "D0" and i == col[j]:
                    continue
                for k in range(1, int(km) + 1):
                    rows = e.mo.find((u, v), k)
                    if any(present(e.mo, (u, v), x) for x in rows.tolist()):
                        low[i, j] = k
                        break
            out = {}
            for k in range(1, int(km) + 1):
                h = nx.Graph()
                h.add_edges_from(
                    (("r", i), ("r" if t == "D0" else "c", col[j]))
                    for (i, j), o in low.items()
                    if o <= k
                )
                out[k] = len(nx.max_weight_matching(h, maxcardinality=True))
            print(
                "  ",
                t,
                len(a),
                len(b),
                "rank by order",
                out,
                "entries",
                Counter(low.values()),
                round(time.time() - t0),
                "s",
                flush=True,
            )


def look(key, kw=8, km=5, limit=60):
    """Inside each matter parity: how many pairs can be massive with F = W = 0 up to degree kw."""
    t0, (c, par) = time.time(), parities(key)
    for r in par:
        e = Even(c, r, int(kw), int(km))
        print(
            key,
            "even",
            len(e.ids),
            "Hu",
            e.hu,
            "Hd",
            e.hd,
            "W by degree",
            e.count,
            "clauses",
            len(e.bad),
            "full",
            e.full,
            {t: len(v[1]) for t, v in e.tab.items()},
            round(time.time() - t0),
            "s",
            flush=True,
        )
        p = Program(e.mo, e.bad, e.tab, {})
        print("  supports", len(p.sup))
        for name, goal in (
            ("size", {i: 1 for i in range(p.n)}),
            *((t, {v: 1 for v in p.of[t]}) for t in e.tab),
            ("sum", {v: 1 for t in e.tab for v in p.of[t]}),
        ):
            msg, on, v, bound = p.solve(goal, float(limit))
            print(
                "  ",
                name,
                msg[-28:],
                "value",
                v and round(v),
                "bound",
                bound and round(bound, 2),
                "|A|",
                on and len(on),
                on and p.ranks(on),
                on and int(np.linalg.matrix_rank(e.mo.lab.free[e.mo.ids[on]])),
                on,
                round(time.time() - t0),
                "s",
                flush=True,
            )


def first(key, kw=7, km=3, limit=100):
    t0, m = time.time(), yk.Model(key)
    mo = Monomials(m, (max(int(kw), int(km)) + 1) // 2)
    bad, _ = flat_clauses(mo, int(kw))
    tab = doublet_table(mo, mass_tables(mo, int(km)))
    p = Program(mo, bad, tab, {})
    print(
        key,
        "clauses",
        len(bad),
        "supports",
        len(p.sup),
        {t: (s, len(e)) for t, (s, e) in tab.items()},
        round(time.time() - t0),
        "s",
        flush=True,
    )
    for name, goal in (
        ("size", {i: 1 for i in range(p.n)}),
        *((t, {c: 1 for c in p.of[t]}) for t in tab),
        ("sum", {c: 1 for t in tab for c in p.of[t]}),
    ):
        msg, on, v, bound = p.solve(goal, float(limit))
        print(
            name,
            msg[:60],
            "value",
            v,
            "bound",
            bound,
            "|A|",
            on and len(on),
            on and p.ranks(on),
            on and np.linalg.matrix_rank(mo.lab.free[mo.ids[on]]),
            on,
            round(time.time() - t0),
            "s",
            flush=True,
        )


class Characters:
    """Discrete symmetries of the rules: homomorphisms of the label group to Z_n (W may be charged).

    A character is kept while the neutral fields it leaves even are D-flat and break all forces but
    hypercharge, and it allows masses for every pair with at most one light H_u L pair."""

    def __init__(self, mo):
        import sympy as sp
        import z3xz6_check_spectrum as z

        self.mo, m, lab = mo, mo.m, mo.lab
        nt = len(lab.mods)
        w = [0] * 14 + lab.wt.tolist()
        rows = [[*a, *b] for a, b in zip(lab.free.tolist(), lab.tors.tolist(), strict=True)]
        rel = [[0] * (14 + i) + [k] + [0] * (nt - 1 - i) for i, k in enumerate(lab.mods)]
        base = sp.Matrix(z.row_basis([*rows, w, *rel]).tolist())
        inv = base.inv()
        d, v = lb.smith((sp.Matrix(rel) * inv).tolist())
        co = np.array((sp.Matrix([*rows, w]) * inv).tolist(), dtype=object) @ v
        keep = [i for i, x in enumerate(d) if x != 1]
        self.div = [int(d[i]) for i in keep]  # 0: free direction
        co = co[:, keep]
        self.co = np.array(
            [[int(x) % k if k else int(x) for x, k in zip(r, self.div, strict=True)] for r in co]
        )
        self.w, self.co = self.co[-1], self.co[:-1]
        rows = []  # labels of the colour and weak roots
        for t in zo.lowering(m.f):
            i, j = next(iter(t.items()))
            if any(a != b for a, b in zip(m.f.f[i].lab, m.f.f[j].lab, strict=True)):
                rows.append(self.co[j] - self.co[i])
        self.roots = np.array(rows)
        assert len(rows) == 3
        g = m.sets()
        self.g = g
        fr = fractional(m)
        self.pairs = {n: (g[a], g[b]) for n, (a, b) in TYPES.items()} | fr
        self.cache = {}

    def generators(self, n):
        """Multipliers so that chi = c . co mod n runs over all characters with values in Z_n."""
        return [1 if not k else n // np.gcd(n, k) for k in self.div]

    def values(self, chi, n):
        """(phases of all fields, phase of W) in Z_n."""
        return self.co @ chi % n, int(self.w @ chi % n)

    def even(self, chi, n):
        x, _ = self.values(chi, n)
        return frozenset(np.flatnonzero(x[self.mo.ids] == 0).tolist())

    def flat(self, on):
        """Largest D-flat part of `on` (positions) and the rank of its charges."""
        if on in self.cache:
            return self.cache[on]
        from scipy.optimize import linprog

        idx, got = [int(self.mo.ids[i]) for i in sorted(on)], None
        if len(idx) >= 10:
            a, b = self.mo.m.x.system(idx)
            n = len(idx)
            # x = y + s, 0 <= y <= 1 maximal: support of a maximal solution
            r = linprog(
                np.r_[-np.ones(n), np.zeros(n + 1)],
                A_eq=np.c_[a, a, -b],
                b_eq=np.zeros(len(a)),
                bounds=[(0, 1)] * n + [(0, None)] * n + [(1, None)],
                method="highs",
            )
            if r.status == 0:
                part = frozenset(i for i, y in zip(sorted(on), r.x[:n], strict=True) if y > 1e-6)
                rk = np.linalg.matrix_rank(self.mo.lab.free[self.mo.ids[sorted(part)]])
                got = part, int(rk)
        self.cache[on] = got
        return got

    def light(self, chi, n, w0=None):
        """{type: (light rows by phase, light columns by phase)} with generic allowed masses."""
        x, w = self.values(chi, n)
        w = w if w0 is None else w0
        out = {}
        for t, (a, b) in self.pairs.items():
            ca, cb = Counter(x[a].tolist()), Counter(x[b].tolist())
            left, right = Counter(), Counter()
            for p in range(n):
                k = min(ca[p], cb[(w - p) % n])
                if t == "D0" and p == (w - p) % n:  # antisymmetric block
                    k = min(k, ca[p] // 2 * 2)
                left[p] = ca[p] - k
                right[(w - p) % n] = cb[(w - p) % n] - k
            out[t] = +left, +right
        return out, x, w

    def test(self, chi, n):
        """None, or the numbers of a character that leaves a D-flat set and allows the masses."""
        light, x, w = self.light(chi, n)
        lack = {t: sum(a.values()) for t, (a, _) in light.items()}
        if lack["Hu L"] > 1 or any(lack[t] for t in light if t != "Hu L"):
            return None
        on = self.even(chi, n)
        f = self.flat(on)
        if f is None or f[1] < 10:
            return None
        g = self.g
        d, le, e = (list(light[t][1]) for t in ("D d", "Hu L", "E e"))
        q, u = set(x[g["Q"]].tolist()), set(x[g["u"]].tolist())
        # u d d needs two different d: a single class with one field gives none
        nd = light["D d"][1]
        udd = any(
            (a + b + c - w) % n == 0 and (b != c or nd[b] > 1) for a in u for b in d for c in d
        )
        lv = {
            "Q L d": any((a + b + c - w) % n == 0 for a in q for b in le for c in d),
            "L L e": any(
                (a + b + c - w) % n == 0 and (a != b or light["Hu L"][1][a] > 1)
                for a in le
                for b in le
                for c in e
            ),
        }
        return {
            "n": n,
            "even": sorted(on),
            "flat": sorted(f[0]),
            "w": w,
            "light Hu": dict(light["Hu L"][0]),
            "light L": dict(light["Hu L"][1]),
            "light d": dict(nd),
            "light e": dict(light["E e"][1]),
            "Q": x[g["Q"]].tolist(),
            "u": x[g["u"]].tolist(),
            "udd": udd,
            **lv,
        }


def sm_torus(c):
    """Integer characters trivial on all neutral fields: the torus of the Standard Model."""
    import sympy as sp

    free = [k for k, d in enumerate(c.div) if d == 0]
    m = sp.Matrix(c.co[c.mo.ids][:, free].tolist())
    b = np.array([[int(x) for x in v * sp.ilcm(*[y.q for y in v])] for v in m.nullspace()])
    _, v = lb.smith(b.tolist())  # saturated lattice
    b = np.rint(np.linalg.inv(v.astype(float))[: len(b)]).astype(int)
    out = np.zeros((len(b), len(c.div)), int)
    out[:, free] = b
    assert not (c.co[c.mo.ids] @ out.T).any()
    return out


def even_sets(c, p, least_=10):
    """{even set: character} for every character with values in Z_p, W included."""
    ids, g = c.mo.ids, [k for k, d in enumerate(c.div) if d % p == 0]
    dim, step = len(g), min(12 if p == 2 else 10, len(g))
    head = np.array(list(itertools.product(range(p), repeat=dim - step)))
    tail = np.array(list(itertools.product(range(p), repeat=step)), dtype=np.float32)
    # characters that differ by the Standard Model torus have the same even set: fix that freedom
    t0 = sm_torus(c)[:, g] % p
    piv, m = [], t0.copy()
    for r in range(len(m)):
        k = next(k for k in range(dim) if m[r, k] % p)
        piv.append(k)
        m[r] = m[r] * pow(int(m[r, k]), -1, p) % p
        for q in range(len(m)):
            if q != r:
                m[q] = (m[q] - m[q, k] * m[r]) % p
    ht = head[(head[:, [k for k in piv if k < dim - step]] == 0).all(1)]
    tail = tail[(tail[:, [k - dim + step for k in piv if k >= dim - step]] == 0).all(1)]
    co = (np.c_[c.co[ids]][:, g] % p).astype(np.float32)
    t = np.rint(tail @ co[:, dim - step :].T).astype(np.int8) % p
    seen = {}
    for h in ht:
        v = (t + (co[:, : dim - step] @ h % p).astype(np.int8)) % p == 0
        for i in np.flatnonzero(v.sum(1) >= least_):
            on = frozenset(np.flatnonzero(v[i]).tolist())
            chi = np.zeros(len(c.div), int)
            chi[g] = np.r_[h, tail[i].astype(int)]
            seen.setdefault((on, int(c.w @ chi % p)), []).append(chi)
    return seen


def straighten(c, chi, p, torus):
    """The same character times an element of the Standard Model torus, trivial on the gluons and W:
    values in Z_(p p). None if there is none."""
    n = p * p
    x = p * chi
    if not hasattr(c, "fix"):
        c.fix = {}
    if n not in c.fix:
        t = np.array(list(itertools.product(range(n), repeat=len(torus)))) @ torus
        c.fix[n] = {}
        for k, y in zip(map(tuple, (t @ c.roots.T % n).tolist()), t, strict=True):
            c.fix[n].setdefault(k, y)
    y = c.fix[n].get(tuple((-(c.roots @ x) % n).tolist()))
    if y is None:
        return None
    return (x + y) % np.array([n if d == 0 else 10**9 for d in c.div]), n


def characters(key, primes="2,3"):
    """All characters of order 2 and 3 (W charged or not) and what they allow."""
    t0, m = time.time(), yk.Model(key)
    c = Characters(Monomials(m, 1))
    print(key, "label group: divisors", c.div, "w", c.w, flush=True)
    torus, res = sm_torus(c), {}
    for p in map(int, primes.split(",")):
        seen = even_sets(c, p)
        good = []
        print(
            "order",
            p,
            "even sets with >= 10 fields, (set, phase of W)",
            len(seen),
            Counter(s[1] for s in seen),
            round(time.time() - t0),
            "s",
            flush=True,
        )
        for s in seen:
            for chi in seen[s]:
                y, n = straighten(c, chi, p, torus)
                r = c.test(y, n)
                if r:
                    good.append(r | {"chi": y.tolist()})
        print(
            "  D-flat, only hypercharge left, masses allowed for all pairs but at most one H L",
            len(good),
            "| no udd",
            sum(not r["udd"] for r in good),
            "| no QLd, LLe",
            sum(not (r["Q L d"] or r["L L e"]) for r in good),
            round(time.time() - t0),
            "s",
        )
        for r in good:
            if not r["udd"] or not (r["Q L d"] or r["L L e"]):
                print(
                    "   ",
                    {k: v for k, v in r.items() if k not in ("even", "flat")},
                    len(r["even"]),
                    len(r["flat"]),
                    flush=True,
                )
        res[p] = good
    return c, res


def count(key, kmax=7):
    t0, kmax = time.time(), int(kmax)
    m = yk.Model(key)
    mo = Monomials(m, (kmax + 1) // 2)
    print(
        key,
        "neutral",
        len(mo.ids),
        {k: len(v[2]) for k, v in mo.lev.items()},
        round(time.time() - t0),
    )
    for k in range(3, kmax + 1):
        b, c = flat_clauses(mo, k)
        print(
            "degree",
            k,
            c,
            "minimal sets",
            len(b),
            Counter(map(len, b)),
            round(time.time() - t0),
            flush=True,
        )


if __name__ == "__main__":
    {
        "count": count,
        "first": first,
        "look": look,
        "higgs": higgs,
        "allon": allon,
        "characters": characters,
    }[sys.argv[1]](*sys.argv[2:])
