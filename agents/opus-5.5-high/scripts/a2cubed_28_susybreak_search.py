"""Sets of vevs of content 28 whose lowest F equation can hold a local minimum (a2cubed-28-susybreak).

Mixed-integer program of z3xz6_vacua.py inside the matter parity plus the auxiliary fields lam of the 11 broken
directions. Tree-level mass^2 of a scalar j at the minimum is lam.Q_j, so
  on   lam.Q_i <= 0 (zero if v_i is not in the F term, minus dV/dx_i if it is);
  off  lam.Q_j >= 0, or (charged pairs) a mass term of at most KM vevs; with KM0 > 0 neutral fields paired
       by a mass term of at most KM0 vevs are also free;
  lam.Tr q > 0 (sum_i x_i lam.Q_i = - lam.Tr q / 48 pi^2 must be negative).
No term of W or dW made of A of degree < N (clauses to KW, then cuts found by going deeper).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE N KW KM LIMIT [PAIRS] [HIGGS 0/1/2] [KM0]
"""

import itertools
import pickle
import sys
import time

import a2cubed_28_susybreak_lib as L
import a2cubed_vacua as av
import numpy as np
import scipy.sparse as ss
import z3xz6_vacua as vc
from scipy.optimize import Bounds, LinearConstraint, linprog, milp


class Program(vc.Program):
    def lam(self, b, e, d=0.05, neutral=True, scale=1.0):
        """Two non-negative variables for each component of lam; signs of lam.Q for all fields."""
        self.f0 = self.size
        self.size += 22
        self.b, self.binary, self.free_sup = b, [], {}
        row = lambda j: {self.f0 + a: v for a, v in enumerate(b.Q[j]) if abs(v) > 1e-9} | {  # noqa: E731
            self.f0 + 11 + a: -v for a, v in enumerate(b.Q[j]) if abs(v) > 1e-9}
        self.row = row
        g = e.m.sets()
        base = [*g["Q"], *g["u"], 121]                       # best constants: extremes of lam.Q on the cone
        ext = lambda j, s: float(linprog(-s * b.Q[j], A_ub=-b.Q[base], b_ub=np.zeros(len(base)),  # noqa: E731
                                         bounds=[(-1, 1)] * 11, method="highs").fun) * -1 + 1e-6
        self.up, self.down = ({j: ext(j, s) for j in range(len(b.Q))} for s in (1, -1))
        for n, i in enumerate(e.ids):
            self.add(row(i) | {n: self.up[i]}, -np.inf, self.up[i])
            if neutral:
                self.add(row(i) | {n: self.down[i]}, 0, np.inf)
        for i in b.odd if neutral else ():
            self.add(row(i), 0, np.inf)
        for i in base:
            self.add(row(i), 0, np.inf)
        x = -b.xi / np.linalg.norm(b.xi)
        self.add({self.f0 + a: v for a, v in enumerate(x)} | {self.f0 + 11 + a: -v for a, v in enumerate(x)}, d, np.inf)

    def pairs(self, e, types=None):
        """A charged field with lam.Q < 0 must be matched to a partner."""
        import a2cubed_28_susybreak_lib as lib

        g = e.m.sets()
        name = {t: (g[a], g[b]) for t, (a, b) in lib.sy.PAIRS.items() if t != "Hu L"}
        name["H H"] = [g["Hu+"][i] for i in e.hu], [g["L-"][j] for j in e.hd]
        name["h l"] = ([x for i, x in enumerate(g["Hu+"]) if i not in e.hu],
                       [x for j, x in enumerate(g["L-"]) if j not in e.hd])
        by = {}
        for c, (t, i, j) in enumerate(self.z):
            by.setdefault((t, 0, i), []).append(self.oz + c)
            by.setdefault((t, 1, j), []).append(self.oz + c)
        for t, both in name.items():
            if types and t not in types:
                continue
            for s, fs in enumerate(both):
                for i, f in enumerate(fs):
                    for (t1, i1, j1), c in zip(self.z, itertools.count(self.oz)) if s == 0 else ():
                        if (t1, i1) == (t, i):               # W neutral: lam.Q of the pair = - sum over vevs >= 0
                            h = both[1][j1]
                            r = {k: self.row(f).get(k, 0) + self.row(h).get(k, 0) for k in {*self.row(f), *self.row(h)}}
                            m = self.down[f] + self.down[h]
                            self.add(r | {c: -m}, -m, np.inf)
                    self.add(self.row(f) | {v: self.down[f] for v in by.get((t, s, i), ())}, 0, np.inf)
        self.name = name

    def neutral(self, tab, fields, on=None):
        """Neutral fields off the set: lam.Q >= 0, or paired with another one by a mass term (term rank of a
        symmetric matrix: a directed matching)."""
        n = len(fields)
        by = {(s, i): [] for s in (0, 1) for i in range(n)}
        for (i, j), sup in tab.items():
            for a, c in {(i, j), (j, i)}:
                v, self.size = self.size, self.size + 1
                self.binary.append(v)
                ops = {}
                for x in sup:
                    if x not in self.free_sup:
                        self.free_sup[x], self.size = self.size, self.size + 1
                        for k in x:
                            self.add({self.free_sup[x]: 1, k: -1}, -np.inf, 0)
                    ops[self.free_sup[x]] = -1
                self.add({v: 1} | ops, -np.inf, 0)
                by[0, a].append(v)
                by[1, c].append(v)
                if on:
                    self.add({v: 1, on[a]: 1}, -np.inf, 1)
                    self.add({v: 1, on[c]: 1}, -np.inf, 1)
        for i in range(n):
            for s in (0, 1):
                if by[s, i]:
                    self.add({v: 1 for v in by[s, i]}, -np.inf, 1)
            self.add(self.row(fields[i]) | {v: self.down[fields[i]] for v in by[0, i]}
                     | ({on[i]: self.down[fields[i]]} if on else {}), 0, np.inf)

    def solve(self, goal, limit=120, gap=0.0):
        d = [(k, c, v) for k, (row, _, _) in enumerate(self.rows) for c, v in row.items()]
        i, c, v = zip(*d, strict=True)
        a = ss.csr_matrix((v, (i, c)), (len(self.rows), self.size))
        obj = np.zeros(self.size)
        for k, w in goal.items():
            obj[k] = -w
        ub, integ = np.ones(self.size), np.zeros(self.size)
        ub[self.n: 2 * self.n] = np.inf
        integ[: self.n] = 1
        integ[self.oz: self.oz + len(self.z)] = 1
        for k in getattr(self, "binary", ()):
            integ[k] = 1
        r = milp(obj, constraints=LinearConstraint(a, [r[1] for r in self.rows], [r[2] for r in self.rows]),
                 integrality=integ, bounds=Bounds(np.zeros(self.size), ub),
                 options={"time_limit": limit, "mip_rel_gap": gap})
        self.x = r.x
        if r.x is None:
            return r.message, None, None, None
        return r.message, [i for i in range(self.n) if r.x[i] > 0.5], -r.fun, -(r.mip_dual_bound or 0)


def prune(tab, bad):
    """Mass terms whose vevs already switch on W or dW can never be used."""
    size = max((max(x) for x in bad), default=0) + 200
    b = np.zeros((len(bad), size), bool)
    for k, x in enumerate(bad):
        b[k, list(x)] = True

    def ok(x):
        a = np.ones(size, bool)
        a[list(x)] = False
        return not (~(b & a).any(1)).any()

    return {k: y for k, z in tab.items() if (y := [x for x in z if ok(x)])}


def neutral_table(e, fields, km):
    """{(i, j): minimal supports of the mass terms with <= km vevs}, i <= j positions in fields."""
    path = L.DATA.parents[2] / "local" / f"a2cubed_28_neutral_{len(fields)}_{km}.pkl"
    if path.exists():
        return pickle.loads(path.read_bytes())
    mo, out = L.ao.Monomials(e.m, (km + 1) // 2, e.ids), {}
    for (i, u), (j, v) in itertools.combinations_with_replacement(enumerate(fields), 2):
        sup = []
        for k in range(1, km + 1):
            for r in mo.find((u, v), k).tolist():
                y = frozenset(r)
                if not any(z <= y for z in sup) and mo.present((u, v), r):
                    sup.append(y)
        if sup:
            out[i, j] = vc.least(sup)
    path.write_bytes(pickle.dumps(out))
    return out


def main(n=7, kw=6, km=5, limit=100, total=0, higgs=1, km0=4):
    t0, n, kw, km = time.time(), int(n), int(kw), int(km)
    b = L.Base(half=1)
    e = av.Parity(max(kw, 3), km)
    assert e.ids == b.even
    bad, count = vc.flat_clauses(e.mo, kw) if kw >= 3 else ([], {})
    p = Program(e.mo, bad, e.tab, {})
    km0 = int(km0)
    p.lam(b, e, neutral=km0 == 0)
    if km0:
        p.neutral(neutral_table(e, b.odd, km0), b.odd)
        p.neutral(neutral_table(e, e.ids, km0), e.ids, list(range(len(e.ids))))
    p.pairs(e)
    g = e.m.sets()
    if int(higgs):
        p.binary += range(p.size, p.size + 2 * len(e.hu))
        p.light_higgs(e.tab["H H"])
        k = [g["Hu-"][i] for i in e.hu].index(121)
        p.add({p.need_h + k: 1}, 1, 1)
        p.add({p.need_h + len(e.hu) + j: 1 for j in range(len(e.hd))}, len(e.hd), len(e.hd))
        if int(higgs) == 2:
            p.add({v: 1 for v in p.of["H H"]}, len(e.hu) - 1, len(e.hu) - 1)
    allz = {v: 1 for t in e.tab for v in p.of[t]}
    if int(total):
        p.add(allz, int(total), np.inf)
    print("even", len(e.ids), "terms of W", count, "clauses", len(bad), "variables", p.size, "rows", len(p.rows),
          round(time.time() - t0), "s", flush=True)
    q = e.m.free[e.ids]
    for _ in itertools.count():
        msg, on, v, bound = p.solve(allz, float(limit))
        print(msg[-60:], "pairs", v and round(v), "bound", bound and round(bound, 1), "|A|", on and len(on),
              on and p.ranks(on), round(time.time() - t0), "s", flush=True)
        if not on:
            return
        null = np.linalg.svd(q[on].astype(float))
        null = null[2][int((null[1] > 1e-8).sum()):]
        if len(null):
            p.add({i: 1 for i in range(len(q)) if np.abs(null @ q[i]).max() > 1e-6}, 1, np.inf)
            continue
        cut, terms = av.deeper(e, on, n - 1, kw)
        if cut:
            print("   deeper", terms, "cuts", len(cut), flush=True)
            for x in cut:
                p.add({i: 1 for i in x}, -np.inf, len(x) - 1)
            continue
        lam = p.x[p.f0: p.f0 + 11] - p.x[p.f0 + 11: p.f0 + 22]
        print("A", on, "\nlam.Q on A", dict(zip(on, np.round(b.Q[[e.ids[i] for i in on]] @ lam, 3).tolist(), strict=True)))
        return on, lam


if __name__ == "__main__":
    main(*sys.argv[1:])
