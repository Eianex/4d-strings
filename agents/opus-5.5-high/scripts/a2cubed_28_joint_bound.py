# ruff: noqa: E501
"""Lower bounds, by integer programming, on the orders of the masses that one set of vevs can have (a2cubed-28-joint).

Variables: which of the 67 even fields have a vev; one matching for each type of pair, where a mass with n vevs needs a term with at most
n vevs of the set and costs n. A mass with more than FREE vevs costs FREE + 1 and needs nothing (so the program is a relaxation);
with closed = 1 every pair needs a term of at most FREE vevs.
Conditions: at most one member of a hidden doublet; D = 0 with every vev on (|v|^2 between 0.02 and 300 in units 1 / 48 pi^2); no term of W up to
degree 7; no mass of H_u(top) up to MU vevs; with `F`: no F equation with exactly one term up to KF vevs (terms of up to KF + 1 vevs may help).
The minimum of  sum over types weight x (sum of orders)  is a proven bound if the program ends ("Optimal"); otherwise the dual bound is.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl SECONDS FREE MU KF '{"e": 1, "d": 0.333}'
"""

import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import scipy.sparse as ss
from scipy.optimize import Bounds, LinearConstraint, milp

ROWS = {"d": (("M", None), ("mo", 0)), "e": (("mE", None),), "L": (("mL", None), ("mH", "top"))}


def least(sup):
    out = []
    for x in sorted(set(sup), key=len):
        if not any(y <= x for y in out):
            out.append(x)
    return out


class Program:
    def __init__(self, table, closed=False):
        with open(table, "rb") as fh:
            self.d = d = pickle.load(fh)
        self.n = d["n"]
        self.deg = (d["pos"] < self.n).sum(1)
        self.lo, self.up, self.int, self.c, self.r = [], [], [], [], []
        self.x = self.new(self.n)
        self.y = self.new(self.n, 300, 0)
        self.sup, self.used, self.closed = {}, {}, closed
        for q, t in zip(d["q"], d["t"], strict=True):
            self.add({self.y + i: a for i, a in enumerate(q) if abs(a) > 1e-12}, t, t)
        for i in range(self.n):
            self.add({self.y + i: 1, self.x + i: -300}, -np.inf, 0)
            self.add({self.y + i: 1, self.x + i: -0.02}, 0, np.inf)
        for i, j in d["clash"]:
            self.add({self.x + i: 1, self.x + j: 1}, -np.inf, 1)

    def new(self, n=1, hi=1, integer=1):
        k = len(self.lo)
        self.lo += [0] * n
        self.up += [hi] * n
        self.int += [integer] * n
        self.c += [0.0] * n
        return k

    def add(self, row, lo, hi):
        self.r.append((row, lo, hi))

    def rows(self, name, kmax):
        """{entry: [(support, vevs)]}"""
        d, out = self.d, {}
        k = np.flatnonzero((d["ten"] == d["names"].index(name)) & (self.deg <= kmax))
        for i in k:
            p = d["pos"][i]
            out.setdefault(int(d["ent"][i]), []).append((frozenset(p[p < self.n].tolist()), int(self.deg[i])))
        return out

    def forbid(self, sup):
        for x in least(sup):
            self.add({self.x + i: 1 for i in x}, -np.inf, len(x) - 1)

    def on(self, x):
        if x not in self.sup:
            v = self.sup[x] = self.new(1, 1, 0)
            for i in x:
                self.add({v: 1, self.x + i: -1}, -np.inf, 0)
        return self.sup[x]

    def exact(self, x):
        v = self.on(x)
        self.add({v: 1} | {self.x + i: -1 for i in x}, 1 - len(x), np.inf)
        return v

    def matching(self, name, skip, free, weight):
        """Every row of the matrix `name` gets its own column; the price is weight x order."""
        shape, ent = self.d["shape"][name], self.rows(name, free)
        if skip == "top":
            skip = self.d["top"]
        flip = shape[0] > shape[1]
        rows, cols = {}, {}
        for i in range(shape[0]):
            for j in range(shape[1]):
                if i == skip:
                    continue
                by = {}
                for x, n in ent.get(i * shape[1] + j, []):
                    by.setdefault(n, []).append(x)
                seen = []
                for n in sorted(by):
                    seen = least(seen + by[n])
                    z = self.new()
                    self.c[z] = weight * n
                    if frozenset() not in seen:
                        self.add({z: 1} | {self.on(x): -1 for x in seen}, -np.inf, 0)
                    rows.setdefault(i, []).append(z)
                    cols.setdefault(j, []).append(z)
        assert not flip
        self.used[name] = cols
        for i in range(shape[0]):
            if i != skip:
                z = [] if self.closed else [self.new(1, 1, 0)]           # any higher order
                for t in z:
                    self.c[t] = weight * (free + 1)
                self.add({t: 1 for t in [*z, *rows.get(i, [])]}, 1, 1)
        for v in cols.values():
            self.add({t: 1 for t in v}, -np.inf, 1)

    def yukawa(self, free=5):
        """Rank 3 (by matching) of up with H_u(top), of down and of leptons with any H_d, beside the masses of all heavy pairs; needs
        `matching` for M, mo, mE, mL first (self.used = {name: {column: variables}})."""
        for name, block, row_of in (("yu", None, None), ("yd", "mo", None), ("ye", "mE", "mL")):
            a, b, h = self.d["shape"][name]
            z, by = {}, {}
            for e, t in self.rows(name, free).items():
                i, j, k = np.unravel_index(e, (a, b, h))
                if name != "yu" or k == self.d["top"]:
                    by.setdefault((int(i), int(j)), []).extend(x for x, _ in t)
            for (i, j), t in by.items():
                z[i, j] = v = self.new()
                t = least(t)
                if frozenset() not in t:
                    self.add({v: 1} | {self.on(x): -1 for x in t}, -np.inf, 0)
            self.add({v: 1 for v in z.values()}, 3, 3)
            for i in range(a):
                self.add({v: 1 for (r, _), v in z.items() if r == i} | {v: 1 for v in self.used.get(row_of, {}).get(i, [])}, -np.inf, 1)
            for j in range(b):
                self.add({v: 1 for (_, c), v in z.items() if c == j} | {v: 1 for v in self.used.get(block, {}).get(j, [])}, -np.inf, 1)

    def balance(self, kf):
        for t in self.rows("dW", kf + 1).values():
            t = [(x, n) for x, n in t]
            for x, n in t:
                if n <= kf:
                    v = self.exact(x)
                    rest = [y for y, m in t if m <= n + 1 and y != x]
                    if sum(y == x for y, _ in t) < 2:
                        self.add({v: 1} | {self.exact(y): -1 for y in set(rest)}, -np.inf, 0)

    def equations(self, kf):
        """{field: [(support, exponents, vevs)]} of dW, up to kf + 1 vevs."""
        d, out = self.d, {}
        for i in np.flatnonzero((d["ten"] == d["names"].index("dW")) & (self.deg <= kf + 1)):
            e = np.bincount(d["pos"][i], minlength=self.n + 1)[: self.n]
            out.setdefault(int(d["ent"][i]), []).append((frozenset(np.flatnonzero(e).tolist()), e, int(self.deg[i])))
        return out

    def circuits(self, on, kf, rng):
        """Minimal dependent groups of F equations of the set, lowest term <= kf vevs, terms of at most one vev more."""
        s, rows = set(on), []
        for f, t in self.eq.items():
            if f in s:
                continue
            a = [(x, e, n) for x, e, n in t if x <= s]
            if a and min(n for _, _, n in a) <= kf:
                low = min(n for _, _, n in a)
                a = [q for q in a if q[2] <= low + 1]
                r = rng.normal(size=len(a))
                rows.append((f, low, {x for x, _, _ in a}, r @ np.array([e for _, e, _ in a]) - r.sum() * a[0][1]))
        out = {}
        m = np.array([r[3] for r in rows]).reshape(len(rows), self.n)
        for _ in range(12):
            base = []
            for k in rng.permutation(len(rows)):
                b = m[[*base, k]]
                if np.linalg.matrix_rank(b, 1e-8) == len(b):
                    base.append(k)
                    continue
                z = np.abs(np.linalg.svd(b.T)[2][-1]) > 1e-8 if len(b) > 1 else [True]
                c = frozenset(int(x) for x, t in zip([*base, k], z, strict=True) if t)
                out[c] = [rows[i] for i in c]
        return list(out.values())

    def cut(self, group):
        """At least one term of the group goes off, or another term of at most low + 1 vevs of the same equations comes on."""
        have = {x for _, _, t, _ in group for x in t}
        more = {x for f, low, _, _ in group for x, _, n in self.eq[f] if n <= low + 1} - have
        self.add({self.exact(x): 1 for x in have} | {self.exact(x): -1 for x in more}, -np.inf, len(have) - 1)

    def lazy(self, seconds, kf, each=60, gap=0.02, show=True):
        """Solve, add the F conditions and the charge rank that the set breaks, solve again. Yields sets that keep all of them."""
        t0, rng, done = time.time(), np.random.default_rng(1), set()
        self.eq = self.equations(kf)
        while time.time() - t0 < seconds:
            r = self.solve(each, gap)
            if r.x is None:
                print("no set:", r.message, round(time.time() - t0), "s", flush=True)
                if r.status == 2:
                    return
                each *= 2
                continue
            on = np.flatnonzero(r.x[: self.n] > 0.5).tolist()
            _, sv, vt = np.linalg.svd(self.d["q"][:, on].T)
            null = vt[int((sv > 1e-7).sum()):]
            if len(null):
                self.add({self.x + i: 1 for i in range(self.n) if np.abs(null @ self.d["q"][:, i]).max() > 1e-6}, 1, np.inf)
            c = self.circuits(on, kf, rng)
            if show:
                print(round(r.fun, 2), "bound", round(r.mip_dual_bound, 2), "size", len(on), "rank", 11 - len(null), "dependent groups", len(c), sorted([[(f, len(t)) for f, _, t, _ in x] for x in c if len(x) < 4], key=len), on, round(time.time() - t0), "s", flush=True)
            yield r, on, not c and not len(null)
            if not c and not len(null):
                self.add({self.x + i: -1 if i in on else 1 for i in range(self.n)}, 3 - len(on), np.inf)      # another set, three changes away
                continue
            for g in c:
                if len(g) == 1 and g[0][0] not in done:                  # one term alone: the whole rule for this field
                    f = g[0][0]
                    done.add(f)
                    t = self.eq[f]
                    for x, _, n in t:
                        if n <= kf:
                            rest = {y for y, _, m in t if m <= n + 1 and y != x}
                            if sum(y == x for y, _, _ in t) < 2:
                                self.add({self.exact(x): 1} | {self.exact(y): -1 for y in rest}, -np.inf, 0)
                self.cut(g)

    def solve(self, seconds, gap=0.0):
        ri, ci, v = [], [], []
        for k, (row, _, _) in enumerate(self.r):
            ri += [k] * len(row)
            ci += list(row)
            v += list(row.values())
        a = ss.csr_matrix((v, (ri, ci)), (len(self.r), len(self.c)))
        return milp(np.array(self.c), constraints=LinearConstraint(a, [r[1] for r in self.r], [r[2] for r in self.r]), integrality=np.array(self.int),
                    bounds=Bounds(self.lo, self.up), options={"time_limit": float(seconds), "mip_rel_gap": gap})


def main(table, seconds=600, free=4, mu=7, kf=0, weight='{"e": 1}', yukawa=0, out="", lazy=0, each=60, gap=0.02, closed=0):
    """kf > 0 and lazy = 0: only the rule for single terms, all at once (proofs). lazy = 1: full solvability by cuts, sets go to `out`."""
    t0, p, free, mu, kf = time.time(), Program(table, bool(int(closed))), int(free), int(mu), int(kf)
    p.forbid([x for t in p.rows("W", 7).values() for x, _ in t])
    nd = p.d["shape"]["mH"][1]
    p.forbid([x for e, t in p.rows("mH", mu).items() if e // nd == p.d["top"] for x, _ in t])
    if kf and not int(lazy):
        p.balance(kf)
    for t, a in json.loads(weight).items():
        for name, skip in ROWS[t]:
            p.matching(name, skip, free, a)
    if int(yukawa):
        p.yukawa(int(yukawa))
    print("variables", len(p.c), "rows", len(p.r), flush=True)

    def keep(r, on, out=out):
        print(weight, "free", free, "mu", mu, "F", kf, "|", r.message[:80], "| value", r.fun, "bound", r.mip_dual_bound, "| set", on, round(time.time() - t0), "s", flush=True)
        if out and on:
            q = Path(out)
            old = json.loads(q.read_text()) if q.exists() else []
            q.write_text(json.dumps([*old, [r.fun, on, [], [0.03] * len(on)]]) + "\n")

    if int(lazy):
        for r, on, ok in p.lazy(float(seconds), kf, float(each), float(gap)):
            keep(r, on, out if ok else out and out + ".raw")
    else:
        r = p.solve(seconds)
        keep(r, None if r.x is None else np.flatnonzero(r.x[: p.n] > 0.5).tolist())


if __name__ == "__main__":
    main(*sys.argv[1:])
