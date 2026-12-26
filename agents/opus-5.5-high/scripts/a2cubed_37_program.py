# ruff: noqa: E501
r"""Task a2cubed-37, part 2: one integer programme over ALL sets of invariant vevs of one symmetry class. Own code; terms from a2cubed_37_terms.py.

Asked of the set: D = 0 of the Cartan with the Fayet-Iliopoulos term; no F of any invariant component, on or off, with exactly one term on (W up to degree KW);
masses of all extra pairs from terms with up to six vevs (one e pair is left to the broken SU(2) with part of Y); the H_u of the cubic top without a mass term up to KM vevs;
and, if asked, the 3 x 3 Yukawas, as a complete matching of the whole mass matrix after electroweak breaking (light H_d = any doublet of its charge: a relaxation).
All of it is necessary, not sufficient: `impossible` is the answer for every set (floating-point solver), `found` is only a candidate.
Run: python FILE FIELDS TERMS OUT.jsonl KW KM "up down lepton" SECONDS [SEED] [any|no] [PAIRS]     (`any`: the H_u of the top may have a mass term; PAIRS: "Q u d e L" or fewer, a weaker question)
"""

import json
import os
import sys
import threading
import time
from collections import defaultdict

import numpy as np
from a2cubed_37_model import memory
from a2cubed_37_walk import Vac
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


class Prog:
    def __init__(self, v):
        self.v, self.n = v, 0
        self.lo, self.hi, self.cost, self.int = [], [], [], []
        self.r, self.c, self.x, self.lb, self.ub = [], [], [], [], []
        self.s = [self.var() for _ in range(v.n)]
        self.memo = {}

    def var(self, hi=1.0, integer=True, cost=0.0):
        self.lo.append(0.0), self.hi.append(hi), self.int.append(int(integer)), self.cost.append(cost)
        self.n += 1
        return self.n - 1

    def add(self, cols, vals, lo, hi):
        k = len(self.lb)
        self.r += [k] * len(cols)
        self.c += cols
        self.x += vals
        self.lb.append(lo), self.ub.append(hi)

    def product(self, t, exact=False):
        """Variable that is at most (exactly, if asked) the product of the switches in t."""
        t = tuple(sorted(set(t)))
        if not t:
            return None
        if len(t) == 1:
            return self.s[t[0]]
        new = t not in self.memo
        if new:
            p = self.memo[t] = [self.var(integer=False), False]
            for i in t:
                self.add([p[0], self.s[i]], [1, -1], -np.inf, 0)
        p = self.memo[t]
        if exact and not p[1]:
            p[1] = True
            self.add([p[0], *[self.s[i] for i in t]], [-1] + [1] * len(t), -np.inf, len(t) - 1)
        return p[0]

    def solve(self, seconds):
        a = coo_matrix((self.x, (self.r, self.c)), (len(self.lb), self.n)).tocsr()
        return milp(np.array(self.cost), constraints=LinearConstraint(a, self.lb, self.ub), integrality=np.array(self.int), bounds=Bounds(self.lo, self.hi), options={"time_limit": seconds})


def entries(v, o, kmax):
    """{index: [minimal sets of positions]} of the entries of one operator with up to kmax vevs."""
    z, out = v.z, defaultdict(set)
    sh = z[o + " shape"]
    for w, t in zip(z[o + " w"], z[o + " t"].tolist(), strict=True):
        t = [i for i in t if i < v.n]
        if len(t) <= kmax:
            out[tuple(int(x) for x in np.unravel_index(w, sh))].add(frozenset(t))
    return {k: [a for a in x if not any(b < a for b in x)] for k, x in out.items()}


def matching(p, table, need, rows=None, cols=None):
    """At least `need` entries of a matching; table {(row, col): [sets]}; rows and cols that must be used."""
    r, c, al = defaultdict(list), defaultdict(list), []
    for (i, j), sets in table.items():
        y = p.var()
        if frozenset() not in sets:
            q = [p.product(t) for t in sets]
            p.add([y, *q], [1] + [-1] * len(q), -np.inf, 0)
        r[i].append(y), c[j].append(y), al.append(y)
    for d in (r, c):
        for y in d.values():
            p.add(y, [1] * len(y), -np.inf, 1)
    p.add(al, [1] * len(al), need, np.inf)


def guard(cap=120):
    """Stops the program as soon as it uses more than `cap` MB."""
    def look():
        while True:
            c = memory(1000)
            if c > cap:
                print("STOPPED by the memory limit:", c, "MB, no answer", flush=True)
                os._exit(3)
            time.sleep(0.05)

    threading.Thread(target=look, daemon=True).start()


def main(fields, terms, out, kw, km, yuk, seconds, seed=0, any_mu=None, masses="Q u d e L"):
    guard()
    t0, kw, km, seed = time.time(), int(kw), int(km), int(seed)
    v = Vac(fields, terms, 3, 1)
    p, m, chi = Prog(v), v.m, v.chi
    if seed:
        p.cost[: v.n] = np.random.default_rng(seed).uniform(-1, 1, v.n).tolist()
    # D = 0
    x = [p.var(100.0, False) for _ in range(v.n)]
    b = v.b * 48 * np.pi**2
    for i in range(len(b)):
        p.add(x, v.a[i].tolist(), b[i], b[i])
    for i in range(v.n):
        p.add([x[i], p.s[i]], [1, -100.0], -np.inf, 0)
        p.add([x[i], p.s[i]], [1, -0.01], 0, np.inf)
    # F: never exactly one term
    rest = defaultdict(set)
    for n in range(3, kw + 1):
        for t in v.z[f"W{n} t"].tolist():
            for i in set(t):
                r = list(t)
                r.remove(i)
                rest[i].add(tuple(r))
    for rs in rest.values():
        q = [p.product(r, True) for r in rs]
        for a in range(len(q)):
            o = q[:a] + q[a + 1:]
            p.add([q[a], *o], [1] + [-1] * len(o), -np.inf, 0)
    # masses
    ent = {o: entries(v, o, 6) for o in ("Qb Q", "ub u", "db d", "eb e")}
    any_mu = any_mu == "any"
    for o, k in (("Qb Q", 1), ("ub u", 2), ("db d", 5), ("eb e", 12)):
        if o[-1] in masses:
            matching(p, ent[o], k)
    hl = entries(v, "H L", max(6, km))
    if not any_mu:
        for (i, _), sets in hl.items():
            if i == v.top:
                for t in sets:
                    if len(t):
                        p.add([p.s[a] for a in t], [1] * len(t), -np.inf, len(t) - 1)
    h6 = entries(v, "H L", 6)
    hh = {k: s for k, s in h6.items() if k[0] != v.top}
    if "L" in masses:
        matching(p, hh, len(m.by["H"]) - 1)
    # Yukawas
    hd = [j for j, k in enumerate(m.by["L"]) if chi[k] == 1]
    if "up" in yuk:
        t = {(("Q", q), ("u", u)): s for (q, u, h), s in entries(v, "Q u H", 6).items() if h == v.top}
        t |= {(("Q", q), ("Qb", a)): s for (a, q), s in ent["Qb Q"].items()} | {(("ub", a), ("u", u)): s for (a, u), s in ent["ub u"].items()}
        matching(p, t, len(m.by["Q"]) + len(m.by["ub"]))
    if "down" in yuk:
        t = defaultdict(list)
        for (q, d, h), s in entries(v, "Q d L", 6).items():
            if h in hd:
                t[("Q", q), ("d", d)] += s
        t |= {(("Q", q), ("Qb", a)): s for (a, q), s in ent["Qb Q"].items()} | {(("db", a), ("d", d)): s for (a, d), s in ent["db d"].items()}
        matching(p, t, len(m.by["Q"]) + len(m.by["db"]))
    if "lepton" in yuk:
        t = defaultdict(list)
        for (a, c, e), s in entries(v, "L L e", 6).items():
            for i, j in ((a, c), (c, a)):
                if j in hd and i not in hd:
                    t[("L", i), ("e", e)] += s
        t |= {(("L", j), ("H", i)): s for (i, j), s in hh.items()} | {(("eb", a), ("e", e)): s for (a, e), s in ent["eb e"].items()}
        matching(p, t, 3 + len(m.by["H"]) - 1 + 12)
    print("programme:", p.n, "variables", len(p.lb), "rows", f"[{memory(1000)} MB]", flush=True)
    r = p.solve(float(seconds))
    ans = {0: "found", 1: "time", 2: "impossible"}.get(r.status, r.message) if r.x is None or r.status != 1 else "found (time)"
    on = [i for i in range(v.n) if r.x is not None and r.x[p.s[i]] > 0.5]
    rec = {"F up to degree": kw, "H_u of the top without mass up to": None if any_mu else km, "Yukawas asked": yuk, "pairs asked": masses, "seed": seed, "answer": ans, "vevs on": len(on), "set": on, "x": [round(float(r.x[x[i]]), 6) for i in on] if on else [], "seconds": round(time.time() - t0)}
    print({k: z for k, z in rec.items() if k != "x"}, f"[{memory(1000)} MB]", flush=True)
    with open(out, "a", encoding="utf8", newline="\n") as f:
        f.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
