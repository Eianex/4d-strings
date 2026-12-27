# ruff: noqa: E501
r"""Can the zeros of F on a set of vevs sit where the series of W is under control, for any coefficients? (task m4-exact)

bracket   An equation of an off field reads F = X0 (1 + J) if its lowest monomial X0 (with a coefficient that is not zero) divides every monomial the charges allow, at any degree
          (integer programs over all exponents).  J is then a sum of neutral products of more vevs, and F = 0 with every vev on needs |J| >= 1: no zero in any controlled region.
tropical  Weaker, from the terms to degree TOP only: vevs |x_i| = eps^a_i with a_i >= 1; as eps -> 0 the lowest terms of every equation must balance, so each equation needs at least
          two monomials of the same least weight (mixed-integer program).  Infeasible: no family of zeros with vevs going to 0.
D = 0 enters only through the Fayet-Iliopoulos term, which the fields of weight 1 must cancel (second answer); the other conditions of D = 0 can only forbid more.
Run: python FILE LABELS.pkl SETS.json TOP OUT.json [FIELDS.pkl,CACHE.json,MOST or -] [brackets]      SETS: {key: [names]} or data/m1_m4_lists_*.json
"""

import json
import sys
import time
from collections import defaultdict

import m1_m4_vacuum as mv
import numpy as np
from generic_count_lib import Model
from scipy.optimize import Bounds, LinearConstraint, milp


class Least:
    """min cost . n over whole exponents n >= 0 of the vevs with the charges of a term of F_f (every degree; the sign rule N is left out: it can only forbid more)."""

    def __init__(self, m, on):
        self.m, self.n = m, len(on)
        mod = np.array(m.mod)
        k = np.flatnonzero(mod > 0)
        self.a = np.zeros((len(mod), self.n + len(k)))
        self.a[:, : self.n] = np.array(m.x[on]).T
        self.a[k, self.n + np.arange(len(k))] = mod[k]
        self.k = len(k)

    def __call__(self, f, cost, seconds=60):
        """(least value or None, exponents, status): the value is a proved lower bound (0 when the search stopped early)."""
        r = (self.m.t - self.m.x[f]).astype(float)
        z = np.zeros(self.k)
        s = milp(np.r_[cost, z], constraints=LinearConstraint(self.a, r, r), integrality=np.ones(self.n + self.k),
                 bounds=Bounds(np.r_[np.zeros(self.n), np.full(self.k, -1e4)], np.r_[np.full(self.n, 80), np.full(self.k, 1e4)]), options={"time_limit": seconds})
        if s.status == 0:
            return round(s.fun), np.rint(s.x[: self.n]).astype(int), 0
        return (None if s.status == 2 else 0), None, s.status


def equations(p):
    """{off field: sorted [(degree, exponents)]} of the terms of p (m1_m4_vacuum.Zero)."""
    out = defaultdict(list)
    for k, f, e in zip(p.k, p.f, p.e, strict=True):
        out[f].append((int(k), np.rint(e[: p.t.n]).astype(int)))
    return {f: sorted(v, key=lambda z: z[0]) for f, v in out.items()}


def brackets(p, eq):
    """[(off field, X0, exponents of the first J)] for the equations X0 (1 + J)."""
    least, out = Least(p.ct.m, p.t.on), []
    for f, v in eq.items():
        x0 = v[0][1]
        if any((e < x0).any() for _, e in v[1:]):
            continue
        ok = True
        for i in np.flatnonzero(x0):
            c = np.zeros(p.t.n)
            c[i] = 1
            low, _, _ = least(f, c)
            if low is None or low < x0[i]:
                ok = False
                break
        if ok:
            out.append((f, x0, [e - x0 for _, e in v[1:3]]))
    return out


def tropical(eq, n, big=12.0, seconds=60, flat=None):
    """Weights a (1 <= a <= BIG) with at least two least monomials in every equation, sum of a least; None if there are none.
    FLAT = (charges, D of the vacuum): the fields of weight 1 must also cancel the Fayet-Iliopoulos term by themselves (its size, eps^2, is the scale of the vevs)."""
    rows = [(f, e) for f, v in eq.items() for _, e in v]
    fs, nt = list(eq), len(rows)
    nv = n + len(fs) + nt                                        # a, m_f, b_t
    a, lo, hi = [], [], []
    m = big * max(e.sum() for _, e in rows)
    for t, (f, e) in enumerate(rows):
        j = n + fs.index(f)
        r = np.zeros(nv)
        r[:n], r[j] = e, -1
        a.append(r)
        lo.append(0)
        hi.append(np.inf)
        r = r.copy()
        r[n + len(fs) + t] = m
        a.append(r)
        lo.append(-np.inf)
        hi.append(m)
    for i, f in enumerate(fs):
        r = np.zeros(nv)
        for t, (g, _) in enumerate(rows):
            r[n + len(fs) + t] = g == f
        a.append(r)
        lo.append(2)
        hi.append(np.inf)
        del i
    a, ex = np.array(a), 0
    if flat:                                                       # p_i = |x_i|^2 >= 0 and c_i = 1 only for weight 1
        q, d = flat
        ex, top = 2 * n, 50 * np.abs(d).max()
        one, z = np.eye(n), np.zeros((n, nv - n))
        a = np.block([[a, np.zeros((len(a), ex))], [np.zeros((len(d), nv)), q, np.zeros((len(d), n))], [0 * one, z, one, -top * one], [one, z, 0 * one, big * one]])
        lo, hi = np.r_[lo, d, np.full(2 * n, -np.inf)], np.r_[hi, d, np.zeros(n), np.full(n, 1 + big)]
    s = milp(np.r_[np.ones(n), np.zeros(nv - n + ex)], constraints=LinearConstraint(a, lo, hi), integrality=np.r_[np.zeros(n + len(fs)), np.ones(nt), np.zeros(ex // 2), np.ones(ex // 2)],
             bounds=Bounds(np.r_[np.ones(n), np.zeros(nv - n + ex)], np.r_[np.full(n, big), np.full(len(fs), m), np.ones(nt), np.full(ex // 2, np.inf), np.ones(ex // 2)]), options={"time_limit": seconds})
    return (s.x[:n] if s.x is not None else None), s.status


def word(p, e):
    return " ".join(p.t.c.name[p.t.on[i]] + (f"^{e[i]}" if e[i] > 1 else "") for i in np.flatnonzero(e))


def main(labels, sets, top, out, zeros=None, only=None):
    d = json.load(open(sets))
    if "sets solvable" in d:
        d = {" ".join(r["vevs"]): r["vevs"] for r in d["sets solvable"] + d.get("sets without uude, solvable to degree 10", [])}
    zero = None
    if zeros and zeros != "-":
        from generic_count_zeros import Rule

        fields, cache, most = zeros.split(",")
        rule, q = Rule(fields, cache), Model(labels).c.q
        zero = lambda fl: 4 < len(fl) <= int(most) and rule([tuple(q[j].tolist()) for j in fl]) == "zero"  # noqa: E731
    res, t0 = {}, time.time()
    for key, names in d.items():
        p = mv.Zero(labels, names, int(top), 1, zero=zero)
        eq = equations(p)
        one = [p.t.c.name[f] for f, v in eq.items() if len(v) == 1]
        br = brackets(p, eq)
        if only:                                                   # "brackets": the statement for every degree and nothing else
            res[key] = {"names": names, "brackets": [{"field": p.t.c.name[f], "X0": word(p, x)} for f, x, _ in br]}
            json.dump(res, open(out, "w"))
            print(len(res), len(names), res[key]["brackets"], f"{time.time() - t0:.0f} s", flush=True)
            continue
        a, st = (None, "one term") if one else tropical(eq, p.t.n)
        if a is not None:                                          # the weaker answer first, then with the Fayet-Iliopoulos term
            b, st2 = tropical(eq, p.t.n, flat=(p.q, p.d0 / mv.FI))
        c = p.t.c
        res[key] = {"names": names, "equations": len(eq), "single term": one, "brackets": [{"field": c.name[f], "X0": word(p, x), "first J": [word(p, j) for j in js]} for f, x, js in br],
                    "tropical": None if a is None else {names[i]: round(float(z), 3) for i, z in enumerate(a)}, "status": st}
        if a is not None:
            res[key] |= {"with the Fayet-Iliopoulos term": None if b is None else {names[i]: round(float(z), 3) for i, z in enumerate(b)}, "its status": st2}
        print(len(names), key[:40], "| equations", len(eq), "single", one, "| brackets", [(z["field"], z["X0"], z["first J"][:1]) for z in res[key]["brackets"]], "| tropical", "no" if a is None else f"yes, largest weight {a.max():.2f}", st, "" if a is None else f"with the FI term {'no' if b is None else f'yes {b.max():.2f}'} {st2}", f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))
        if zero:
            rule.save()


if __name__ == "__main__":
    main(*sys.argv[1:])
