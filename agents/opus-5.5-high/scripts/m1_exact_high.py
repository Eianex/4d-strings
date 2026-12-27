# ruff: noqa: E501
r"""The equations F that only appear beyond the degree of the program: do they allow a zero? (task m1-exact)

For a set of vevs of 551D40AD725A: every neutral field with the class of W that some product of vevs can feed, its least monomial X0 at any degree (integer programme, sector and right-moving
rules included) and the next ones.  If X0 divides every monomial, F = X0 (1 + J): no zero with every field on unless a sum of neutral products J is as large as 1.
Then the tropical test of m4_exact_scale.py with all the equations: the terms to degree 8 and the monomials found here.
Run: python FILE LABELS.pkl SETS.json OUT.json FIELDS.pkl CACHE.json [KEEP]       SETS: {key: [names]}; KEEP: monomials listed for each late equation (default 12)
"""

import json
import sys
import time

import m1_exact_zeros as ez
import m1_m4_score as sc
import m4_exact_scale as sl
import numpy as np
from generic_count_lib import Model
from generic_count_sets import Count
from scipy.optimize import Bounds, LinearConstraint, milp


class List(sl.Least):
    def many(self, f, keep, extra=3, seconds=60):
        """Monomials of F_f with a vector of hidden invariants that is not zero, by degree: at most KEEP, at most EXTRA degrees above the first (integer programme with cuts)."""
        r = (self.m.t - sum(self.m.x[j] for j in np.atleast_1d(f))).astype(float)
        out, cuts, first, t0 = [], [], None, time.time()
        nz = self.n + self.k
        # each cut e: some exponent must differ; exponents 0 to 7 by binaries would be heavy, so forbid multiples of e: sum over the support of min(...) -> at least one i with n_i <= e_i - 1
        bins = 0
        while len(out) < keep and time.time() - t0 < seconds:
            nb = bins
            a = np.hstack([self.a, np.zeros((len(self.a), nb))])
            con = [LinearConstraint(a, r, r)]
            at = nz
            for e in cuts:
                s = np.flatnonzero(e)
                row = np.zeros(nz + nb)
                row[at : at + len(s)] = 1
                con.append(LinearConstraint(row, 1, len(s)))
                for z, i in enumerate(s):                        # b = 1: n_i <= e_i - 1
                    row = np.zeros(nz + nb)
                    row[i], row[at + z] = 1, 80
                    con.append(LinearConstraint(row, -np.inf, 80 + e[i] - 1))
                at += len(s)
            s = milp(np.r_[np.ones(self.n), np.zeros(self.k + nb)], constraints=con, integrality=np.ones(nz + nb),
                     bounds=Bounds(np.r_[np.zeros(self.n), np.full(self.k, -1e4), np.zeros(nb)], np.r_[np.full(self.n, 80), np.full(self.k, 1e4), np.ones(nb)]), options={"time_limit": 20})
            if s.status != 0:
                return out, "complete" if s.status == 2 else "stopped"
            e = np.rint(s.x[: self.n]).astype(int)
            first = first or int(e.sum())
            if e.sum() > first + extra:
                return out, f"complete to {first + extra} vevs"
            cuts.append(e)
            bins += int((e > 0).sum())
            out.append(e)
        return out, "stopped"


def look(labels, ct, fields, cache, names, keep=12):
    p = ez.problem(labels, fields, cache, names, 1)
    m, on = p.ct.m, p.on
    b = m.lattice(p.t.on)
    eq = sl.equations(p)
    li = List(m, p.t.on)
    late = [j for j in sc.feed(p.ct, m, on, b) if j not in eq]
    res = {"equations to degree 8": len(eq), "late equations": {}}
    every = dict(eq)
    name = p.t.c.name
    for f in late:
        mon, how = li.many(f, keep)
        mon = [e for e in mon if p.t.ok([f, *(p.t.on[i] for i in np.repeat(np.arange(p.t.n), e))])]
        if not mon:
            res["late equations"][name[f]] = {"monomials": 0, "search": how}
            continue
        x0 = mon[0]
        div = all((li(f, np.eye(p.t.n)[i])[0] or 0) >= x0[i] for i in np.flatnonzero(x0))
        every[f] = [(int(e.sum()) + 1, e) for e in mon]
        res["late equations"][name[f]] = {"first term, vevs": int(x0.sum()), "X0": sl.word(p, x0), "X0 divides every term": bool(div), "monomials that no other divides": len(mon), "search": how, "terms": [sl.word(p, e) for e in mon[:6]], "words": [sl.word(p, e) for e in mon]}
    br = sl.brackets(p, eq)
    res["brackets among the first equations"] = [(name[f], sl.word(p, x)) for f, x, _ in br]
    bad = [f for f, z in res["late equations"].items() if z.get("X0 divides every term")]
    one = [f for f, v in every.items() if len(v) < 2]
    a, st = (None, "one term") if one or bad else sl.tropical(every, p.t.n, seconds=60, flat=(p.q, p.d0 / ez.mv.FI))
    res["small vevs possible with all the equations"] = a is not None
    res["status"] = st
    res["weights"] = None if a is None else {names[i]: round(float(z), 2) for i, z in enumerate(a)}
    return res


def main(labels, sets, out, fields, cache, keep=12):
    ct, t0, res = Count(Model(labels)), time.time(), {}
    for k, names in json.load(open(sets)).items():
        r = res[k] = look(labels, ct, fields, cache, names, int(keep)) | {"names": names}
        print(k, len(names), "eq", r["equations to degree 8"], "late", {f: (z.get("first term, vevs"), z.get("X0"), "DIVIDES ALL" if z.get("X0 divides every term") else z.get("monomials that no other divides"), z["search"]) for f, z in r["late equations"].items()}, r["brackets among the first equations"], "| small vevs", r["small vevs possible with all the equations"], r["status"], r["weights"] and max(r["weights"].values()), f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
