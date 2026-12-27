# ruff: noqa: E501
r"""Can F = D = 0, the forces and the proton hold together by SIZES alone, with the phases forgotten?  A mixed-integer programme in the logarithms w of the vevs (task m16).

F: in every equation the largest term has a second one within a factor exp(DELTA).  D = 0 in the charges, |v|^2 between its tangents and its chord.  Masses: log |det| of each block is its largest matching product.
One loop, light pair Q, extra heavy pairs only of kinds d, L, e, with S = sum ln(M_s / m) and l = ln(M_s / m_S):    S_e = 3.333 l - 69.8,    S_d - S_L = 1.167 l + 7.9     (exact constants from x in `needs`).
Proton: every d pair of class 0 or 2 above FLOOR.  The solution is only a start for the solver of m16_joint.py.  An upper bound on what the set can do up to cancellations between terms.
Run: M13_SIZES=KEY python FILE LABELS.pkl HIDDEN.jsonl ORBIT DEGREE SEED OUT.json BOUND FLOOR VEVS_IN_MASSES SECONDS [DELTA]
"""

import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
from generic_count_lib import Model
from generic_count_sets import Count
from m16_fit import Fit
from m16_point import B, rt
from m16_scan import orbits
from scipy.optimize import Bounds, LinearConstraint, milp

LOW, MID, BIG = -11.0, np.log(0.08), 60.0


def needs(x=5.5):
    """Constants of the two conditions free of x: rows (coefficients of S by kind, slope in l, constant)."""
    z = np.log(5.27e17 * np.sqrt(4 * np.pi / x) / rt.MZ)
    r0 = 2 * np.pi * rt.INV - rt.SM * z
    su = rt.SUSY + 2 * np.pi * B["Q"]
    return [({k: float(c @ (2 * np.pi * B[k])) for k in B}, float(-(c @ su)), float(c @ r0)) for c in (np.array([-1, 1, 0]), np.array([-8 / 3, 1, 1]))]     # sum_k a_k S_k = slope l + const


class Programme:
    def __init__(self):
        self.lo, self.hi, self.int, self.c, self.rows = [], [], [], [], []

    def var(self, lo, hi, kind=0, cost=0.0):
        self.lo.append(lo)
        self.hi.append(hi)
        self.int.append(kind)
        self.c.append(cost)
        return len(self.lo) - 1

    def row(self, items, lo, hi):
        self.rows.append((items, lo, hi))

    def solve(self, seconds, gap=0.02):
        r, c, v = zip(*((k, i, a) for k, (it, _, _) in enumerate(self.rows) for i, a in it), strict=True)
        a = sp.csr_matrix((v, (r, c)), shape=(len(self.rows), len(self.lo)))
        return milp(self.c, constraints=LinearConstraint(a, [q[1] for q in self.rows], [q[2] for q in self.rows]), integrality=self.int, bounds=Bounds(self.lo, self.hi), options={"time_limit": seconds, "mip_rel_gap": gap, "mip_abs_gap": 0.05})


def programme(f, bound, floor, delta, top, last=1e6, use_f=True):
    p, P, n = f.p, Programme(), f.n
    w = [P.var(LOW, np.log(bound)) for _ in range(n)]
    s = [P.var(0, bound**2) for _ in range(n)]
    b = [P.var(0, 1, 1) for _ in range(n)]
    hi = np.log(bound)
    for i in range(n):
        P.row([(w[i], 1), (b[i], -(MID - LOW))], LOW, np.inf)                # big: w >= MID
        P.row([(w[i], 1), (b[i], -(hi - MID))], -np.inf, MID)                # small: w <= MID
        P.row([(s[i], 1), (b[i], -(bound**2 - 0.08**2))], -np.inf, 0.08**2)
        k = (bound**2 - 0.08**2) / (hi - MID)
        P.row([(s[i], 1), (w[i], -k), (b[i], k * (MID - LOW))], -np.inf, 0.08**2 - k * MID + k * (MID - LOW))     # chord when big
        for t in np.linspace(MID, hi, 5):                                    # tangents of exp(2 w)
            P.row([(s[i], 1), (w[i], -2 * np.exp(2 * t))], np.exp(2 * t) * (1 - 2 * t), np.inf)
    for a, d in zip(p.q, p.d0, strict=True):
        if np.abs(a).max() > 1e-9:
            P.row([(s[i], a[i]) for i in np.flatnonzero(a)], d, d)
    lc = np.log(np.abs(p.val))
    if use_f:
        for j in range(p.ne):
            ix = np.flatnonzero((p.r == j) & (p.k <= top))
            if len(ix) < 2:
                continue
            m = P.var(-BIG, 10)
            on = []
            for t in ix:
                e = [(w[i], p.e[t, i]) for i in np.flatnonzero(p.e[t])]
                P.row([(m, 1), *((i, -a) for i, a in e)], lc[t], np.inf)
                q = P.var(0, 1, 1)
                on.append((q, 1))
                P.row([(m, 1), *((i, -a) for i, a in e), (q, BIG)], -np.inf, lc[t] + delta + BIG)
            P.row(on, 2, np.inf)
    bad = [a for df, dk, *_ in f.a.dangerous.values() for q, k, a in f.a.mass["d"] if {q, k} == {df, dk}]
    S = {}
    for k, bl in f.a.mass.items():
        for *_, a in bl:
            r, c = a.shape
            tr = r > c
            nr, nc = (c, r) if tr else (r, c)
            u, v = [P.var(-20, 200) for _ in range(nr)], [P.var(-200, 0) for _ in range(nc)]
            pick, cost = {}, [P.var(-5, -np.log(floor) if any(a is z for z in bad) else 60) for _ in range(nr)]
            for t in range(len(a.i)):
                i, j = divmod(int(a.i[t]), c)
                i, j = (j, i) if tr else (i, j)
                e, l0 = [(w[q], a.e[t, q]) for q in np.flatnonzero(a.e[t])], np.log(abs(a.c[t]))
                P.row([(u[i], 1), (v[j], 1), *e], -np.inf, -l0)              # potentials below every cost: S is at most the least matching
                q = P.var(0, 1, 1)
                pick.setdefault(i, []).append((q, j))
                P.row([(cost[i], 1), *e, (q, -BIG)], -l0 - BIG, np.inf)
            if len(pick) < nr:
                raise ValueError(f"block of {k} short of rank up to this degree")
            for i in range(nr):
                P.row([(q, 1) for q, _ in pick[i]], 1, 1)
            for j in range(nc):
                it = [(q, 1) for z in pick.values() for q, y in z if y == j]
                if it:
                    P.row(it, -np.inf, 1)
            z = P.var(-20, 300)                                              # S of the block: between the chosen matching and the potentials
            P.row([(z, 1), *((i, -1) for i in cost)], 0, 0)
            P.row([(z, 1), *((i, -1) for i in u), *((i, -1) for i in v)], -np.inf, 1.0)
            S.setdefault(k, []).append(z)
    x = P.var(np.log(8e17 / last), np.log(8e17 / 3e3))
    miss = []
    for co, sl, cst in needs():
        o = P.var(0, 300, 0, 1.0)
        it = [(z, co[k]) for k, v in S.items() for z in v if abs(co[k]) > 1e-9] + [(x, -sl)]
        P.row([*it, (o, 1)], cst, np.inf)
        P.row([*it, (o, -1)], -np.inf, cst)
        miss.append(o)
    return P, w, S, x, miss


def main(labels, hidden, orbit, degree, seed, out, bound, floor, nm, seconds, delta="1.0"):
    key, t0 = os.environ["M13_SIZES"], time.time()
    ct = Count(Model(labels))
    x = orbits(ct, hidden, key)[int(orbit)]
    q = {"key": key, "orbit": int(orbit), "on": [ct.m.c.name[j] for j in x["zero"]], "degree": int(degree), "seed": int(seed)}
    f = Fit(labels, q, int(nm), 2, float(bound), 1e6)
    f.a.late(np.full(f.n, np.log(0.2)) + 0j)
    print("needs", needs())
    for use in (False, True):
        P, w, S, ls, miss = programme(f, float(bound), float(floor), float(delta), int(degree), 1e6, use)
        r = P.solve(float(seconds))
        o = {"with F": use, "status": r.message[:60], "variables": len(P.lo), "bound of the miss from below": r.mip_dual_bound}
        if r.x is not None:
            v = r.x
            o |= {"miss of the two sums": [float(v[i]) for i in miss], "S": {k: [round(float(v[i]), 1) for i in z] for k, z in S.items()}, "m_S": float(8e17 * np.exp(-v[ls])), "w": [round(float(v[i]), 2) for i in w]}
        print({k: v for k, v in o.items() if k != "w"}, "small", sum(z < -4 for z in o.get("w", [])), f"{time.time() - t0:.0f} s", flush=True)
        q["with F" if use else "D only"] = o
        json.dump(q, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
