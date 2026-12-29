# ruff: noqa: E501, E741
r"""The reserved question: what D = 0 forces to be heavy, what it forces to be massless, and the meeting of the forces  (task relations-16)

Every extra pair (a, b) of mirror kinds has ONE mass, between M_Z and M_s = 5.27e17 g GeV, except
  forced heavy: two pairs of every kind with a forced cubic mass, at g |v|min or above (relations16_forced.py);
  forced light: pairs whose mass is forbidden in every vacuum with D = 0 (rank of the matrix of allowed masses, to all orders of the vevs); only kinds with whole charge, since a confining group can give a scale to the others.
One loop, superpartners at M_Z, error in 1/alpha minimised over the masses and over 1/alpha = x from 1 to 40 (step 0.1).  R9551 accepted 0.3.
`lightest d`: largest mass of the lightest extra d pair compatible with the forces (error 0.3), from the least total ln(M_s / M) of the d pairs that are not forced heavy.
Aligned vacua: in every sector the copy vectors are parallel, D = 0 for all hidden generators; then one copy in three of every kind stays massless at three fields.
Run: python relations16_window.py SCAN2.json FORCED.json FORCES.json OUT.json
"""
import json
import sys

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from relations15_flat import Gauge, flow
from relations15_forced import mates
from relations15_size import MP
from relations15_strings import Neutral
from relations16_forced import Case
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

MS = 5.27e17
GRID = np.round(np.arange(1, 40.05, .1), 1)
SM = ("Q", "u", "d", "e", "L or H_d", "H_u")


def aligned(N, tries=3):
    """Least residue of D = 0 (all hidden generators) with parallel copies inside each sector."""
    ok, on = N.dflat()
    if not ok:
        return None
    if np.abs(N.A).max() < 1e-6:
        return 0.
    g, best = Gauge(N), 9.
    for t in range(tries):
        rng = np.random.default_rng(t)
        u = {s: rng.normal(size=3) for s in (-1, 0, 1, 2)}
        v = np.zeros((len(N.p), 3), complex)
        for i in on:
            v[i] = (rng.normal() + 1j * rng.normal()) * u[int(N.sec[i])]
        _, res = flow(g, v)
        best = min(best, res)
        if best < 1e-9:
            break
    return best


def pairs(c):
    """[(a, b, number of pairs beyond the families and one Higgs pair, how many can never have a mass)]."""
    st, cone, out = c.s.st, c.cone(c.on()), []
    for a, b in mates(st):
        X, Y = st[a], st[b]
        A = np.array([[cone(x[1] + y[1]) is not None for y in Y] for x in X])
        if a == b:
            n = 3 * len(X)                                             # half as many masses as fields: n fields = n / 2 pairs
            k = 3 * int((maximum_bipartite_matching(csr_matrix(A)) >= 0).sum())
            out.append((a, b, n / 2, (n - k) / 2))
            continue
        k = int((maximum_bipartite_matching(csr_matrix(A)) >= 0).sum())
        n = 3 * min(len(X), len(Y))
        light = n - 3 * k
        if a in ("L or H_d", "H_u"):                                   # one pair is the light Higgs
            n, light = n - 1, max(light - 1, 0)
        out.append((a, b, n, light))
    return out


def programme(kY, P, heavy, x, cost=None, light=True):
    """Least error in 1/alpha at 1/alpha = x (cost None), or least cost . total ln(M_s/M)/2pi with error 0.3."""
    g = (4 * np.pi / x)**.5
    t = np.log(MS * g / 91.19) / 2 / np.pi
    rhs = np.array(ALPHA) - t * np.array(B) - x * np.array([kY, 1, 1])
    lo, hi, S = [], [], []
    for a, b, n, m in P:
        s = shifts(a) + shifts(b)
        if not np.abs(s).max():
            continue
        h, X = heavy.get(a, heavy.get(b, (0, 1.)))
        low = max(0., np.log(MS * g / (g**2 * X**.5 / (2 * np.pi) * MP / 2)) / 2 / np.pi)
        m = m if light and a.strip("~") in SM else 0                  # half charges: the confining group may give them its own scale
        lo.append(m * t)
        hi.append(max(m, n - h) * t + min(h, n - m) * min(t, low))
        S.append((a, s))
    M = np.array([s for _, s in S])
    k = len(S)
    if cost is None:
        r = linprog(np.r_[np.zeros(k), 1], A_ub=np.c_[np.vstack([M.T, -M.T]), -np.ones(6)], b_ub=np.r_[rhs, -rhs], bounds=[*zip(lo, hi, strict=True), (0, None)])
        assert r.status == 0
        return float(r.fun)
    r = linprog([cost.get(a, 0.) for a, _ in S], A_ub=np.vstack([M.T, -M.T]), b_ub=np.r_[rhs + .3, -rhs + .3], bounds=list(zip(lo, hi, strict=True)))
    return float(r.fun) if r.status == 0 else None


def best(kY, P, heavy, light=True):
    e = [programme(kY, P, heavy, x, light=light) for x in GRID]
    i = int(np.argmin(np.round(e, 6)))
    good = [float(x) for x, z in zip(GRID, e, strict=True) if z < .3]
    return {"least error": e[i], "at 1/a": float(GRID[i]), "range of 1/a with error 0.3": [min(good), max(good)] if good else None}


if __name__ == "__main__":
    scan, forced, F, out = *(json.loads(open(f).read()) for f in sys.argv[1:4]), []
    ex = {(r["case"], r["kind"], tuple(r["w"])): r for r in F["strings"]}
    seen = set()
    for o in forced:
        k0 = (o["case"], o["kind"], o["kY"], o["confining"], o["all"])
        if not o["D = 0"] or o["A"] < 1e-6 or "pairs" not in o:
            continue
        fr = {a: v for a, v in o["pairs"].items() if v["forced"][0] > 0}
        c = Case(o["case"], scan[o["case"]][o["kind"]]["x"], o["w"], o["all"])
        P = pairs(c)
        k0 = (*k0, str(sorted((str(sorted(p[:2])), p[2], p[3]) for p in P)))
        if k0 in seen:                                                 # same string with classes 1 and 2 exchanged
            continue
        seen.add(k0)
        e = ex[o["case"], o["kind"], tuple(o["w"])]
        line = {k: o[k] for k in ("case", "kind", "kY", "w", "confining", "all")}
        line["pairs (n, never massive)"] = {f"{a} | {b}": [n, m] for a, b, n, m in P}
        heavy = {}
        for a, v in fr.items():
            p, q = a.split(" | ")
            X, n = max(v["forced"][1], 0), 2
            heavy[p] = heavy[q] = (n, X)
        line["heavy"] = {a: heavy[a] for a in sorted(heavy)}
        if fr:
            line["aligned vacuum, residue"] = aligned(Neutral(o["case"], scan[o["case"]][o["kind"]]["x"], o["w"], o["all"]))
        line["R9551"] = e["joined at 1/a"]
        line["forces, free masses"] = best(o["kY"], P, {}, light=False)
        line["forces, forced pairs"] = best(o["kY"], P, heavy)
        nd = next((n for a, b, n, _ in P if a.strip("~") == "d"), 0)
        z = line["forces, forced pairs"]["range of 1/a with error 0.3"]
        if nd and z:
            w = []
            h = heavy.get("d", (0, 1.))[0]
            for x in GRID[(GRID >= z[0]) & (GRID <= z[1])]:
                s = programme(o["kY"], P, heavy, x, {"d": 1., "~d": 1.})
                if s is not None:
                    g = (4 * np.pi / x)**.5
                    low = max(0., np.log(MS * g / (g**2 * heavy["d"][1]**.5 / (2 * np.pi) * MP / 2)) / 2 / np.pi) if h else 0.
                    w.append((float(MS * g * np.exp(-2 * np.pi * max(0., s - h * low) / (nd - h))), float(x)))
            line["lightest d pair at most (GeV, at 1/a)"] = max(w)
        out.append(line)
        print({k: v for k, v in line.items() if k != "w"}, flush=True)
    json.dump(out, open(sys.argv[4], "w"))
