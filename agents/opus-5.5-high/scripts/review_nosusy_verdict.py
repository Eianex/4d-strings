# ruff: noqa: E501, UP031
"""Full tree potential for the 193 stable strings: sizes, and what stays unbroken, tested without choosing a gauge (task review-nosusy, part B).

Colour and electromagnetism survive exactly when the least energy among fields neutral under both equals the least energy of all.
Run: python FILE INPUT.pkl MASSES.pkl SCAN.json OUT.json starts [V ...]
"""
import json
import pickle
import sys
import time
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from review_nosusy_break import matter, unbroken
from review_nosusy_parity import fermions
from review_nosusy_slope import String
from review_nosusy_vacuum import UNIT, Model, certificate, sizes
from scipy.optimize import minimize

OPT = {"maxiter": 8000, "maxfun": 12000, "ftol": 1e-14, "gtol": 1e-7, "maxcor": 25}


def least(M, keep, starts, rng, t0=None):
    """Least value found with only the weights in keep on."""
    if not (keep & (M.mu < 0)).any():
        return 0., np.zeros(6 * M.n)
    mask = np.tile(keep, 6)

    def fun(y):
        x = np.zeros(6 * M.n)
        x[mask] = y
        V, g = M.fun(x)
        return V, g[mask]
    best = (0., np.zeros(6 * M.n))
    for k in range(starts):
        c = rng.normal(size=(6, M.n))
        if k % 2 == 0 and t0 is not None:
            c = c / np.sqrt((c * c).sum(0)) * np.sqrt(t0 + 1e-3)
        else:
            c = c * rng.uniform(.5, 8)
        r = minimize(fun, c.ravel()[mask], jac=True, method="L-BFGS-B", options=OPT)
        if r.fun < best[0]:
            x = np.zeros(6 * M.n)
            x[mask] = r.x
            best = (r.fun, x)
    return best


def charges(L, S, V, sols):
    p, n, _ = fermions(S)
    al = algebra(states(L, V, ("gauge",))["gauge"])
    q = np.repeat(p, n, 0)
    for o in sols:
        for e in o["sol"]:
            if (e["fractional"] == 0 and not e["H"]) or (e["H"] and not e["chiral SMxH"]):
                a = al[o["w"]][1]
                cc, _ = orient(q, al[o["c"]][1], a)
                yield e["kY"], np.asarray(cc), a[0], np.array(e["Y"])


if __name__ == "__main__":
    inp, mass = pickle.load(open(sys.argv[1], "rb")), pickle.load(open(sys.argv[2], "rb"))
    scan = {tuple(o["V"]): o for o in json.load(open(sys.argv[3]))}
    old = {tuple(r["V"]): r for r in json.load(open(__file__.rsplit("/", 2)[0] + "/data/nosusy_half_order3_vacua.json"))}
    starts = int(sys.argv[5])
    vs = [tuple(map(int, x.split(","))) for x in sys.argv[6:]] or sorted(old)
    L, rows, c, t0 = Left("E6E6E6A2A2"), [], Counter(), time.time()
    for V in vs:
        S = String(inp, "E6E6E6A2A2", V)
        M = Model(S, mass[V])
        rng = np.random.default_rng(5)
        lo, t = M.bound()
        lo, t = (0., 0 * t) if lo > -1e-9 else (lo, t)
        F, x = least(M, np.ones(M.n, bool), starts, rng, t)
        sub = {}
        got = []
        for _, cc, a, Y in charges(L, S, V, scan[V]["sm"]):
            col = np.abs(M.w @ cc.T).max(1) < 1e-3
            opts = {"SM intact": col & (np.abs(M.w @ a) < 1e-3) & (np.abs(M.w @ Y) < 1e-3)}
            for z in (1, -1):
                opts["colour and electromagnetism left %+d" % z] = col & (np.abs(M.w @ (Y + z * a / 2)) < 1e-3)
            opts["colour left"] = col
            for name, keep in opts.items():
                k = keep.tobytes()
                if k not in sub:
                    sub[k] = least(M, keep, starts, rng, np.where(keep, t, 0))[0]
                got.append((name[:32].rstrip("+-1 "), sub[k]))
        F = min(F, *[g for _, g in got])
        tol = 1e-5 * (1 + abs(F))
        ok = {n for n, g in got if g < F + tol}
        kind = next((k for k in ("SM intact", "colour and electromagnetism left") if k in ok), "electromagnetism broken" if "colour left" in ok else "colour broken")
        if t.max() == 0:
            kind = "nothing on"
        gap = {n: round(min(g for m, g in got if m == n) - F, 3) for n in {n for n, _ in got}}
        big, tot = sizes(M, x)
        d = unbroken(M, x)
        p, n, _ = fermions(S)
        dims, nets = matter(M, x, p, n)
        o = old[V]
        was = "nothing on" if o["on"] == 0 else {"only colour and electromagnetism left": "colour and electromagnetism left"}.get(o["kind"], o["kind"])
        rows.append({"V": V, "kind": kind, "before": was, "gap": gap, "V full": F, "V charges": lo, "largest charges": round(float(np.sqrt(t.max()) * UNIT), 4), "largest before": max(o["phi/M_s"], default=0.), "largest full": round(big, 4),
                     "total full": round(tot, 4), "unbroken generators": [d[0], d[1]], "ideals": sorted(dims, reverse=True), "net (3,2) under what is left": nets, "certificate": [round(float(z), 6) for z in certificate(M, x)[:2]]})
        c[was, "->", kind] += 1
        print(json.dumps(rows[-1]), round(time.time() - t0), flush=True)
        json.dump(rows, open(sys.argv[4], "w"))
    print(sorted(c.items()))
