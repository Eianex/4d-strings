# ruff: noqa: E501, E741
r"""Estimated one-loop potential of the strings with exact families in one half  (task nosusy-e6).

m^2 = 1.36 S + 10.8 + q.T (fit to the 89 exact masses of nosusy-z3, rms 23; T exact).  slope: smallest mean over flat directions, all weights.
Lowest point near the origin: V = sum m^2 t + |sum q t|^2 / 2, t >= 0 for each weight (F-terms and the number of copies left out: a lower bound).
For each hypercharge: which fields turn on and whether colour, weak force or Y break; then the extra chiral multiplets protected by the group left (each half apart).
Run: python FILE GOOD.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left
from nosusy_e6_masses import M6, fi, fields
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from nosusy_z3_stable import sums
from nosusy_z3_vacuum import orbit
from scipy.optimize import linprog, minimize


def lowest(W, m):
    f = minimize(lambda t: (m @ t + ((W.T @ t)**2).sum() / 2, m + W @ (W.T @ t)), np.ones(len(m)), jac=True, bounds=[(0, 1e5)] * len(m), method="L-BFGS-B", options={"maxiter": 20000, "ftol": 1e-14, "gtol": 1e-7})
    return f.x


def protected(p, h, c, a, Y, B):
    """Extra SM multiplets left without partner under SM x (charges in the columns of B), the two halves apart."""
    x, y = np.round(p @ c.T).astype(int), np.round(p @ a[0]).astype(int)
    k = (y >= 0) & (x.min(1) >= 0) & (np.abs(p @ Y) + np.abs(x).sum(1) + y > 1e-3)
    lab = np.c_[h, x[:, 0] - x[:, 1], y, np.round(np.c_[p @ Y, p @ B], 2)][k] + 0.
    n = Counter(map(tuple, lab.tolist()))
    tot = 0
    for t, m in n.items():
        o = n.get((t[0], -t[1] + 0., t[2], *[-z + 0. for z in t[3:]]), 0)
        tot += max(m - o, 0)
    return tot - 15


if __name__ == "__main__":
    L = Left("E6E6E6A2A2")
    good = json.loads(open(sys.argv[1]).read())
    by = {}
    for m, x in good:
        by.setdefault(tuple(x["V"]), []).append((m, x))
    out = []
    for V, xs in by.items():
        M = M6(L, V)
        fl, st = fields(M)
        q, S = np.array([f[1] for f in fl]), sums(st, np.array([f[1] for f in fl]), np.array([f[2] for f in fl]))
        mass = 1.36 * S + 10.8 + q @ fi(st)
        W, F = [], []
        for i, x in enumerate(q):
            o = orbit(x, st["roots"])
            W += o
            F += [i] * len(o)
        W, F = np.array(W), np.array(F)
        r = linprog(mass[F], A_eq=np.vstack([W.T, np.ones(len(W))]), b_eq=np.r_[np.zeros(W.shape[1]), 1.], method="highs")
        slope = None if r.status else float(r.fun)
        rec = {"V": V, "n": st["n"], "slope": slope and round(slope, 1), "masses": [round(float(mass.min()), 1), round(float(mass.max()), 1)], "sols": []}
        al = algebra(st["roots"])
        p, hel = st["fe"][1], st["fe"][2][:, 0] > 0
        p, half = p[hel], st["fe"][0][hel][:, 1]
        t = lowest(W, mass[F]) if slope is None or slope > 0 else None
        for m, x in xs:
            c, a, Y = al[x["c"]][1], al[x["w"]][1], np.array(x["Y"])
            c, _ = orient(p, c, a)
            chg = (np.abs(W @ np.vstack([c, a]).T).max(1) > .5) | (np.abs(W @ Y) > 1e-3)
            sing = W[~chg]                                              # all singlets of the Standard Model
            s = np.linalg.svd(sing)
            sp = s[2][:(s[1] > 1e-5).sum()] if len(sing) else np.zeros((0, W.shape[1]))
            # charges that no singlet carries: orthogonal complement of their span
            B = np.linalg.svd(np.vstack([sp, c, a]))[2][len(sp) + 3:].T
            e = {"kY": x["kY"], "miss": m[0], "c": x["c"], "w": x["w"], "higgs": sum(1 for i, z in enumerate(q) if any(abs(abs(v @ Y) - .5) < 1e-3 and np.abs(v @ c.T).max() < .5 and abs(v @ a[0]) > .5 for v in W[F == i])),
                 "lightest charged": round(float((mass[F][chg]).min()), 1), "singlet weights": len(sing), "protected if all singlets on": protected(p, half, c, a, Y, B)}
            if t is not None:
                on = t > 1e-3
                left = mass[F] + W @ (W.T @ t)
                e |= {"on": int(on.sum()), "charged on": int((on & chg).sum()), "sum t": round(float(t.sum()), 1), "lightest charged at the minimum": round(float(left[chg].min()), 1)}
            rec["sols"].append(e)
        out.append(rec)
        print(V, st["n"], "slope", rec["slope"], rec["masses"], rec["sols"][0], flush=True)
    with open(sys.argv[2], "w") as f:
        json.dump(out, f)
