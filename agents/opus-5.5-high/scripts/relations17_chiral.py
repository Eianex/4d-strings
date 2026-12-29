# ruff: noqa: E501, E741
r"""Odd matter that is chiral under (confining group) x (Standard Model), and the forces with it at the weak scale  (task relations-17)

1. Identity per kind (one axion, level 1): sum of the charges of the weak doublets = sum of the charges of the coloured states, as vectors.  With every whole-charged pair massive under a remnant chi:  l = - sum of chi over the odd doublets.
2. Net number of odd multiplets by (weak, 6Y, weights of the confining factors).  If no neutral field carries charge of a confining factor, neutral vevs leave it whole, and a net number is a mass forbidden at every order.
3. The forces at one loop with those states at or below LIGHT GeV, every other pair free, superpartners at any scale (below it only fermions run: 2/3 of the supersymmetric coefficient).
Run: python relations17_chiral.py SCAN2.json FORCES.json JOIN.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from asym_planes_all import second
from asym_planes_confined import confining
from asym_planes_lattice import states
from asym_planes_scan import colour
from relations17_remnant import case
from scipy.optimize import linprog

GRID = np.round(np.arange(1, 40.05, .1), 1)
LOW = np.array([7, -19 / 6, -7])                                      # below the superpartners, as in relations16_margin.py


def identity(c):
    W = C = 0
    for a, t in c.s.st.items():
        rep = {"Q": "(3,2)", "u": "(3b,1)", "d": "(3b,1)", "L or H_d": "(1,2)", "H_u": "(1,2)"}.get(a.strip("~"), a.strip("~").split(" ")[0])
        s = sum(v[1] for v in t)
        W, C = W + (s * (3 if "3" in rep else 1) if ",2" in rep else 0), C + (s * (2 if ",2" in rep else 1) if "3" in rep else 0)
    return float(np.abs(W - C).max())


def chain(s):
    """Simple roots of A_n in the order of the diagram, so that the conjugate weight is the reversed one."""
    G = np.round(s @ s.T).astype(int)
    if len(s) < 3:
        return s
    o = [next(i for i in range(len(s)) if (G[i] == -1).sum() == 1)]
    while len(o) < len(s):
        o.append(next(j for j in range(len(s)) if G[o[-1], j] == -1 and j not in o))
    return s[o]


def chiral(name, x, w, c):
    """(net odd multiplets that no neutral vev can pair, neutral fields charged under the confining factors)."""
    co, w2 = colour(name.split()[0])
    good, f = confining(states(name.split()[0], second(name), [np.array(v) for v in x]), co, w2, np.array(w))
    H = [chain(f[i][1]) for i in good[0]] if good and good[0] else []
    n, charged = Counter(), 0
    for a, t in c.s.st.items():
        for v in t:
            k = tuple(tuple(int(round(z)) for z in h @ v[1]) for h in H)
            top = all(min(z, default=0) >= 0 for z in k)               # highest weights only
            if not any(any(z) for z in k):
                continue
            if a == "N":
                charged += 1
            elif top:
                rep, y = a.split(" ") if " " in a and "or" not in a else (a, "0")
                d = tuple(z[::-1] for z in k)                          # conjugate weight of A_n
                me, bar = (rep, float(y), k), (rep, -float(y), d)
                n[max(me, bar)] += 0 if me == bar else 1 if me > bar else -1
    return {str(k): 3 * v for k, v in n.items() if v}, charged


def forces(kY, extra, fixed, light, superpartners=None):
    """Least error of the meeting over 1/alpha and the superpartner scale (or with that scale given); fixed = rows (b_Y, b_2, b_3), one for each group of states with one common mass at or below `light`."""
    S = np.array([shifts(a) for a in extra]).reshape(-1, 3)
    fixed = np.atleast_2d(fixed)
    n = np.array(list(extra.values()), float)
    best = (99., None, None)
    for x in GRID[::2]:
        t = np.log(5.27e17 * (4 * np.pi / x)**.5 / 91.19) / 2 / np.pi
        tl = np.log(light / 91.19) / 2 / np.pi
        for ts in np.linspace(0, t, 25) if superpartners is None else [np.log(superpartners / 91.19) / 2 / np.pi]:
            run = lambda a: max(t - max(a, ts), 0) + 2 / 3 * max(ts - a, 0)   # noqa: E731, B023
            rhs = np.array(ALPHA) - ts * LOW - (t - ts) * np.array(B) - x * np.array([kY, 1, 1])
            top = run(0.)
            k = len(S)
            bound = [(0, m * top) for m in n] + [(run(tl), top)] * len(fixed) + [(0, None)]
            A, one = np.vstack([S, fixed]).T, np.ones((3, 1))
            r = linprog(np.r_[np.zeros(k + len(fixed)), 1], A_ub=np.block([[A, -one], [-A, -one]]), b_ub=np.r_[rhs, -rhs], bounds=bound)
            if r.status == 0 and r.fun < best[0] - 1e-9:
                best = (float(r.fun), float(x), float(91.19 * np.exp(2 * np.pi * ts)))
    return best


def light_doublets(r, n, singlets, m, tied=False, superpartners=None):
    """The forces with n odd doublets (and `singlets` odd singlets of each sign) at or below m GeV."""
    left = {}
    for a, k in r["extra"].items():                                    # "-0.0" and "0.0" are one kind
        left[a.replace(" -0.0", " 0.0")] = left.get(a.replace(" -0.0", " 0.0"), 0) + k
    for a, k in (("(1,2) 0.0", n), ("(1,1) 3.0", singlets), ("(1,1) -3.0", singlets)):
        if k:
            assert left[a] >= k
            left[a] -= k
    rows = np.array([n * shifts("(1,2) 0.0"), 2 * singlets * shifts("(1,1) 3.0")])
    return forces(r["kY"], left, rows.sum(0) if tied else rows, m, superpartners)


if __name__ == "__main__":
    scan, F, J = json.loads(open(sys.argv[1]).read()), json.loads(open(sys.argv[2]).read())["strings"], json.loads(open(sys.argv[3]).read())
    out = {"strings": [], "forces": {}}
    for z in J:
        r = F[z[0]]
        x = scan[r["case"]][r["kind"]]["x"]
        if not case(r["case"], x, r["w"]).solvable():
            continue
        c = case(r["case"], x, r["w"], True)
        net, ch = chiral(r["case"], x, r["w"], c)
        out["strings"].append({"index": z[0], **{k: r[k] for k in ("case", "kind", "kY", "confining")}, "identity error": identity(c), "net odd multiplets": net, "neutral fields charged under the confining group": ch})
        print(out["strings"][-1], flush=True)
    for lab, i, n, k, tied in (("M25, 12 chiral doublets and 24 singlets, separate masses", 441, 12, 12, False), ("M25, one common mass", 441, 12, 12, True), ("M20, 6 doublets (triality)", 288, 6, 0, False), ("M20, 12 doublets (hexality)", 288, 12, 0, False)):
        out["forces"][lab] = {f"{m:.0e} GeV": light_doublets(F[i], n, k, m, tied) for m in (300., 1e3, 1e5, 1e8, 1e11, 1e13, 1e15, 1e16, 1e17)}
        print(lab, {a: [round(v[0], 2), *v[1:]] for a, v in out["forces"][lab].items()}, flush=True)
    G = (1e3, 1e5, 1e7, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16)
    out["forces"]["c 5 (A1), 6 doublets and 12 singlets"] = {f"{m:.0e} GeV": light_doublets(F[556], 6, 6, m) for m in G}
    out["forces"]["c 5 (A1), the same, superpartners at that mass"] = {f"{m:.0e} GeV": light_doublets(F[556], 6, 6, m, superpartners=m) for m in G}
    for lab in list(out["forces"])[-2:]:
        print(lab, {a: [round(v[0], 2), *v[1:]] for a, v in out["forces"][lab].items()}, flush=True)
    json.dump(out, open(sys.argv[4], "w"))
