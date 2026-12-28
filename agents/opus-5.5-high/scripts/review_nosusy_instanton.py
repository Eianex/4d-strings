# ruff: noqa: E501, UP031
r"""Quarks that no elementary scalar can pair, with and without one-instanton terms (task review-nosusy, part C).

A mass term for left-handed p, p' needs p + p' in minus the lattice of the massless scalars (any of them on, Higgs doublets included).  An instanton of any simple factor
adds the charge of exp(-S + i a), the vector 2A = sum 2T p.  Classes of p modulo that lattice; coloured states counted by class and electric charge; left over = sum |net|.
This is a rule of charges: necessary for a mass, not sufficient, and it says nothing about its size.
Run: python FILE INPUT.pkl SCAN.json OUT.json [V ...]     SCAN: colour, weak factor and hypercharges of nosusy_confine_scan.py
"""
import json
import pickle
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_e6_scan import orient
from nosusy_z3_class import algebra
from review_nosusy_parity import study
from review_nosusy_slope import String
from review_nosusy_vacuum import reduced_basis


def classer(gens):
    B = reduced_basis(gens)
    P = np.linalg.pinv(B)

    def same(x):
        c = x @ P
        return np.abs(c @ B - x).max(-1) + np.abs(c - np.round(c)).max(-1) < 1e-4
    return same


def left_over(p, n, col, q, same):
    """sum over classes and charges of |net triplets|; col = +1 for the highest weight of a triplet, -1 for that of an antitriplet (weight negated)."""
    tot = 0
    for ch in np.unique(np.round((q * col)[col != 0], 2)):
        k = np.flatnonzero((col != 0) & (np.abs(q * col - ch) < 2e-2))
        done = np.zeros(len(k), bool)
        x = p[k] * col[k, None]
        for i in range(len(k)):
            if done[i]:
                continue
            s = same(x - x[i])
            done |= s
            tot += abs(int((n[k][s] * col[k][s]).sum()))
    return tot


if __name__ == "__main__":
    inp = pickle.load(open(sys.argv[1], "rb"))
    scan = {tuple(o["V"]): o for o in json.load(open(sys.argv[2]))}
    vs = [tuple(map(int, x.split(","))) for x in sys.argv[4:]] or sorted(scan)
    L, rows, cnt = Left("E6E6E6A2A2"), [], Counter()
    for V in vs:
        S = String(inp, "E6E6E6A2A2", V)
        r = study(S)
        p, n, h = r["p"], r["n"], r["h"]
        sc = np.vstack([s for _, s in S.roots()])
        sc = sc[np.abs((sc @ S.d) - np.round(sc @ S.d)) < 1e-5]
        al = algebra(states(L, V, ("gauge",))["gauge"])
        res = []
        for o in scan[V]["sm"]:
            for e in o["sol"]:
                if not ((e["fractional"] == 0 and not e["H"]) or (e["H"] and not e["chiral SMxH"])):
                    continue
                w, Y = al[o["w"]][1], np.array(e["Y"])
                cc, net = orient(np.repeat(p, n, 0), al[o["c"]][1], w)
                a, t3 = np.round(p @ cc.T).astype(int), p @ w[0]
                col = np.where((a == (1, 0)).all(1), 1, 0) - np.where((a == (-1, 0)).all(1), 1, 0)       # one weight of a triplet, and minus it
                q = p @ Y + t3 / 2
                gauge = np.vstack([sc, r["fac"][0]] + r["fac"][1:])
                pert, inst = classer(gauge), classer(np.vstack([gauge, r["A"][None]]))
                half = sum(abs(int((n * col)[(h == b) & (np.abs(q * col - z) < 2e-2) & (col != 0)].sum())) for b in (0, 1) for z in np.unique(np.round((q * col)[col != 0], 2)))
                res.append((e["kY"], e["H"], net, half, left_over(p, n, col, q, pert), left_over(p, n, col, q, inst)))
        odd = abs(r["3 xi.A mod 1"] - .5) < 1e-3
        best = min(res, key=lambda x: x[4:6]) if res else None
        rows.append({"V": V, "odd": odd, "solutions": sorted({(k, "H%s" % H, *map(int, x)) for k, H, *x in res})})
        if res:
            cnt["odd" if odd else "even", "protected in perturbation theory" if best[4] else "free", "protected with instantons" if best[5] else "free with instantons"] += 1
        if len(vs) < 12:
            print(V, "parity odd under instantons:", odd, "| (k_Y, H, net Q, left over by halves, by all scalar charges, the same with one-instanton terms)", rows[-1]["solutions"][:4], flush=True)
    print(cnt)
    json.dump(rows, open(sys.argv[3], "w"), default=str)
