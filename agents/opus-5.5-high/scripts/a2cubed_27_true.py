# ruff: noqa: E501
"""Orders of one set with true terms only (all coded rules) up to K vevs (a2cubed-51, content 27).

The search tables stop at 7 vevs and price a missing entry at 14, so an increment of 10 can be a missing entry in disguise. Here every mass and
Yukawa entry of the set is listed again up to K, a missing one costs 1000, and the totals of the complete matchings are printed.
Run: python FILE ROW N:c1,... K SETS.jsonl HU_NAME
"""

import json
import sys

import a2cubed_27_mu as mu
import a2cubed_51_anneal as an
import a2cubed_51_cone as cone
import a2cubed_51_sets as cs
import a2cubed_proton_sym as ps
import numpy as np
from a2cubed_51_cone import HU, W3, D, E, L, Q, U
from scipy.optimize import linear_sum_assignment

NONE = 1000.0


def main(row, chi, k, path, hu):
    mu.watch()
    m = cone.Model(int(row))
    n, c = chi.split(":")
    m.symmetry([(np.array([int(v) for v in c.split(",")], dtype=object), int(n))])
    at = {tuple(map(int, c)): i for i, c in enumerate(m.g.comp)}
    s = {n: cone.sets(m, x) for n, x in (("Q", Q), ("Qb", ps.bar(Q)), ("u", U), ("ub", ps.bar(U)), ("d", D), ("db", ps.bar(D)), ("L", L), ("H", HU), ("e", E), ("eb", ps.bar(E)), ("W", W3))}
    h = next(i for i in s["H"] if m.name(i) == hu)
    for line in open(path, encoding="utf8"):
        r = json.loads(line)
        m.vev = [at[tuple(c)] for c in r["set"]]
        t = cs.Terms(m, int(k), int(k))

        def low(*ids, t=t):
            o = t.sup.get(tuple(sorted(ids)))
            return min(min(v) for v in o.values()) if o and m.ok(*ids) else NONE

        def tab(a, b, *x):
            return np.array([[low(i, j, *x) if i != j or a is b else NONE for j in b] for i in a]).reshape(len(a), len(b))

        out = {"vevs": len(m.vev), "mu": min(low(h, j) for j in s["L"])}
        rest = [x for x in s["H"] if x != h]
        hl = tab(rest, s["L"])
        out["L"] = an.costs(hl)
        for a, b in (("Q", "Qb"), ("u", "ub"), ("d", "db"), ("e", "eb"), ("W", "W")):
            out[a] = an.costs(tab(s[a], s[b]))
        up = np.full((len(s["Q"]) + len(s["ub"]), len(s["u"]) + len(s["Qb"])), NONE)
        up[:len(s["Q"]), :len(s["u"])] = tab(s["Q"], s["u"], h)
        up[len(s["Q"]):, :len(s["u"])] = tab(s["ub"], s["u"])
        up[:len(s["Q"]), len(s["u"]):] = tab(s["Q"], s["Qb"])
        i, j = linear_sum_assignment(up)
        out["up block, entries of the least complete matching"] = sorted(up[i, j].tolist())
        i, j = linear_sum_assignment(hl)
        light = [x for a, x in enumerate(s["L"]) if a not in j]
        out["light L"] = [m.name(x) for x in light]
        lep = {}
        for x in light:  # H_d mostly x: the other L are leptons or heavy
            ls = [y for y in s["L"] if y != x]
            b = np.full((len(ls) + len(s["eb"]), len(s["e"]) + len(rest)), NONE)
            b[:len(ls), :len(s["e"])] = [[min(low(a, c, y) for y in light if y != a) for c in s["e"]] for a in ls]
            b[len(ls):, :len(s["e"])] = tab(s["eb"], s["e"])
            b[:len(ls), len(s["e"]):] = tab(ls, rest)
            i, j = linear_sum_assignment(b)
            lep[m.name(x)] = sorted(b[i, j].tolist())
        out["lepton block (H_d any mixture of the light L)"] = lep
        dn = np.full((len(s["Q"]) + len(s["db"]), len(s["d"]) + len(s["Qb"])), NONE)
        dn[:len(s["Q"]), :len(s["d"])] = np.min([tab(s["Q"], s["d"], y) for y in light], 0)
        dn[len(s["Q"]):, :len(s["d"])] = tab(s["db"], s["d"])
        dn[:len(s["Q"]), len(s["d"]):] = tab(s["Q"], s["Qb"])
        i, j = linear_sum_assignment(dn)
        out["down block (any light L)"] = sorted(dn[i, j].tolist())
        print(json.dumps(out), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
