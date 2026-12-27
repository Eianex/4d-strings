# ruff: noqa: E501
"""Lowest possible orders of the masses of the extra pairs of B8CDD4279DA2 with a given protecting Z3 (task b8-hidden).

All neutral components left invariant by the symmetry are on together with one common size eps. Entry of a mass matrix = lowest number of vevs of a real term (all rules of
protected_two_all_on.First, branch local-protected-two). Effective orders = increments of the cheapest j x j minors, the exponents of the singular values. No set of
vevs with that symmetry can have a heavier product of the j heaviest pairs at the same eps. For the doublets the lightest pair is left out (the Higgs pair, tuned).
Also: the largest common size of the vevs that D = 0 allows for that symmetry (one component of each multiplet not required: Cartan part only, an upper bound).
Run: python FILE DEFS.json points.json OUT.json K POINT ...
"""

import json
import sys
import time

import a2cubed_51_cone as co
import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_proton_vacuum as pv
import networkx as nx
import numpy as np
import protected_two_all_on as po
import protected_two_real as re2
import wide_proton_set as st
from b8_thresholds import guard

KEY = "B8CDD4279DA2"


def minors(o, n, m):
    """[cost of the cheapest j x j minor], from the dictionary of entry orders."""
    g = nx.DiGraph()
    for i in range(n):
        g.add_edge("s", ("r", i), capacity=1, weight=0)
    for j in range(m):
        g.add_edge(("c", j), "t", capacity=1, weight=0)
    for (i, j), k in o.items():
        g.add_edge(("r", i), ("c", j), capacity=1, weight=k)
    out = []
    for j in range(1, min(n, m) + 1):
        g.nodes["s"]["demand"], g.nodes["t"]["demand"] = -j, j
        try:
            out.append(nx.min_cost_flow_cost(g))
        except nx.NetworkXUnfeasible:
            break
    return out


def main(defs, points, out, kmax, *which):
    guard(195)
    kmax = int(kmax)
    with open(defs, encoding="utf8") as fo:
        o, tor = json.load(fo)["models"][0]["engine (order of planes, torsion)"]
    with open(points, encoding="utf8") as fo:
        pts = json.load(fo)[KEY]["points"]
    f = st.rf.load(defs, 0, o, tor)
    g = ps.Group(f)
    m = st.model(f, g, KEY)
    at = {tuple(c): j for j, c in enumerate(g.comp)}
    res = {}
    for p in map(int, which):
        t0 = time.time()
        gens = pv.kept(g, [g.s.index(at[tuple(v["field"])]) for v in pts[p]["vevs"]])
        m.symmetry(gens)
        st.rf.FULL, st.rf.EVEN, st.rf.ODD = st.rf.sums()
        t = po.First(m, min(kmax, 4))
        po.deeper(t.v.st, kmax)
        r = {"kind": pts[p]["kind"], "invariant components": len(m.vev), "chi": [[int(v) for v in c] for c, _ in gens]}
        for name, ty in [*re2.MASS.items(), ("L", ps.L)]:
            a, b = co.sets(m, ty), co.sets(m, ps.bar(ty))
            if not a or not b or a == b:
                continue
            e = {}
            for i, x in enumerate(b):
                for j, y in enumerate(a):
                    z = t((x, y), kmax) if m.ok(x, y) else []
                    if z:
                        e[i, j] = z[0][0]
            c = minors(e, len(b), len(a))
            want = min(len(a), len(b)) - (name == "L")
            inc = np.diff([0, *c]).tolist()
            r[name] = {"pairs": want, "effective orders": [int(v) for v in inc[:want]], "without mass": max(0, want - len(inc))}
        # largest eps with |v|^2 >= eps^2 for every invariant component: sum x q = -t c0 with c0 = 1 / 48 pi^2 (alpha' = 1, halves as in lr-check)
        on = [g.s.index(i) for i in m.vev]
        n = len(on)
        z = ps.linprog(np.r_[np.zeros(n), -1], A_eq=np.c_[g.A[:, on], np.zeros(len(g.A))], b_eq=g.b, A_ub=np.c_[-np.eye(n), np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * (n + 1), method="highs")
        r["largest common |v|^2 in units of 1/(48 pi^2)"] = float(z.x[-1]) if z.status == 0 else "unbounded" if z.status == 3 else None
        if z.status == 0:
            r["largest common eps"] = float(np.sqrt(z.x[-1] / 48) / np.pi)
        res[str(p)] = r
        print(p, json.dumps(r), round(time.time() - t0), "s", round(cm.memory()), "MB", flush=True)
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(res, fo, indent=1)
            fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
