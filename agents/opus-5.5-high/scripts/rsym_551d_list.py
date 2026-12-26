# ruff: noqa: E501
"""551D40AD725A, character 39 (task 551d-rsym): facts of the twelve supports of rsym_551d_cases_table.json (all pairs, F identically zero to degree 10 for any
coefficients): generic ranks to 8 (masses) and 7 (Yukawas) vevs, and for every equation the least term of degree >= 11 with at most one field off (G, S, H, P;
N and I checked up to degree 13).  Run: python FILE X.pkl OUT.json
"""

import json
import sys

import numpy as np
import rsym_551d as rs
import rsym_551d_sample as sm
import rsym_551d_tree as tr
import structure_551d as st

lb = rs.Labels(sys.argv[1])
g = sm.Generic(lb)
ms = st.Masses(lb.d)
dt = rs.Dterms(lb)
L = json.load(open("../data/rsym_551d_cases_table.json"))["supports found"]
res = []
for k, z in enumerate(L):
    on = lb.mask(z["on"])
    a, b = g.numbers(on, 1), g.numbers(on, 2)
    piv = lb.lattice(on)
    terms = {}
    for j in ([None] if rs.inside(piv, lb.w) else []) + [int(j) for j in np.flatnonzero(~on) if rs.inside(piv, lb.wl[j])]:
        e = tr.beyond(lb.ru, [] if j is None else [lb.ids[j]], on, 11 - (j is not None))
        if e is None:
            continue
        if j is not None:
            e[j] += 1
        ids = tuple(sorted(int(lb.ids[i]) for i in np.flatnonzero(e) for _ in range(int(e[i]))))
        w = "not tried"
        if len(ids) <= 13:
            try:
                w = lb.c.allowed(ids, why=True) or "allowed"
            except AssertionError:
                w = "not decided"
        terms["every field on" if j is None else lb.keys[j]] = [len(ids), w, st.mono(lb.keys, e)]
    r = {
        "name": f"support {k}",
        "on": z["on"],
        "fields on": int(on.sum()),
        "flat directions (complex)": int(on.sum()) - dt.unbroken(on)[0],
        "pair blocks generic rank": {nm: ms.rank(nm, on, 8) for nm in ms.bl},
        "generic numbers, two controls": [a, b],
        "least term beyond degree 10 with at most one field off, by equation": terms,
    }
    res.append(r)
    al = [t[0] for t in terms.values() if t[1] == "allowed"]
    W = terms.get("every field on")
    print(
        k,
        r["fields on"],
        "flat",
        r["flat directions (complex)"],
        "ranks",
        list(r["pair blocks generic rank"].values()),
        "topweight %.3f" % a["weight of the cubic Hu in the light Hu"],
        a["rank yu"],
        a["rank yd"],
        a["rank ye"],
        "| eqs with a term",
        len(terms),
        "least",
        min(t[0] for t in terms.values()),
        "least allowed by all rules",
        min(al) if al else None,
        "| W0",
        W and W[:2],
        flush=True,
    )
    json.dump({"found": res}, open(sys.argv[2], "w"), indent=1)
