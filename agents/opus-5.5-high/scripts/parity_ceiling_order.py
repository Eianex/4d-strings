# ruff: noqa: E501
"""Least number of vevs an entry can have by its labels, for the entries that no term with at most K vevs fills (parity-ceiling).

A small integer programme for each entry: powers x >= 0 of the invariant vevs with the charges, the sectors and the H-momenta (label group of a2cubed_proton_sym) of the entry
cancelled and the three picture numbers >= 0; it minimises the sum of x. Necessary conditions only, so the order is a lower bound of the true one. From these orders and the
matching: the least order at which the enlarged matrix can have the wanted rank.
Run: python FILE DEFS.json a2cubed_wide.json CLASSES.jsonl WHAT KEY:POINT ...
"""

import json
import sys
import time

import a2cubed_check_models as cm
import a2cubed_proton_sym as ps
import a2cubed_rank_fields as rf
import numpy as np
import parity_ceiling_bounds as pb
import wide_proton_scan as ws
import wide_proton_set as st
from scipy.optimize import Bounds, LinearConstraint, milp


def order(m, ids, top=40):
    g, v = m.g, m.vev
    n, tors = len(v), [k for k, d in enumerate(g.div) if d]
    a = np.array([[int(x) for x in g.co[i]] for i in v], float).T
    b = np.array([int(g.w[k]) - sum(int(g.co[i][k]) for i in ids) for k in range(len(g.div))], float)
    s = np.zeros((len(a), len(tors)))
    for j, k in enumerate(tors):
        s[k, j] = g.div[k]
    rb = m.r[v].T.astype(float)  # 6 r_B, multiples of 1
    r0 = -m.r[list(ids)].sum(0) - 6.0
    z = milp(np.r_[np.ones(n), np.zeros(len(tors))], integrality=np.ones(n + len(tors)), bounds=Bounds(np.r_[np.zeros(n), -1e4 * np.ones(len(tors))], np.r_[top * np.ones(n), 1e4 * np.ones(len(tors))]),
             constraints=[LinearConstraint(np.c_[a, s], b, b), LinearConstraint(np.c_[rb, np.zeros((3, len(tors)))], -np.inf, r0)], options={"time_limit": 20})
    if z.x is None:
        return 99 if z.status == 2 else 0
    return int(round(z.mip_dual_bound + 0.499)) if z.status else int(round(z.fun))


def main(defs, wide, classes, what, *which):
    known = {x["key"]: (n, x) for n, x in enumerate(ws.definitions(wide, defs))}
    rows = {r["key"]: r for r in map(json.loads, open(classes, encoding="utf8"))}
    for w in which:
        key, point = w.split(":")
        n, x = known[key]
        f = rf.load(defs, n, *x["engine (order of planes, torsion)"])
        g = ps.Group(f)
        m, p, t0 = st.model(f, g, key), rows[key]["points"][int(point)], time.time()
        m.symmetry([(np.array(p["chi"]), p.get("n", 2))])
        for h in sorted({c[2] for c in m.cubic_up()}):
            for name, (r, k, terms, want) in pb.matrices(m, h, set(what.split(","))).items():
                low, memo = {}, {}
                for a in r:
                    for b in k:
                        t = [ids for ids in terms(a, b) if m.ok(*ids)]
                        for ids in t:
                            q = tuple(sorted(ids))
                            if q not in memo:
                                memo[q] = order(m, ids)
                        low[a, b] = min((memo[tuple(sorted(ids))] for ids in t), default=99)
                miss = [max(0, want - ps.rank(r, k, lambda a, b, q=q, low=low: low[a, b] <= q)) for q in range(41)]
                print(key, "class", p["class"], "H_u", m.name(h), name, "wanted", want, "missing by labels with <= k vevs, k = 0..16", miss[:17], "rank possible from", next((q for q, z in enumerate(miss) if not z), None), f"{time.time() - t0:.0f} s {cm.memory():.0f} MB", flush=True)
                q = next((q for q, z in enumerate(miss) if not z), 41)
                _, cr, cc = pb.cover(r, k, {ab: v < q for ab, v in low.items()})
                print("   zero block one order below:", [m.name(a) for a in r if a not in cr], "x", [m.name(b) for b in k if b not in cc], "their orders", sorted(low[a, b] for a in r for b in k if a not in cr and b not in cc and low[a, b] < 99), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
