"""Mass matrices of the extra pairs of A8 inside each matter parity (task a8-vacua).

For every pair type and every entry: the lowest order found up to K with the exact rules, and an
all-order test. An entry a b s_1 ... s_n needs -(q_a + q_b) = sum of charges of neutral even fields:
if a linear program has no solution with weights >= 0, the entry is absent at every order. The
largest matching of the entries that survive is a rank no vacuum of that parity can exceed.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE [K]
"""

import json
import sys

import a8_model
import networkx as nx
import numpy as np
import z3xz6_check_orders as zo
import z3xz6_check_spectrum as z
import z3xz6_vacua as vc
from scipy.optimize import linprog


def cone(lab, ids, pair):
    """Can the charges of `ids` with weights >= 0 cancel those of the pair?"""
    a = lab.free[ids].T.astype(float)
    r = linprog(np.zeros(len(ids)), A_eq=a, b_eq=-lab.free[list(pair)].sum(0).astype(float),
                bounds=(0, None), method="highs")
    assert r.status in (0, 2)
    return r.status == 0


def matching(edges):
    g = nx.Graph()
    g.add_edges_from(edges)
    return len(nx.max_weight_matching(g, maxcardinality=True))


def study(m, ids, kmax):
    g = m.sets()
    mo = vc.Monomials(m, (kmax + 1) // 2, ids)
    pairs = {n: (g[a], g[b]) for n, (a, b) in vc.TYPES.items()} | vc.fractional(m)
    out = {}
    for t, (a, b) in pairs.items():
        name = {j: ("c", j) for j in b}
        if t == "D0":
            for q in zo.lowering(m.f):
                name |= {j: ("r", i) for i, j in q.items() if i in a and j in b}
                name |= {i: ("r", j) for i, j in q.items() if j in a and i in b}
        low, may = {}, []
        for i in a:
            for j in b:
                e = ("r", i), name[j]
                if e[0] == e[1]:
                    continue
                k = next((k for k in range(1, kmax + 1)
                          if any(vc.present(mo, (i, j), x) for x in mo.find((i, j), k).tolist())),
                         None)
                if k:
                    low[e] = k
                if k or cone(mo.lab, mo.ids, (i, j)):
                    may.append(e)
        need = len(a) // 2 if t == "D0" else min(len(a), len(b))
        by = {k: matching([e for e, o in low.items() if o <= k]) for k in range(1, kmax + 1)}
        out[t] = {"needed": need, "rank by order": by, "rank no order can exceed": matching(may)}
        print("  ", t, out[t], flush=True)
    return out


def main(kmax=8):
    kmax = int(kmax)
    c, par = vc.parities(a8_model.KEY)
    m = c.mo.m
    res = {"orders up to": kmax}
    print("all neutral fields", len(m.s))
    res["all neutral fields"] = study(m, m.s, min(kmax, 6))
    for w, r in enumerate(par):
        ids = [int(c.mo.ids[i]) for i in r["even"]]
        print("parity", w, "even neutral fields", len(ids))
        res[f"parity {w}"] = {"even": ids, "chi mod 4": r["chi"], "masses": study(m, ids, kmax)}
    p = z.HERE / "data/a8_masses.json"
    p.write_text(json.dumps(res, separators=(",", ":"), default=int) + "\n", encoding="utf8")


if __name__ == "__main__":
    main(*sys.argv[1:])
