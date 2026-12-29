# ruff: noqa: E501, E741
r"""One table for all the strings that pass the charge tests: least number of neutral values (up to three) of every mass and of the dangerous couplings  (task sixth-lattices, step 3)

For every string and every set of first-order ranks one parity, the one with most fields on.   All even fields allowed by D = 0 are on, so the orders are lower bounds for every vacuum with that parity.
Run: python FILE a2|d4|a5 PARITY.json OUT.json
"""
import json
import sys
import time

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from sixth_lattices_final import confining
from sixth_lattices_tests import hidden, model
from sixth_susy_parity import Even, parities
from sixth_susy_proton import Operators


def quick(tag, o, m):
    M = model(tag, o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
    _, X, _ = parities(M)
    odd = (X @ np.array(m["z"]) % 2).astype(bool)
    v = Even(M, odd, o["confining"]).prepare()
    on = [i for k in v.i for i in v.kinds[k]]
    a = M.at
    O = Operators(M, odd, on, 3)
    p = lambda k, q=True: a[k][odd[a[k]] == q]                         # noqa: E731
    out = {}
    for nm, (A, B, H) in {"up": (p("Q+"), p("u"), p("Hu-", False)), "down": (p("Q-"), p("d"), p("L+", False)), "lepton": (p("e"), p("L-"), p("L+", False))}.items():
        t = O.table(A, B, H)
        # rank reached with at most n values, one kind of Higgs at a time, families only (three of the odd fields)
        best = []
        for n in range(4):
            r = 0
            for h in H:
                T = np.array([[t.get((int(i), int(j), int(h)), 9) <= n for j in B] for i in A])
                r = max(r, int((maximum_bipartite_matching(csr_matrix(T)) >= 0).sum()))
            best.append(min(r, 3))
        out[nm] = best
    u, d, e, Q, L = p("u"), p("d"), p("e"), p("Q+"), p("L-")
    for nm, K in {"uude": (u, u, d, e), "QQQL": (Q, Q, Q, L), "ue~d": (u, e, p("~d", False)), "QQ~d": (Q, Q, p("~d", False)), "QLd": (Q, L, p("d", False)), "udd": (u, d, p("d", False)), "mu": (p("Hu-", False), p("L+", False))}.items():
        t = O.table(*K) if all(len(k) for k in K) else {}
        out[nm] = min(t.values()) if t else None
    g = confining(v, [f"{n}:{i}" for i, (n, _) in enumerate(M.al) if i not in (M.ic, M.iw)])
    out["confining b"] = [g[z]["b then"] for z in o["confining"]]
    out["hidden"] = hidden(M)
    return out


if __name__ == "__main__":
    t0, res = time.time(), []
    for i, o in enumerate(json.load(open(sys.argv[2]))):
        by = {}
        for m in o["models"]:
            if not m["never massive"] and m["forces"]["range"]:
                k = tuple(m["cubic"][x][0] for x in ("up", "down", "lepton"))
                if k not in by or m["on"] > by[k]["on"]:
                    by[k] = m
        for k, m in by.items():
            q = quick(sys.argv[1], o, m)
            x = {y[0] + f" {y[1]:g}": y[2] for y in m["pairs"]}
            res.append({"string": i, "V": o["V"], "c": o["c"], "w": o["w"], "kY": o["kY"], "y": o["y"], "z": m["z"], "confining": o["confining"], "cubic": k, "pairs": x, "range": m["forces"]["range"], "even doublets": m["even doublets"], "neutrinos": m["neutrinos"], "on": m["on"]} | q)
            print(i, o["V"], round(o["kY"], 3), k, m["forces"]["range"], x, " ".join(f"{a}:{b}" for a, b in q.items()), round(time.time() - t0), flush=True)
            json.dump(res, open(sys.argv[3], "w"))
