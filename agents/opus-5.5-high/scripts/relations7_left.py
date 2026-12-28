# ruff: noqa: E501
r"""The order 9 solutions of relations7_order9.py that have a D = 0 direction with charges left: can the fields that may be on give the masses? (task relations-7)

The fields on are the largest D = 0 support inside class 0 (flat()); the U(1) charges that vanish on all of them stay unbroken.  A mass (from W or from K) needs total charge zero under those.
For each kind: the largest number of pairs field-partner with total charge zero, against the number needed (partners all paired), and the charges of the Yukawas: number of classes of each family.
Run: python FILE CACHE.jsonl LIFTS.jsonl OUT.json
"""

import itertools
import json
import sys

import numpy as np
import sympy as sp
from relations3_order9 import FAM, HU, ONE, Content, L, bar, flat
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def main(cache, lifts, out):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    res = []
    for r in map(json.loads, open(lifts)):
        z3 = {(x[1], x[3]) for x in r["rows"]}
        if ("mu K", "charges left") not in z3 and ("mu K", "every charge broken") not in z3:
            continue
        c = Content(cs[r["key"]])
        for z in r["kept"]:
            if not z["mu from K"]:
                continue
            cl = (c.co[:, c.free] @ np.array(z["x"]) + 3 * c.s * c.co[:, c.tors[0]]) % 9
            on = flat(c, [i for i in c.neu if cl[i] == 0])[0]
            ns = sp.Matrix(c.co[on][:, c.free].tolist()).nullspace()
            w = np.array([[int(a) for a in v * sp.ilcm(*[a.q for a in v])] for v in ns]).T
            g = c.co[:, c.free] @ w
            row = {"key": r["key"], "from K": z["from K"], "on": len(on), "unbroken U(1)": len(ns), "short of masses": {}}
            for t in c.kinds:
                a, b = ([i for i, x in enumerate(c.type) if x == y] for y in (t, bar(t)))
                e = np.array([[1 if not (g[i] + g[j]).any() and (cl[i] + cl[j]) % 9 in (0, 3) else 0 for j in b] for i in a]) if a and b else np.zeros((len(a), len(b)), int)
                n = int((maximum_bipartite_matching(csr_matrix(e)) >= 0).sum()) if e.size else 0
                if t == bar(t):
                    continue
                want = len(b) - (t in (L,))                                       # H_u stays without partner in this count
                ea = sum(x in (t, bar(t)) for x in c.ety) // 2
                if n < want - ea:
                    row["short of masses"][str(t)] = [n, want - ea]
            q, u, d, h = ([i for i, x in enumerate(c.type) if x == y] for y in (*FAM[:3], HU))
            best = 0
            for k in h:                                                           # rank of the up couplings allowed by the unbroken charges, for the best single H_u
                e = np.array([[int(not (g[i] + g[j] + g[k]).any()) for j in u] for i in q])
                best = max(best, int((maximum_bipartite_matching(csr_matrix(e)) >= 0).sum()))
            row["largest rank of up couplings"] = best
            res.append(row)
    seen = {json.dumps(x, sort_keys=True) for x in res}
    res = [json.loads(x) for x in sorted(seen)]
    for x in res:
        print(x)
    json.dump({"note": __doc__, "rows": res}, open(out, "w"), indent=0)


assert ONE and itertools

if __name__ == "__main__":
    main(*sys.argv[1:])
