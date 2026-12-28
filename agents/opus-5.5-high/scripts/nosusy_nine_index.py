# ruff: noqa: E501, E741
r"""Index of quarks and leptons by half for all the strings with three families in which every flat direction rises  (task nosusy-nine; written after the nine were seen, not reserved).
Run: python FILE SCAN.json VACUA.json      (VACUA: data/nosusy_half_order3_vacua.json)
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_e6_parity import nets
from nosusy_e6_scan import orient
from nosusy_half_order3 import solutions
from nosusy_nine_forces import em
from nosusy_nine_table import NAMES
from nosusy_z3_class import algebra

if __name__ == "__main__":
    L = Left("E6E6E6A2A2")
    kind = {tuple(o["V"]): o["kind"] for o in json.loads(open(sys.argv[2]).read())}
    c, least = Counter(), Counter()
    for o in json.loads(open(sys.argv[1]).read()):
        V = tuple(o["V"])
        if V not in kind:
            continue
        s = states(L, V, ("gauge", "fermion"))
        al, p, h = algebra(s["gauge"]), s["fermion"][1], s["fermion"][0][:, 1]
        best = None
        for i, w, e in solutions(o):
            a, Y = al[w][1], np.round(60 * np.array(e["Y"])) / 60 * 0 + np.array(e["Y"])
            cc, _ = orient(p, al[i][1], a)
            x = em({(NAMES.get(q) or f"({q[0]},{q[1]},{q[2]:g})"): v for q, v in nets(p[h == 0], cc, a, Y).items()})
            q, l = sum(abs(v) for k, v in x.items() if k[0] == "3"), sum(abs(v) for k, v in x.items() if k[0] == "1")
            best = min(best or (99, 99), (q, l))
        c[kind[V], best[0] > 0, best[1] > 0] += 1
        least[kind[V], best[0]] += 1
    print("(vacuum, some quark massless by the index, some charged lepton): strings")
    for k, v in sorted(c.items()):
        print("  ", k, v)
    print(sorted(least.items()))
