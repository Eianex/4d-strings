# ruff: noqa: E501, E741
r"""Strings in which every massless scalar has a positive one-loop mass at the point itself: nothing turns on, all masses are exact statements at one loop  (task nosusy-htypes).

Run: python FILE LATTICE FLAT.json COEF.json OUT.json   (FLAT from nosusy_htypes_flat)
"""
import json
import sys
from collections import Counter

import numpy as np
from nosusy_e6_engine import Left, states
from nosusy_htypes_flat import Mass
from nosusy_htypes_vacuum import vacuum
from nosusy_z3_class import algebra

if __name__ == "__main__":
    L, mass, out, n = Left(sys.argv[1]), Mass(sys.argv[3]), [], Counter()
    for o in json.loads(open(sys.argv[2]).read()):
        n["one-line slopes >= 0", o["sm"]] += 1
        if not o["known"]:
            n["mass not known", o["sm"]] += 1
            continue
        n["one or two classes >= 0", o["sm"]] += o["two"] is None or o["two"][0] >= 0
        if o["all"] is not None and o["all"] < 0:
            continue
        n["all D = 0 directions rise", o["sm"]] += 1
        if not o["scalars"]:
            n["no scalar", o["sm"]] += 1
            out.append({"V": o["V"], "sm": o["sm"], "algebra": "".join(x[0] for x in algebra(states(L, tuple(o["V"]), ("gauge",))["gauge"])), "n": None, "scalar weights": 0, "masses": {}})
            continue
        W, m, t, m2, st = vacuum(L, tuple(o["V"]), mass)
        if m.min() <= 0:
            continue
        n["every scalar positive", o["sm"]] += 1
        out.append({"V": o["V"], "sm": o["sm"], "algebra": "".join(x[0] for x in algebra(st["roots"])), "n": st["n"], "scalar weights": len(m), "masses": {str(k): v for k, v in sorted(Counter(np.round(m, 2).tolist()).items())}})
    for k, v in sorted(n.items(), key=str):
        print(k, v)
    print("different (group, N, masses):", len({json.dumps([x["algebra"], x["n"], x["masses"]]) for x in out}))
    with open(sys.argv[4], "w") as f:
        f.write("[\n" + ",\n".join(json.dumps(r) for r in out) + "\n]\n")
