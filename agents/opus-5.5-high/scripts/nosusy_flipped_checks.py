# ruff: noqa: E501, E741
"""Masses of the scalars 10 and 10bar (and of the steepest field) with another torus of the right side (seed) and a finer grid.   Run: python FILE EVEN.json M_DIR      (m2 of nosusy_sixth_masses in M_DIR/mA.json ..)"""
import json
import sys

import numpy as np
from nosusy_flipped import NAMES
from nosusy_sixth_right import Current
from nosusy_sixth_torus import Torus, scalars
from turn_theorem_sixh import Six

if __name__ == "__main__":
    rows = {NAMES.get(tuple(x["i"])): x for x in json.load(open(sys.argv[1]))["rows"]}
    for n in "ABCDE":
        r, z = rows[n], json.load(open(f"{sys.argv[2]}/m{n}.json"))["rows"]
        M = Six([np.array(x) for x in r["v"]], [np.array(x) for x in r["u"]])
        k5 = next(i for i, x in enumerate(z[0]["dynkin"]) if len(x) == 4)
        ten = [q for q in z if sorted(np.abs(q["dynkin"][k5]).tolist()) != [0, 0, 0, 0] and (q["weights"] % 10 == 0) and q["dynkin"][k5] in ([0, 1, 0, 0], [0, 0, 1, 0], [1, -1, 1, 0], [0, 1, -1, 1], [1, 0, -1, 1], [-1, 0, 1, 0], [-1, 1, -1, 1], [0, -1, 0, 1], [1, 0, 0, -1], [-1, 1, 0, -1], [0, -1, 1, -1], [0, 0, -1, 0], [0, 1, 0, -1], [1, -1, 0, 1], [1, 0, -1, 0], [0, -1, 1, 0], [0, 0, 1, -1], [-1, 0, 0, 1], [1, -1, 1, -1], [0, 1, -1, 0])]
        seen = set()
        for q in [min(z, key=lambda q: q["m2"][0]), *ten]:
            key = q["sector"][0], round(q["m2"][0], 2)
            if key in seen:
                continue
            seen.add(key)
            K = next(k for (a, b, *_), (w, k) in scalars(M).items() if [a, b] == q["sector"] and np.abs(w - q["w"]).max() < 1e-4)
            out = []
            for seed, node in ((0, (10, 10, 8)), (5, None)):
                X, mis, _, _ = Torus(M, node).mass(np.array(q["w"]), key[0], K, Current(M.x, M.S0[1:], M.order, seed=seed))
                out.append((round(float(np.linalg.eigvalsh(X)[0]), 3), round(float(mis), 4)))
            print(n, "power", key[0], "SU(5)", q["dynkin"][k5], "weights", q["weights"], "| m2", round(q["m2"][0], 3), "| finer grid, other torus (m2, misfit)", out, flush=True)
