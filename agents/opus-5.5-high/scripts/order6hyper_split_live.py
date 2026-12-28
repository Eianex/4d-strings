# ruff: noqa: E501, E731, E741
r"""Numbers of the split models (colour and weak in different E8) that pass the judge: extra pairs, forces, places of the families, plain count of F = 0 (task order6-hyper, point 3).
Run: python FILE REPS.pkl OUT.json NUMBER [NUMBER ...]     numbers of the representatives to do again (whole charges, k_Y = 17/3)
"""

import json
import pickle
import sys
from fractions import Fraction as Fr

import numpy as np
import order6_z3z3 as z
import order6hyper_forces as Fo
import order6hyper_judge as J
import order6hyper_lattice as lat
import order6hyper_live as live
import order6hyper_split_judge as sj
from order6hyper_split_top import T, model

if __name__ == "__main__":
    with open(sys.argv[1], "rb") as fh:
        reps = pickle.load(fh)
    out = []
    for n in map(int, sys.argv[3:]):
        t, u, c, r, a, b = reps[n]
        P = model(t, u, c, r)
        w, I = z.chiral(*P, a, b)
        F, sg = lat.fields(w, I[:, 2] * I[:, 6])
        y, _ = lat.exact(F, lat.dominant(sj.pick(P), [2 * p for p in P]))
        for j in lat.order(y, w, sg):
            if J.judge(P, a, b, y[j])[0] != "LIVE":
                continue
            e = {"number": n, "P1, P2, A x2": [np.rint(2 * p).astype(int).tolist() for p in P], "torsion": [int(a), int(b)], "colour and weak roots": T.astype(int).tolist(), **live.numbers(P, a, b, y[j])}
            for ms in (1e3, 3e3, 1e5):
                e[f"miss {ms:g} GeV"] = round(Fo.miss(Fr(e["k_Y"]), e["pairs"], ms)[0], 3)
            out.append(e)
            print(n, e["group"], "k", e["k_Y"], e["pairs"], e["other charges"], "miss", e["miss 3000 GeV"], "F", e["class 0, class 2, broken"], e["F count"], e["families"], flush=True)
    with open(sys.argv[2], "w") as fh:
        fh.write(json.dumps(out, separators=(",", ":")) + "\n")
