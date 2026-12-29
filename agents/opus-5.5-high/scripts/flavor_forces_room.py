# ruff: noqa: E501, E741
r"""How far below M_s may the ordinary extra pairs of each string sit, on average, if the three forces are to meet?  (task flavor-forces, step 2b)

Linear programme of flavor_forces_confine.py with one more unknown tau0: every extra pair has tau >= tau0 (in mean for its kind).  The largest tau0 gives m / M_s = exp(-2 pi tau0).
d and u pairs and the weak triplets stay free (they are the ones the forces need light).
Run: python flavor_forces_room.py OUT.json
"""
import json
import sys

import numpy as np
from flavor_forces_confine import DATA, SU2, system
from scipy.optimize import linprog

if __name__ == "__main__":
    out, seen = [], set()
    for w in DATA:
        k = (w["case"], w["kind"])
        if k not in SU2 or w["kY"] < 3 or w["forces, forced pairs"]["range of 1/a with error 0.3"] is None or k in seen:
            continue
        seen.add(k)
        P = [(*a.split(" | "), n[0]) for a, n in w["pairs (n, never massive)"].items()]
        num = {a: n for a, _, n in P}
        for err, susy in ((.3, 91.19), (2., 3000.)):
            row = {}
            for x in np.arange(1, 6.05, .5):
                names, A, b, bnd, t, g = system(w["kY"], P, x, SU2[k], error=err, susy=susy)
                n = [num.get(a) if not a.startswith("S fl") else SU2[k][int(a.split()[-1])] for a in names]
                n = [0 if a.startswith("trip") else z for a, z in zip(names, n, strict=True)]
                low = np.c_[-np.eye(len(names)), np.array(n, float)]   # n tau0 <= tau
                M = np.vstack([np.c_[A, np.zeros(len(A))], low])
                r = linprog(np.r_[np.zeros(len(names)), -1], A_ub=M, b_ub=np.r_[b, np.zeros(len(names))], bounds=[*bnd, (0, None)])
                if r.status == 0:
                    row[round(float(x), 1)] = round(float(np.exp(-2 * np.pi * r.x[-1])), 3)
            out.append({"case": k[0], "kind": k[1], "kY": w["kY"], "extra pairs": {a: int(z) for a, z in zip(names, n, strict=True) if z}, "error": err, "superpartners GeV": susy, "least mean mass / M_s at 1/alpha": row})
            print(json.dumps(out[-1]), flush=True)
    json.dump(out, open(sys.argv[1], "w"))
