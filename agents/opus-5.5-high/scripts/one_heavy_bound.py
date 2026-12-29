# ruff: noqa: E501, E741
r"""Least size that D = 0 leaves to the values in front of the equal heavy families of M41 and M42  (task one-heavy-lowky, step 1)

X = 4 pi^2 alpha' |v|^2, sum X_i p_i = - A / 12, X >= 0, all even neutral fields: linear programme.  Size of a value = .56 sqrt(X / 6).
Run: python one_heavy_bound.py HITS.json OUT.json
"""
import json
import sys

import numpy as np
from scipy.optimize import linprog
from sixth_lattices_tests import model
from sixth_susy_parity import parities

LEAD = {10: {"up": 174, "down": 209, "lepton": 4}, 15: {"up": 4, "lepton": 11}}

if __name__ == "__main__":
    out = []
    for d in json.load(open(sys.argv[1])):
        M = model("a4", d | {"y": np.array(d["y"]), "V": tuple(d["V"])})
        _, X, _ = parities(M)
        for m in d["models"]:
            odd = (X @ np.array(m["z"]) % 2).astype(bool)
            N = M.at["N"][~odd[M.at["N"]]]
            P, A = M.P[N], M.P.sum(0)
            B = np.linalg.svd(np.vstack([P, A]), full_matrices=False)
            B = B[2][B[1] > 1e-6]
            for n, i in LEAD[d["V"][0]].items():
                c = (np.abs(P - M.P[i]).max(1) < 1e-6).astype(float)
                r = linprog(c, A_eq=(P @ B.T).T, b_eq=-B @ A / 12, bounds=(0, None))
                out.append({"V": d["V"], "class": n, "field": i, "least X": round(float(r.fun), 4), "least size": round(.56 * (max(r.fun, 0) / 6)**.5, 3), "total X there": round(float(r.x.sum()), 2)})
                print(out[-1], flush=True)
    json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))
