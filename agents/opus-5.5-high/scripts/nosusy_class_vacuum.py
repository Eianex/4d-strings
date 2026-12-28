# ruff: noqa: E501, E741
r"""The vacuum of the strings whose quark and lepton counts allow every mass: point, unbroken group, exact masses of vectors, fermions, scalars  (task nosusy-class).

Uses the full quartic potential of nosusy_nine_model (roots and F terms included).  The group left is found from the unbroken generators themselves (nosusy_class_group), because roots mix.
Run: python FILE V1 V2 ...  (V = five numbers with commas)  OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from higgs_zero_list import COEF
from nosusy_class_group import content
from nosusy_e6_engine import Left
from nosusy_htypes_flat import Mass
from nosusy_nine_matter import fermion_matrix, vectors
from nosusy_nine_model import String
from nosusy_nine_vacuum import newton, report, solve

if __name__ == "__main__":
    L, mass = Left("E6E6E6A2A2"), Mass(COEF)
    out = []
    for a in sys.argv[1:-1]:
        V = tuple(int(x) for x in a.split(","))
        s = String(L, V, mass)
        x, b, vals = solve(s)
        x = newton(s, x) if x.any() else x
        r, f = report(s, x, b, vals)
        e, U, names, _ = vectors(s, f)
        K = U[:, e < 1e-6]
        _, g, _, U1, _, left = content(s, f)
        r["group left"] = [" ".join(a for a, _ in g), len(U1)]
        r["massless fermions, by half: Dynkin labels, charges, number"] = [[[*map(list, k[0]), list(k[1]), v] for k, v in sorted(h.items(), key=str)] for h in left]
        r["unbroken generators"], r["generators"] = K.shape[1], len(names)
        r["vector masses"] = np.unique(np.round(e[e > 1e-6], 3)).tolist()
        for h in (0, 1):
            M = fermion_matrix(s, f, h)[2]
            sv = np.linalg.svd(M, compute_uv=False)
            r[f"half {h}"] = [len(sv), int((sv > 1e-6).sum()), sorted(Counter(np.round(2 * sv[sv > 1e-6]**2, 1).tolist()).items())]
        print(json.dumps(r), flush=True)
        out.append(r)
    with open(sys.argv[-1], "w") as h:
        h.write("[\n" + ",\n".join(json.dumps(r) for r in out) + "\n]\n")
