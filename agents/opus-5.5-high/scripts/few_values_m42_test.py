# ruff: noqa: E501, E741
r"""M42, test of the method: the smallest sets of few_values_faces.py against the forces, and T_em / T_3 against 1 + k_Y  (task m42-few-values, step 2)

Sizes: D = 0 fixes all but the free scales, which are then moved to lower the error of the forces (guarded_build_sizes.ascend); masses with the right factor for the first value (R10641); a pair without a term up to 5 values gets the largest mass its charges allow; None: no mass at any order.
Run: python FILE FACES.pkl OUT.json [number of sets]
"""
import json
import pickle
import sys
from types import SimpleNamespace

import few_values as V
import guarded_build_sizes as sizes
import m43_proton as Q
import numpy as np
from guarded_build_sets import kinds, recentre
from low_ky_orders import Light

sizes.Fields = lambda M, odd: Light(M)                                  # units of 1/360 (fifths of A4)

if __name__ == "__main__":
    M, D, Z = V.string("M42")
    good = [r for r in pickle.load(open(sys.argv[1], "rb")) if not r["lonely"] and r["parity"] == 0]
    good.sort(key=lambda r: (r["free"] - len(r["equations"]), r["free"], len(r["on"])))
    out, n = [], int(sys.argv[3]) if len(sys.argv) > 3 else 12
    for r in good[:n]:
        odd = Z[r["parity"]]
        S = SimpleNamespace(M=M, odd=odd, light=next(t[3][0] for t in kinds(M, odd) if t[:3] == ("(1,2)", 3., False)), kY=D["kY"], r=None)
        X = recentre(M, r["on"])
        if X is None:
            continue
        K = Q.Bound(S, r["on"], 5)
        x = np.clip(np.array([X[f] for f in r["on"]]), 1e-8, 6)
        sp = K.at(x)
        miss = {}
        for s in sp:
            if s[3] is None:
                miss[f"{s[0]} {s[1]:g}"] = miss.get(f"{s[0]} {s[1]:g}", 0) + 1
        o = {"on": r["on"], "free scales": r["free"], "clash": r["clash"], "F equations with terms": r["terms"], "pairs": len(sp), "pairs without a mass at any order": miss, "X": [round(float(v), 3) for v in x]}
        for ms, mf in ((1e10, 3e3), (1e10, 1e6)):
            Q.GAUGINO = Q.HIGGSINO = mf
            o[f"error (factor 1, 3, 10), m_S {ms:.0e}, gauginos {mf:.0e}"] = [round(sizes.error(sp, D["kY"], ms, f, 5)[0], 2) for f in (1., 3., 10.)]
        out.append(o)
        print(o, flush=True)
    print({k: len(A) for *k, A, B in [(*t[:3], t[3], t[4]) for t in kinds(M, Z[0])] for k in [str(k)]})
    json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))
