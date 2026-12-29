# ruff: noqa: E501, E741
r"""Is t an exact symmetry?  Its mixed anomalies with all simple groups must be equal mod 3 (all at level one)  (task sixth-shifts, step 3)

A_G = sum over chirals of 2 T (r - 1/2) + 2 C_2 / 2, times two, mod 3; r = class of the field, W has 1.  A class that fails is a symmetry of the massless charges only and is dropped.
Also counts the fractionally charged fields left without a mass in W (the search of sixth_shifts_rclass.py does not ask for them).
Run: python FILE SHORT.json ...
"""
import json
import sys
from collections import Counter

import numpy as np
from sixth_shifts_rclass import Classes, flip, hist
from sixth_shifts_short import dual_coxeter
from sixth_shifts_tests import model


def anomalies(M, C, z):
    cl = C.res(np.array(z)[None], np.arange(len(M.P)))[0].astype(int)
    out = []
    for nm, s in M.al:
        w = np.abs(np.round(M.P @ s[0]).astype(int))                     # for a weight w: 2 T = sum of w^2 / 2 over the components
        t = (w * w * (2 * cl - 1)).sum()                                  # 2 x sum 2T (2 r - 1)
        assert t % 2 == 0
        out.append((nm, int((t // 2 + 2 * dual_coxeter(nm)) % 3)))
    return out


if __name__ == "__main__":
    n = Counter()
    for path in sys.argv[1:]:
        for o in json.load(open(path)):
            if o["classes"]:
                M = model(o["parent"], o, o)
                C = Classes(M)
                for a in o["classes"]:
                    v = anomalies(M, C, a["z"])
                    good = len({x for _, x in v}) == 1
                    n[good] += 1
                    x = sum(int(np.abs(hist(C.res(np.array(a["z"])[None], I)) - flip(hist(C.res(np.array(a["z"])[None], J)))).sum()) for _, _, I, J in C.exo)
                    n["no exotic without a mass in W" if x == 0 else "exotics left"] += 1
                    print(o["parent"], o["n"], o["kY"], o["algebra"], [o[k] for k in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], a["ops"], "mu", a["mu"], "seesaw", a["seesaw"], "exotics left", x)
                    if not good:
                        print("fails", o["parent"], o["n"], o["kY"], o["algebra"], a["ops"], v)
    print(dict(n))
