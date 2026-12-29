# ruff: noqa: E501, E741
"""Fields of M30 that survive in M32 (daughter with one order 3 shift) and the conditions on the doublet of the bottom there  (task m30-direction)

Survivors: same left momentum, right momentum and H momentum.  Labels m123: number of the field in m30_values; n123: new field, number in the model of sixth_shifts_tests.
All by charges (fine rule); only singlets of the hidden SU(3) x SU(4) kept in sixth_shifts.json are on.
Run: python m30_to_m32.py CACHE.pkl
"""
import itertools
import json
import pickle
import sys
from collections import Counter

import numpy as np
from sixth_shifts_orders import least
from sixth_shifts_right import FINE
from sixth_shifts_tests import model
from sixth_susy_orders import ints
from sixth_susy_parity import parities

ms, tab, W, E = pickle.load(open(sys.argv[1], "rb"))
s, M, odd = ms.s, ms.M, ms.odd
d = json.load(open("../data/sixth_shifts.json"))
o = d["two hidden groups kept whole"]["every pair massive"]
r = next(x for x in d["parity"] if x["l"] == o[0]["l"] and x["k"] == o[0]["k"] and abs(x["kY"] - 7 / 3) < 1e-3)
D = model("S1", r, r)
key = lambda P, k, h: tuple(np.round(np.r_[P, k, h] * 1000).astype(int) + 0)      # noqa: E731
at = {key(D.P[i], D.k[i], D.h[i]): i for i in range(len(D.P))}
surv = {int(ms.perm[i]): at[key(M.P[i], M.k[i], M.h[i])] for i in range(len(M.P)) if key(M.P[i], M.k[i], M.h[i]) in at}
back = {v: k for k, v in surv.items()}
nm = lambda i: f"m{back[i]}" if i in back else f"n{i}"                              # noqa: E731
print("fields of M30 that survive", len(surv), "of", len(M.P), "; fields of M32", len(D.P), "; survivors by sector", Counter(int(s.k[i]) for i in surv))
a30 = {"Q": s.comp(("3", 2, 1), (1, 0), 1), "u": s.comp(("3b", 1, -4), (-1, 0), 0), "d": s.comp(("3b", 1, 2), (-1, 0), 0), "e": s.comp(("1", 1, 6), (0, 0), 0), "L": s.comp(("1", 2, -3), (0, 0), -1)}
for k, l in [*((k, [i for i in l if odd[i]]) for k, l in a30.items()), ("H_u", tab["H", 0][0]), ("H_d", tab["H", 0][1]), ("neutral even", E)]:
    print(k, "kept (6 Y in M32)", [(i, round(float(6 * s.P[i] @ D.Y), 1)) for i in l if i in surv], "lost", [i for i in l if i not in surv])
X, w, a = ints(D.X), D.P.shape[1], D.at
_, X2, _ = parities(D)
print("anomalous U(1): largest |sum of charges|", np.abs(D.P.sum(0)).max())


def ok(t):
    v = X[list(t)].sum(0)
    return (not v[:w].any()) and FINE.ok(v[w:w + 8], v[w + 8:])


for x in o[:2]:
    od = (X2 @ np.array(x["z"]) % 2).astype(bool)
    S = np.vstack([D.al[int(c.split(":")[1])][1] for c in x["kept"]])
    on = [int(i) for i in a["N"][~od[a["N"]]] if np.abs(D.P[i] @ S.T).max() < 1e-6]
    Hu, Hd = a["Hu-"][~od[a["Hu-"]]], a["L+"][~od[a["L+"]]]
    print("== parity", x["z"], "neutral values allowed", len(on), "H_d", [nm(i) for i in Hd])
    for i in Hu:
        print("  mass orders of H_u", nm(i), [least(D, [np.array([i]), np.array([j])], np.array(on), 12)[0] for j in Hd])
    b = surv[154]
    for h in Hu:
        print("  H_u", nm(h), "with H_d m154: one value", [nm(v) for v in on if ok((h, b, v))], "two", [(nm(v), nm(u)) for v, u in itertools.combinations_with_replacement(on, 2) if ok((h, b, v, u))])
    e, L = a["e"][od[a["e"]]], a["L-"][od[a["L-"]]]
    print("  lepton mass with H_d m154 and one value:", [(nm(i), nm(j), nm(v)) for i in e for j in L for v in on if ok((i, j, b, v))])
    Q, dd, u = a["Q-"][od[a["Q-"]]], a["d"][od[a["d"]]], a["u"][od[a["u"]]]
    print("  three-field down masses", [(nm(i), nm(j), nm(h)) for i in Q for j in dd for h in Hd if ok((i, j, h))], "up", [(nm(i), nm(j), nm(h)) for i in a["Q+"][od[a["Q+"]]] for j in u for h in Hu if ok((i, j, h))])
