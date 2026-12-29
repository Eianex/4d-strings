# ruff: noqa: E501, E741
r"""Which Q, u and their mirrors are odd in every matter parity of M43: can an extra odd pair take one of the two equally heavy up quarks?  (task m43-proton, step 2)

Run: python FILE OUT.json WINDOW.json
"""

import json
import sys

import numpy as np
from b_plus_l_search import left, lost
from m43_proton import String
from sixth_susy_parity import Even, parities

S = String(sys.argv[2])
M = S.M
a = M.at
_, X, Z = parities(M)
print(len(Z))
tc = [(int(a["Q+"][i]), int(a["u"][j]), int(a["Hu-"][h])) for i, j, h in M.cubic(a["Q+"], a["u"], a["Hu-"])]
print("cubic QuHu, no parity", tc)
seen = {}
fam = np.concatenate([a["N"], *[a[k] for k in ("Q+", "u", "d", "L+", "e", "Hu-")]])
ks = ("Q+", "~Q-", "u", "~u", "d", "~d", "L-", "Hu+", "e", "~e")
memo = {}
for z in Z:
    odd = (X @ z % 2).astype(bool)
    t = [x for x in tc if odd[x[0]] and odd[x[1]] and not odd[x[2]]]
    o = {k: tuple(int(i) for i in a[k] if odd[i]) for k in ks}
    kk = odd[a["N"]].tobytes()
    if kk not in memo:
        v = Even(M, odd, [])
        ok = len(v.p) and v.solvable()
        memo[kk] = (True, left(v.prepare()), tuple(lost(v, odd))) if ok else (False, None, None)
    key = (tuple(sorted(o.items())), tuple(t), int((~odd[a["N"]]).sum()), memo[kk])
    seen.setdefault(key, []).append(z.tolist())
for k, v in seen.items():
    print(len(v), dict(k[0]), "cubic", k[1], "even N", k[2], "D=0,U1 left,lost", k[3])
json.dump([[repr(k), v] for k, v in seen.items()], open(sys.argv[1], "w"))
