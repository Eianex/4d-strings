# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z6-I with its line: D = 0, cubic top and class test for the SU(5) hypercharge (task order6; working files in /tmp/order6)."""

import pickle
import time
from collections import Counter

import numpy as np
import order6_close as K
import order6_more as M
from order6_full import embed, group

eps = embed()[3]


def sel6i(I):  # T-sector k sum 0 mod 6 and R charges sum (1,1,1)*6 modulo the order 6,6,3
    q = I[:, 3:6].sum(0)
    k = [0 if s == 0 else M.SECT["z6i"][s - 1][0][0] for s in I[:, 0]]
    n = [x for x, kk in zip(I[:, 1], k) if x >= 0 and kk]
    return sum(k) % 6 == 0


vis, hid, out = pickle.load(open("/tmp/order6/z6i.pkl", "rb"))
res = []
t0 = time.time()
for i, x, t, j in out:
    c = vis[i]
    p, a = M.lift(c[:, 0], 6) @ eps, M.lift(c[:, 1], 3) / 2 @ eps
    P, A = np.r_[p, hid[x][0]], np.r_[a, hid[x][1]]
    w, I, cl = M.chiral("z6i", (P, 0 * P), A)
    d = np.rint(w @ K.T.T / 6).astype(int)
    s = ((d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1).astype(int)) * I[:, 6]
    q = Counter()
    for k, n, z in zip(I[:, 0].tolist(), I[:, 1].tolist(), s.tolist()):
        if z:
            q[(M.SECT["z6i"][k - 1][0][0] if k else "U"), n] += z
    r = K.judge(w, I, [P, 2 * A], j, [cl], sel6i)
    r["q"] = {a: b for a, b in q.items() if b}
    r["id"] = (i, x, t, j)
    r["grp"] = group([P, 2 * A])
    res.append(r)
print(time.time() - t0)
pickle.dump(res, open("/tmp/order6/z6icls.pkl", "wb"))
C = Counter((str(sorted(r["q"].items(), key=str)), r["fi"], r["extra"] > 0, bool(r["top"]), str(r["last"]) if not r["cls"][0] > 0 else "PASS", str(r["exact"])[:200]) for r in res)
for k, v in sorted(C.items(), key=str):
    print(v, k)
