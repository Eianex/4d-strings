# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6, step 3: D = 0, cubic top and class test (half turns of planes 2 and 3) for the SU(5) hypercharge (task order6; working files in /tmp/order6)."""

import pickle
import time
from collections import Counter

import numpy as np
import order6_close as K
import order6_more as M
from order6_full import group

vis, vecs, hid, ok, net = pickle.load(open("/tmp/order6/z36net.pkl", "rb"))
out = pickle.load(open("/tmp/order6/z36exact.pkl", "rb"))
SK = [(0, 0)] + [s[0] for s in M.SECT["z3z6"]]


def sel(I):
    k = np.array([SK[s] for s in I[:, 0]]).sum(0)
    q = I[:, 3:6].sum(0) - 6
    return k[0] % 3 == 0 and k[1] % 6 == 0 and q[0] % 18 == 0 and q[1] % 36 == 0 and q[2] % 36 == 0


res = []
t0 = time.time()
for i, x, t, j, q in out:
    P, A = np.r_[vecs[i][0], hid[x][0]], np.r_[vecs[i][1], hid[x][1]]
    m = (round(P @ A) - 1) // 3
    w, I, c1 = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t)
    w2, I2, c2 = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t, pl=2)
    S = [P, 2 * A]
    r = K.judge(w, I, S, j, [c1], sel)
    r2 = K.judge(w2, I2, S, j, [c2], sel)
    r["cls"] += r2["cls"]
    r["last"] += r2["last"]
    r["exact"] += r2["exact"]
    r["q"] = {SK[a]: b for a, b in q.items()}
    r["id"] = (i, x, t, j)
    r["grp"] = group(S)
    res.append(r)
    if len(res) % 100 == 0:
        print(len(res), time.time() - t0, flush=True)
        pickle.dump(res, open("/tmp/order6/z36cls.pkl", "wb"))
pickle.dump(res, open("/tmp/order6/z36cls.pkl", "wb"))
print("done", len(res), time.time() - t0)


def where(q):
    a = sum(v for k, v in q.items() if k[0])
    b = sum(v for k, v in q.items() if not k[0] and k[1])
    u = q.get((0, 0), 0)
    return ("plane1 pts", a, "k1=0", b, "U", u)


C = Counter((where(r["q"]), "D0" if r["fi"] and not r["extra"] else "noD0", bool(r["top"]), any(c > 0 for c in r["cls"]), any(c < 0 for c in r["cls"])) for r in res)
for k, v in sorted(C.items(), key=str):
    print(v, k)
for r in res:
    if any(c for c in r["cls"]):
        print(r)
