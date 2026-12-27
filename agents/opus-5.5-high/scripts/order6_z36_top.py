# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6, step 4: families only at the three points of plane 1, with a cubic top allowed for some hypercharge (task order6; working files in /tmp/order6)."""

import pickle
import time
from collections import Counter

import numpy as np
import order6_close as K
import order6_more as M

vis, vecs, hid, ok, net = pickle.load(open("/tmp/order6/z36net.pkl", "rb"))
SK = np.array([(0, 0)] + [s[0] for s in M.SECT["z3z6"]])
T = K.T
t0 = time.time()
C = Counter()
keep = []
n = 0
R8 = M.E8[M.E8N == 2]
T8 = T[:, :8]
dR = np.rint(R8 @ T8.T).astype(int)
R32 = R8[(dR == [1, 0, 1]).all(1)]
for i in range(len(vecs)):
    p, a = vecs[i]
    xy = ((np.rint(R32 @ p) % 6 == 0) & (np.rint(R32 @ a) % 3 == 0)).any()
    for x in np.nonzero(ok[i])[0]:
        P, A = np.r_[p, hid[x][0]], np.r_[a, hid[x][1]]
        m = (round(P @ A) - 1) // 3
        for t in range(3):
            if net[t][i, x] != 3:
                continue
            C["net3"] += 1
            if xy:
                C["X"] += 1
                continue
            w, I, c = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t)
            n += 1
            d = np.rint(w @ T.T / 6).astype(int)
            q = (d == [1, 0, 1]).all(1)
            qb = (d == [0, 1, 1]).all(1)
            k1 = SK[I[:, 0], 0] != 0
            tr = int((I[:, 6] * (q.astype(int) - qb))[k1].sum())
            if tr != 3:
                C["tr", tr] += 1
                continue
            C["tr", 3] += 1
            # cubic top with any Y
            Qi = np.nonzero(q)[0]
            ui = np.nonzero((d == [-1, 0, 0]).all(1))[0]
            hi = np.nonzero((d[:, :2] == 0).all(1) & (np.abs(d[:, 2]) == 1))[0]
            hw = {}
            for z in hi:
                hw.setdefault(tuple(np.rint(2 * w[z]).astype(int).tolist()), []).append(z)
            top = False
            for y in Qi:
                for u in ui:
                    for z in hw.get(tuple(np.rint(-2 * (w[y] + w[u])).astype(int).tolist()), ()):
                        J = I[[y, u, z]]
                        k = SK[J[:, 0]].sum(0)
                        h = J[:, 3:6].sum(0) - 6
                        if k[0] % 3 == 0 and k[1] % 6 == 0 and h[0] % 18 == 0 and h[1] % 36 == 0 and h[2] % 36 == 0:
                            top = True
                            break
                    if top:
                        break
                if top:
                    break
            C["top", top] += 1
            if top:
                keep.append((i, int(x), t))
    if i % 500 == 0:
        print(i, n, len(keep), round(time.time() - t0), flush=True)
print(C)
pickle.dump(keep, open("/tmp/order6/z36top.pkl", "wb"))
