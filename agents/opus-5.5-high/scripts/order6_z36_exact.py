# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6, step 2: exactly three families with the SU(5) hypercharge (task order6; working files in /tmp/order6)."""

import pickle
import time
from collections import Counter

import numpy as np
import order6_more as M
from order6_full import FAMILY, embed, hyper, netto, table
from origin8_twist import law

vis, vecs, hid, ok, net = pickle.load(open("/tmp/order6/z36net.pkl", "rb"))
hy = [hyper(j) for j in range(6)]
neg = {k: -x for k, x in FAMILY.items()}
a1, a2, b, _ = embed()
T = np.array([np.r_[x, np.zeros(8)] for x in (a1, a2, b)])
t0 = time.time()
out = []
n = 0
worst = 0
for i in range(len(vecs)):
    p, a = vecs[i]
    c = vis[i]
    js = [j for j in range(6) if (c[j] != 0).any() and not any((c[j] == c[l]).all() for l in range(j))]
    for x in np.nonzero(ok[i])[0]:
        P, A = np.r_[p, hid[x][0]], np.r_[a, hid[x][1]]
        m = (round(P @ A) - 1) // 3
        for t in range(3):
            if abs(net[t][i, x]) != 3:
                continue
            w, I, _ = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t)
            n += 1
            if n % 200 == 0:
                worst = max(worst, law(3, w / 6, I[:, 6]))
            for j in js:
                if netto(table(w, I, hy[j])) in (FAMILY, neg):
                    d = np.rint(w @ T.T / 6).astype(int)
                    s = (d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1).astype(int)
                    q = Counter()
                    for k, z in zip(I[:, 0].tolist(), (s * I[:, 6]).tolist()):
                        q[k] += z
                    out.append((i, int(x), t, j, {k: z for k, z in q.items() if z}))
    if i % 300 == 0:
        print(i, n, len(out), worst, round(time.time() - t0), flush=True)
        pickle.dump(out, open("/tmp/order6/z36exact.pkl", "wb"))
pickle.dump(out, open("/tmp/order6/z36exact.pkl", "wb"))
print("done", n, len(out), worst, time.time() - t0)
