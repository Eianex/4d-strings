# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6, step 5: class test without fixing the hypercharge (task order6; working files in /tmp/order6)."""

import pickle
import time
from collections import Counter

import numpy as np
import order6_class as cl
import order6_more as M

vis, vecs, hid, ok, net = pickle.load(open("/tmp/order6/z36net.pkl", "rb"))
keep = pickle.load(open("/tmp/order6/z36top.pkl", "rb"))
C = Counter()
good = []
capl = []
t0 = time.time()
for n, (i, x, t) in enumerate(keep):
    P, A = np.r_[vecs[i][0], hid[x][0]], np.r_[vecs[i][1], hid[x][1]]
    m = (round(P @ A) - 1) // 3
    w, I, c = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t)
    try:
        s, st = cl.solve_free(w, I, c, [P, 2 * A], cap=1_000_000)
    except RuntimeError:
        C["cap"] += 1
        capl.append((i, x, t))
        continue
    if s:
        C["pass"] += 1
        good.append((i, x, t, len(s["G"])))
    else:
        C["fail", st[-1][0]] += 1
    if n % 100 == 0:
        print(n, dict(C), round(time.time() - t0), flush=True)
        pickle.dump((good, capl), open("/tmp/order6/z36freecls.pkl", "wb"))
print(n, dict(C), round(time.time() - t0))
pickle.dump((good, capl), open("/tmp/order6/z36freecls.pkl", "wb"))
