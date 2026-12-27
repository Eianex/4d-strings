# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6, step 8: which part of each kind sits at the three points (task order6; working files in /tmp/order6)."""

import pickle
from collections import Counter

from order6_z36_end import *

SK = [(0, 0)] + [s[0] for s in M.SECT["z3z6"]]
res = pickle.load(open("/tmp/order6/z36hycls.pkl", "rb"))
C = Counter()
mod3 = Counter()
seen = Counter()
for q in res:
    i, x, t, Ys, ky, free = q[:6]
    P, A = np.r_[vecs[i][0], hid[x][0]], np.r_[vecs[i][1], hid[x][1]]
    m = (round(P @ A) - 1) // 3
    S = [P, 2 * A]
    Y = np.array([float(Fr(s)) for s in Ys])
    w, I, c = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t)
    d = np.rint(w @ T.T / 6).astype(int)
    y = np.rint(w @ Y * 1000).astype(int)
    r = {}
    for k, (a, yy) in dict(Q=((1, 0, 1), 1), u=((0, 1, 0), -4), d=((0, 1, 0), 2), L=((0, 0, 1), -3), e=((0, 0, 0), 6)).items():
        cc = (a[1], a[0], a[2])
        s = ((d == a).all(1) & (y == 1000 * yy)).astype(int) - ((d == cc).all(1) & (y == -1000 * yy))
        p1 = np.array([SK[z][0] != 0 for z in I[:, 0]])
        s = s * I[:, 6]
        r[k] = (int(s[p1].sum()), int(s[~p1].sum()))
    C[tuple(r.items())] += 1
    seen[tuple(v[1] % 3 == 0 and v[0] == 3 for v in r.values())] += 1
for k, v in C.most_common(30):
    print(v, k)
print(seen, len(res))
