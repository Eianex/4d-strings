# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z3 with one line, general hypercharge, step 1: families at the points of one line-free plane and a cubic top allowed for some hypercharge (task order6; working files in /tmp/order6)."""

import pickle
import time
from collections import Counter

import numpy as np
import order6_close as K
import order6_z3z3 as z

vis, tr, three = pickle.load(open("/tmp/order6/z3z3.pkl", "rb"))
T = K.T
if __name__ == "__main__":
    print(type(three), len(three), three[:2] if isinstance(three, list) else list(three.items())[:2])
C = Counter()
keep = []
t0 = time.time()


def spec(i, x, a, b, e):
    P = z.model(vis[i], tr[x])
    if e:
        P = [P[1], P[0], P[2]]
        a, b = -a, -b
    return P, z.chiral(*P, a, b)


if __name__ == "__main__":
    L = []
    for g, h, a, b, nn, dd in three:
        A = dd.get((1, 0), 0) + dd.get((2, 0), 0)
        B = dd.get((0, 1), 0) + dd.get((0, 2), 0)
        if (abs(A) == 1 and not B) or (abs(B) == 1 and not A):
            L += [(i, x, a, b) for i in g for x in h]
    print("candidates", len(L), flush=True)
    for n, e4 in enumerate(L):
        i, x, a, b = e4
        P, (w, I) = spec(i, x, a, b, 0)
        if n == 0:
            print(w.shape, I[:2])
        d = np.rint(w @ T.T / 6).astype(int)
        q = (d == [1, 0, 1]).all(1)
        qb = (d == [0, 1, 1]).all(1)
        s = (q.astype(int) - qb) * I[:, 2] * I[:, 6]
        for e, secs in ((0, (1, 2)), (1, (3, 4))):
            k = int(s[np.isin(I[:, 0], secs)].sum())
            if abs(k) != 3 or s.sum() != k:
                continue
            C["tr", e] += 1
            sg = k // 3
            Q = np.nonzero(q if sg > 0 else qb)[0]
            U = np.nonzero((d == ([-1, 0, 0] if sg > 0 else [0, -1, 0])).all(1))[0]
            hw = {}
            for y in np.nonzero((d[:, :2] == 0).all(1) & (np.abs(d[:, 2]) == 1))[0]:
                hw.setdefault(tuple(np.rint(2 * w[y]).astype(int).tolist()), []).append(y)
            top = False
            for y in Q:
                for u in U:
                    for h in hw.get(tuple(np.rint(-2 * (w[y] + w[u])).astype(int).tolist()), ()):
                        J = I[[y, u, h]]
                        if ((J[:, 3:6].sum(0) - 3) % 9 == 0).all() and sum(np.array([(0, 0), *z.SEC][r]) for r in J[:, 0]).tolist()[0] % 3 == 0:
                            top = True
                            break
                    if top:
                        break
                if top:
                    break
            C["top", e, top] += 1
            if top:
                keep.append((i, x, a, b, e))
        if n % 4000 == 0:
            print(n, dict(C), round(time.time() - t0), flush=True)
            pickle.dump(keep, open("/tmp/order6/z33top.pkl", "wb"))
    print(C, round(time.time() - t0))
    pickle.dump(keep, open("/tmp/order6/z33top.pkl", "wb"))
