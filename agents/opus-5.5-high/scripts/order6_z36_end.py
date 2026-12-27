# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6, step 7: D = 0 and class test with the hypercharges of step 6 (task order6; working files in /tmp/order6)."""

import glob
import pickle
import time
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import order6_class as cl
import order6_close as K
import order6_full as f
import order6_more as M

T = K.T


def prep(w, I, c, S, Y6, den):
    rows = []
    r = 6 * f.gauge_roots(S)
    for x, k, m in [*zip(w, c.tolist(), I[:, 6].tolist()), *((v, 0, -1) for v in r)]:
        a = np.rint(T @ x / 6).astype(int).tolist()
        y = round(x @ Y6 * 1.0)  # den * 6Y
        if min(a) < 0:
            continue
        y = Fr(y, den)
        y = int(y) if y.denominator == 1 else y
        if (*a, y) == (0, 0, 0, 0) or (m < 0 and tuple(a) in ((1, 1, 0), (0, 0, 2)) and y == 0):
            continue
        rows.append(((*a, y), tuple(np.rint(2 * x).astype(int).tolist()), k, m))
    sing = [(tuple(np.rint(2 * x).astype(int).tolist()), k, i) for i, (x, k) in enumerate(zip(w, c.tolist())) if (np.abs(T @ x) < 1e-6).all() and abs(x @ Y6) < 1e-6]
    return rows, sing, [tuple(np.rint(12 * x).astype(int).tolist()) for x in T]


if __name__ == "__main__":
    vis, vecs, hid, ok, net = pickle.load(open("/tmp/order6/z36net.pkl", "rb"))
    C = Counter()
    res = []
    t0 = time.time()
    for fn in sorted(glob.glob("/tmp/order6/z36hy_*.pkl")):
        for i, x, t, Ys, ky, free in pickle.load(open(fn, "rb")):
            P, A = np.r_[vecs[i][0], hid[x][0]], np.r_[vecs[i][1], hid[x][1]]
            m = (round(P @ A) - 1) // 3
            S = [P, 2 * A]
            yy = [Fr(s) for s in Ys]
            Y = np.array([float(s) for s in yy])
            w, I, c = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t)
            v = w @ Y
            den = next(d for d in range(1, 2000) if np.abs(v * d - np.rint(v * d)).max() < 1e-7)
            _, fi, un, rk = f.flat(w, I, S, Y)
            ex = len(K.extra(un, Y))
            r = []
            kinds = set()
            for pl in (1, 2):
                w2, I2, c2 = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t, pl=pl)
                rows, sing, base = prep(w2, I2, c2, S, Y * den, den)
                try:
                    s, st = cl.solve(rows, sing, base, cap=3_000_000)
                except RuntimeError as e:
                    r.append(("cap", str(e)[:60], None))
                    continue
                r.append((len(s["G"]) if s else 0, str(st[-1][0]), str(K.exact_vacua(s, w2, I2, S, Y)) if s else None))
            res.append((i, x, t, Ys, ky, free, fi, ex, rk, r, f.group(S)))
            C[ky, bool(fi), ex == 0, tuple(str(z[0] > 0) if z[0] != "cap" else "cap" for z in r), r[0][1]] += 1
    for k, v in sorted(C.items(), key=str):
        print(v, k)
    for q in res:
        if any(z[0] == "cap" or z[0] > 0 for z in q[9]):
            print(q)
    pickle.dump(res, open("/tmp/order6/z36hycls.pkl", "wb"))
    print(round(time.time() - t0))
