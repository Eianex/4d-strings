# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6, step 6: every hypercharge along the U(1) of the model. Arguments: steps, first, last (task order6; working files in /tmp/order6)."""

import pickle
import sys
import time
from collections import Counter

import numpy as np
import order6_close as K
import order6_full as f
import order6_hyper as h
import order6_more as M
import wminus_hyper as Hy
import wminus_hyper_all as HA

stop = int(sys.argv[1])
lo, hi = int(sys.argv[2]), int(sys.argv[3])
vis, vecs, hid, ok, net = pickle.load(open("/tmp/order6/z36net.pkl", "rb"))
good, capl = pickle.load(open("/tmp/order6/z36freecls.pkl", "rb"))
SK = np.array([(0, 0)] + [s[0] for s in M.SECT["z3z6"]])
T = K.T
C = Counter()
out = []
t0 = time.time()
allm = [g[:3] for g in good] + capl
for n, (i, x, t) in enumerate(allm[lo:hi], lo):
    P, A = np.r_[vecs[i][0], hid[x][0]], np.r_[vecs[i][1], hid[x][1]]
    m = (round(P @ A) - 1) // 3
    S = [P, 2 * A]
    w, I, c = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t)
    s = f.simple(f.gauge_roots(S))
    oth = []
    for comp in f.components(s):
        r = np.linalg.matrix_rank(s[comp])
        if not any(np.linalg.matrix_rank(np.r_[s[comp], [v]]) == r for v in T):
            oth += [s[k] for k in comp]
    B = Hy.null_int(np.array([*T, *oth]))
    h.BASIS = B
    if len(B) == 0:
        C["noU1"] += 1
        continue
    F, sg = h.forms(w, I)
    d = np.rint(w @ T.T / 6).astype(int)
    X = np.rint(w @ B.T).astype(int)
    q = (d == [1, 0, 1]).all(1)
    u = (d == [-1, 0, 0]).all(1)
    hw = {}
    for z in np.nonzero((d[:, :2] == 0).all(1) & (np.abs(d[:, 2]) == 1))[0]:
        hw.setdefault(tuple(np.rint(2 * w[z]).astype(int).tolist()), []).append(z)
    tops = set()
    for y in np.nonzero(q)[0]:
        for v in np.nonzero(u)[0]:
            for z in hw.get(tuple(np.rint(-2 * (w[y] + w[v])).astype(int).tolist()), ()):
                J = I[[y, v, z]]
                k = SK[J[:, 0]].sum(0)
                e = J[:, 3:6].sum(0) - 6
                if k[0] % 3 == 0 and k[1] % 6 == 0 and e[0] % 18 == 0 and e[1] % 36 == 0 and e[2] % 36 == 0:
                    tops.add((tuple(X[y].tolist()), tuple(X[v].tolist())))
    an = np.rint(B @ (w * (I[:, 2] * I[:, 6])[:, None]).sum(0)).astype(int).tolist()
    sols = set()
    comp = True
    for a, b in tops:
        fd, okk, nn = h.search(F, [(*a, -1), (*b, 4), (*an, 0)], stop)
        comp &= okk
        sols |= set(fd)
    C["sol" if sols else "none", "complete" if comp else "cut"] += 1
    for k in sols:
        y, ky = HA.least(B, k)
        out.append((i, x, t, [str(v) for v in y], str(ky), len(B) - len(k)))
        C["kY", str(ky)] += 1
    if n % 50 == 0:
        print(n, len(B), len(tops), dict((k, v) for k, v in C.items() if k[0] != "kY"), round(time.time() - t0), flush=True)
        pickle.dump(out, open(f"/tmp/order6/z36hy_{lo}.pkl", "wb"))
pickle.dump(out, open(f"/tmp/order6/z36hy_{lo}.pkl", "wb"))
print(C, round(time.time() - t0))
