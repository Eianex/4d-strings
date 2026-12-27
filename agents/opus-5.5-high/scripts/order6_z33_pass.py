# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""The two copies of the only Z3 x Z3 model that passes the class test: D = 0 with the exact symmetry (task order6; working files in /tmp/order6)."""

import pickle
from collections import Counter

import numpy as np
import order6_class as cl
import order6_close as K
import order6_full as f
import order6_z3z3 as z

vis, tr, three = pickle.load(open("/tmp/order6/z3z3.pkl", "rb"))
G, passed = pickle.load(open("/tmp/order6/z33cls_A.pkl", "rb"))
for pi, q in enumerate(passed):
    i, x, a, b, j = q[:5]
    P = z.model(vis[i], tr[x])
    w, I = z.chiral(*P, a, b)
    S = [2 * p for p in P]
    w2, I2, c = z.half_turn(w, I)
    rows, sing, base = cl.prepare(w2, I2, c, S, j)
    s, st = cl.solve(rows, sing, base, cap=30_000_000)
    Y = np.r_[f.hyper(j), np.zeros(8)]
    print(pi, q[:7], f.group(S))
    print(K.exact_vacua(s, w2, I2, S, Y, cap=10**6))
    if pi == 0:
        # one linear functional forbids it for every pattern?  y.p >= 0 for class 0 singlets, y.t > 0
        G_ = s["G"]
        Ks = s["Ks"]
        while G_.shape[1] < Ks.shape[1]:
            G_ = np.c_[np.repeat(G_, 4, 0), np.tile(np.arange(4), len(G_))]
        v = np.array([u[0] for u in s["sing"]])
        k = np.array([u[1] for u in s["sing"]])
        pat = np.unique((k + G_ @ Ks.T) % 4 == 0, axis=0)
        t = (w2 * (I2[:, 2] * I2[:, 6])[:, None]).sum(0) / 6
        print("t", np.rint(t * 36) / 36, "t2", t @ t)
        from scipy.optimize import linprog

        uni = pat.any(0)
        print("ever class 0", uni.sum(), "of", len(uni))

        ok = 0
        ex = None
        for on in pat:
            u = np.unique(v[on], axis=0)
            r = linprog(np.zeros(16), A_ub=np.r_[-u, [-t]], b_ub=np.r_[np.zeros(len(u)), -1], bounds=[(None, None)] * 16, method="highs")
            ok += r.status == 0
        print("functional exists for", ok, "of", len(pat))
        print("same sign check: n.p = -c t, c>0; charges along t:", Counter(np.sign(np.rint(v @ t * 100)).astype(int).tolist()))
