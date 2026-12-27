# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z6: how the d classes split in the nine models with SU(5) hypercharge, triplet and top (task order6; working files in /tmp/order6)."""

import pickle
from collections import Counter

import numpy as np
import order6_class as cl
import order6_more as M

R = pickle.load(open("/tmp/order6/z36cls.pkl", "rb"))
vis, vecs, hid, ok, net = pickle.load(open("/tmp/order6/z36net.pkl", "rb"))
for r in R:
    p = r["q"]
    if not (sum(v for k, v in p.items() if k[0]) == 3 and len(p) == 1 and r["fi"] and not r["extra"] and r["top"]):
        continue
    if (2, 0) not in p and (1, 0) not in p:
        continue
    i, x, t, j = r["id"]
    P, A = np.r_[vecs[i][0], hid[x][0]], np.r_[vecs[i][1], hid[x][1]]
    m = (round(P @ A) - 1) // 3
    for pl in (1, 2):
        w, I, c = M.chiral("z3z6", (2 * A, P), None, 6 * m + 24 * t, pl=pl)
        rows, sing, base = cl.prepare(w, I, c, [P, 2 * A], j)
        K = lambda q: cl.KIND.get(q)
        cc = lambda q: (q[1], q[0], q[2], -q[3])
        sub = [q for q in rows if (K(q[0]) or K(cc(q[0]))) in ("Q", "u", "e")]
        dr = [q for q in rows if (K(q[0]) or K(cc(q[0]))) == "d"]
        try:
            s, st = cl.solve(sub, [(q[1], q[2], 0) for q in dr], base)
        except RuntimeError:
            print(r["id"], pl, "cap")
            continue
        if not s:
            print(r["id"], pl, "none", st)
            continue
        G = s["G"]
        Ks = s["Ks"]
        while G.shape[1] < Ks.shape[1]:
            G = np.c_[np.repeat(G, 4, 0), np.tile(np.arange(4), len(G))]
        C = Counter()
        k = np.array([q[2] for q in dr])
        v = (k + G @ Ks.T) % 4
        sg = np.array([q[3] * (1 if K(q[0]) == "d" else -1) for q in dr])
        con = np.array([K(q[0]) != "d" for q in dr])
        v = np.where(con, (2 - v) % 4, v)
        D = np.stack([((v == e) * sg).sum(1) for e in range(4)], 1)
        print(r["id"], pl, len(G), Counter(tuple(sorted(z)) for z in D.tolist()).most_common(8))
        print("   mod 3 zero:", int(((D % 3) == 0).all(1).sum()), "of", len(D))
