# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z3: D = 0 and class test for the SU(5) hypercharge. Arguments: A, B, U or mix, and 1 or 2 for the plane of the half turn (task order6; working files in /tmp/order6)."""

import pickle
import sys
import time
from collections import Counter, defaultdict

import numpy as np
import order6_class as cl
import order6_full as f
import order6_z3z3 as z

vis, tr, three = pickle.load(open("/tmp/order6/z3z3.pkl", "rb"))
ex = pickle.load(open("/tmp/order6/z33exact.pkl", "rb")) + pickle.load(open("/tmp/order6/z33exactB.pkl", "rb"))
only, sw = sys.argv[1], sys.argv[2] == "2"
a1, a2, b0, _ = f.embed()
zz = np.zeros(8)
T = np.array([np.r_[v, zz] for v in (a1, a2, b0)])
K = {(1, 0, 1, 1): "Q", (0, 1, 1, -1): "Q", (0, 1, 0, -4): "u", (1, 0, 0, 4): "u", (0, 1, 0, 2): "d", (1, 0, 0, -2): "d", (0, 0, 1, -3): "L", (0, 0, 1, 3): "L", (0, 0, 0, 6): "e", (0, 0, 0, -6): "e"}
C = Counter()
G = defaultdict(list)
t0 = time.time()
passed = []
memo = {}
for i, x, a, b, j, kind, u, oo in ex:
    if kind != only:
        continue
    P = z.model(vis[i], tr[x])
    if not sw:
        P = [P[1], P[0], P[2]]
    w, I = z.chiral(*P, *((a, b) if sw else (-a, -b)))
    S = [2 * p for p in P]
    tb = f.table(w, I, f.hyper(j))
    nt = f.netto(tb)
    flip = nt[1, 0, 1, 1] < 0
    s = f.simple(f.gauge_roots(S))
    comps = f.components(s)

    def comp(v):
        for c in comps:
            if np.linalg.matrix_rank(np.r_[s[c], [v]]) == len(c):
                return len(c)

    cw = (comp(T[0]), comp(T[2]))
    X = bool((vis[i][j] == 0).all())
    tot = {}
    for k, v in tb.items():
        if k in K:
            tot[K[k]] = tot.get(K[k], 0) + v
    sig = (cw, X, tuple(sorted(tot.items())), f.group(S))
    s_, fi, un, rk = f.flat(w, I, S, f.hyper(j))
    Y = np.r_[f.hyper(j), zz]
    ext = [r for r in un if np.linalg.matrix_rank(np.r_[T[:2], [r]]) > 2 and np.linalg.matrix_rank(np.r_[T[2:], [r]]) > 1 and (np.abs(T @ r).max() > 0.1 or abs(r @ Y) > 0.01)]
    dok = fi and not ext
    w2, I2, c = z.half_turn(w, I)
    st = None
    if dok:
        rows, sing, base = cl.prepare(w2, I2, c, S, j)
        try:
            r, st = cl.solve(rows, sing, base)
        except RuntimeError as e:
            r, st = "ERR", [str(e)[:80]]
        ok = "ERR" if r == "ERR" else len(r["G"]) if r else 0
        last = st[-1] if st else None
    else:
        ok, last = "noD", None
    C[cw, X, dok, str(ok) if ok in ("ERR", "noD") else ok > 0, last[0] if last else None] += 1
    G[sig, str(ok), str(last)].append((i, x, a, b, j, oo))
    if ok not in ("ERR", "noD") and ok:
        passed.append((i, x, a, b, j, oo, ok, sig, st))
print(round(time.time() - t0))
for k, v in sorted(C.items(), key=str):
    print(v, k)
pickle.dump((dict(G), passed), open(f"/tmp/order6/z33cls{'' if sw else 'w'}_{only}.pkl", "wb"))
for p in passed[:30]:
    print(p)
