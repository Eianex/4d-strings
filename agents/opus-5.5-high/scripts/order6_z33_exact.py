# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z3 with one line: exactly three families with the SU(5) hypercharge. Argument: A (families in plane 1, untwisted or mixed) or B (plane 2) (task order6; working files in /tmp/order6)."""

import pickle
import sys
import time
from collections import Counter

import numpy as np
import order6_full as f
import order6_z3z3 as z
from origin8_twist import law

vis, tr, three = pickle.load(open("/tmp/order6/z3z3.pkl", "rb"))
hy = [f.hyper(j) for j in range(6)]
neg = {k: -v for k, v in f.FAMILY.items()}
rng = np.random.default_rng(0)
worst = 0
for t in rng.permutation(len(three))[:60]:
    vl, hl, a, b, u, o = three[t]
    P = z.model(vis[vl[0]], tr[hl[0]])
    w, I = z.chiral(*P, a, b)
    worst = max(worst, law(3, w / 6, I[:, 2] * I[:, 6]))
    tb = f.table(w, I, hy[0])
    q = sum(v for (p, qq, l, y), v in tb.items() if (p, qq, l) == (1, 0, 1)) - sum(v for (p, qq, l, y), v in tb.items() if (p, qq, l) == (0, 1, 1))
    assert abs(q) == 3 and q == u + sum(v * z.MUL[s] for s, v in o.items()), (q, u, o)
print("law", worst, flush=True)
out = []
C = Counter()
t0 = time.time()
n = 0
for t, (vl, hl, a, b, u, o) in enumerate(three):
    oo = {k: v for k, v in o.items() if v}
    kind = "U" if not oo else "A" if set(oo) <= {(1, 0), (2, 0)} and u == 0 else "B" if set(oo) <= {(0, 1), (0, 2)} and u == 0 else "mix"
    if (kind == "B") != (sys.argv[1] == "B"):
        continue
    for i in vl:
        c = vis[i]
        js = []
        for j in range(6):
            if not any((c[j] == c[k]).all() for k in js):
                js.append(j)
        for x in hl:
            P = z.model(c, tr[x])
            if kind == "B":
                P = [P[1], P[0], P[2]]
            w, I = z.chiral(*P, *((-a, -b) if kind == "B" else (a, b)))
            n += 1
            for j in js:
                nt = f.netto(f.table(w, I, hy[j]))
                if nt == f.FAMILY or nt == neg:
                    C[kind] += 1
                    out.append((i, x, a, b, j, kind, u, oo))
    if t % 4000 == 0:
        print(t, n, dict(C), round(time.time() - t0), flush=True)
print(n, C)
pickle.dump(out, open("/tmp/order6/z33exact" + ("B" if sys.argv[1] == "B" else "") + ".pkl", "wb"))
