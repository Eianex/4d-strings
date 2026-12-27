# ruff: noqa: B007, B023, B905, C408, E402, E501, E731, E741, F403, F405, F841, PTH, SIM115
"""Z3 x Z3, step 2: one representative of each spectrum (task order6; working files in /tmp/order6)."""

import pickle
import time
from collections import Counter, defaultdict

import numpy as np
import order6_full as f
from order6_z33_top import T, spec, z

keep = pickle.load(open("/tmp/order6/z33top.pkl", "rb"))
G = defaultdict(list)
t0 = time.time()
for n, (i, x, a, b, e) in enumerate(keep):
    P, (w, I) = spec(i, x, a, b, e)
    d = np.rint(w @ T.T / 6).astype(int)
    q = (d == [1, 0, 1]).all(1).astype(int) - (d == [0, 1, 1]).all(1)
    sg = np.sign((q * I[:, 6]).sum())
    w = w * sg
    d = d * sg
    m = I[:, 6]
    t = (w * m[:, None]).sum(0) / 6
    M = (w * m[:, None]).T @ w / 36
    ev = np.round(np.linalg.eigvalsh(M), 4).tolist()
    p1 = np.isin(I[:, 0], (1, 2))
    c = np.array([z.XS and 0])
    pt = np.rint(w @ t * 4).astype(int)
    mt = np.rint(np.einsum("ij,jk,ik->i", w, M, w) * 10).astype(int)
    key = hash((tuple(ev), tuple(sorted(Counter(zip(map(tuple, d.tolist()), p1.tolist(), pt.tolist(), mt.tolist(), m.tolist())).items())), len(f.gauge_roots([2 * p for p in P]))))
    G[key].append((i, x, a, b, e))
    if n % 4000 == 0:
        print(n, len(G), round(time.time() - t0), flush=True)
print(len(keep), len(G), Counter(len(v) for v in G.values()).most_common(8), time.time() - t0)
pickle.dump(dict(G), open("/tmp/order6/z33sig.pkl", "wb"))
