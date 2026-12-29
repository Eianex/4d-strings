# ruff: noqa: E501
r"""CORE-7, short crossing with R2455-R2456 (Astra): the asymmetric pair (order 3, order 6) read with one SU(5) in each E8 block  (R10820-R10839).      python core_families_bridge.py

Forces = diagonal of the two blocks (levels 2, 2, 10/3), W = b1 + b2 with one root of each block (the bridge roots between colour and weak force).
Phases = 6 b.v of the two bridge roots modulo 6.  Counted after all projections: weak doublets with 6 Y = +3 and -3 in the generator's sector, by the block that carries the weak charge, and net families.
"""
from collections import Counter, defaultdict

import numpy as np
from core_families import ZERO, Net, embeddings, lab, readings, right
from core_families_states import chirals, irreps, sm_labels

S = Net([lab(0, 2, 0, 0, 0, 0, 0, 0), lab(1, 0, 0, 0, 0, 1, 0, 0), ZERO]).net(right()[0])
ch = chirals(S)
P = np.array([p for _, p, _, _ in ch])
W0 = S.operators(4)
norm = (W0.reshape(-1, 3, 8)**2).sum(2)
W0 = W0[np.abs(norm - [2, 2, 0]).max(1) < 1e-6]
side = lambda x: int(np.abs(x[8:16]).max() > .1)   # noqa: E731
table, n = defaultdict(Counter), Counter()
for A, B in embeddings(S.roots()):
    if len(A) != 2 or len(B) != 2 or side(A[0][0]) == side(A[1][0]) or side(B[0]) == side(B[1]):
        continue
    net = {}
    for _l, c in readings(S, choices=[(A, B)]).items():
        net = c
    for W in W0:
        if any(abs(W @ x[0] - 1) + abs(W @ x[1]) > 1e-6 for x in A) or any(abs(W @ y - 1) > 1e-6 for y in B):
            continue
        ph = tuple(int(round(6 * (W[8 * i:8 * i + 8] @ S.V[i]))) % 6 for i in (0, 1))
        y = sm_labels(P, A, B, W)
        r = irreps(y)
        b = sorted(B, key=side)
        one = [k for k, c in enumerate(ch) if c[0] in (1, 5)]
        d = Counter()
        for k in one:
            if y[k][:3] == (0, 0, 1):
                d[f"6Y={6 * y[k][3] - 3:+d}, weak from block {1 if abs(b[0] @ P[k]) > .5 else 2}"] += 1
        q = [r.get(t, 0) - r.get(u, 0) for t, u in (((0, 1, 1, 1), (1, 0, 1, -1)), ((1, 0, 0, -4), (0, 1, 0, 4)), ((1, 0, 0, 2), (0, 1, 0, -2)), ((0, 0, 1, -3), (0, 0, 1, 3)), ((0, 0, 0, 6), (0, 0, 0, -6)))]
        table[ph][tuple(q), tuple(sorted(d.items()))] += 1
for ph, c in sorted(table.items()):
    print("bridge phases", ph, "readings", sum(c.values()))
    for (q, d), m in c.most_common():
        print("    x", m, "net (Q, u, d, L, e)", q, "| doublets of the generator's sector", dict(d))
