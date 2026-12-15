# ruff: noqa
"""Exact hypercharge search face by face of the dominant Weyl chamber of H: y_sigma = 0 on the
H simple roots outside `free` (|free| <= K), y_sigma >= 0 on free. argv: model, K, node limit, [emb]."""
import sys, time, itertools, pickle
from collections import Counter
from common import *
t0 = time.time()
mi, K = int(sys.argv[1]), int(sys.argv[2])
LIMIT = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
only = sys.argv[4] if len(sys.argv) > 4 else None
dyn, a = THREE[mi]
M, d = load(dyn, a)
chains, embs = M.embeddings()
print('==', mi, dyn, a, 'anom', d['anomalous'], [len(c) for c in chains], flush=True)
out = {}
for (f, g), e in embs.items():
    if only and f'{f},{g}' != only: continue
    basis, its = T.items(M, e)
    col = Counter()
    for rho, x, m in its:
        if rho[:2] != (0, 0): col[rho] += m
    n = col.get((1, 0, 1), 0)
    if abs(n) != 3 or dict(col) != {(1, 0, 1): n, (1, 0, 0): -2 * n}: continue
    tgt = T.target(3, 1 if n > 0 else -1)
    F = T.Frame(M, e)
    r = F.ns
    tot = Counter(); nsol = 0; capped = []
    for k in range(K + 1):
        for free in itertools.combinations(range(r), k):
            coords, it2, ineq = F.items(free)
            try:
                sols, nodes = T.hypercharges(it2, tgt, len(coords), limit=LIMIT, ineq=ineq)
            except RuntimeError:
                capped.append(free)
                print('   capped', free, flush=True)
                continue
            tot[k] += nodes
            for S in T.maximal(sols):
                out[(f, g), free, len(out)] = (coords, S.point(), S.directions())
                nsol += 1
        print(f'  emb {f},{g} H-rank {r} k<={k}: solutions {nsol} capped {len(capped)} nodes {dict(tot)} {time.time()-t0:.0f}s', flush=True)
pickle.dump(out, open(HERE / f'faces_{mi}_K{K}.pkl', 'wb'))
