# ruff: noqa
"""Stage 0: coloured multiplets only."""
import sys, time
from collections import Counter
from common import *
t0 = time.time()
LIMIT = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
for mi in map(int, sys.argv[1].split(',')):
    dyn, a = THREE[mi]
    M, d = load(dyn, a)
    chains, embs = M.embeddings()
    print('==', mi, dyn, a, 'anom', d['anomalous'], [len(c) for c in chains], flush=True)
    for (f, g), e in embs.items():
        basis, its = T.items(M, e)
        col = Counter()
        for rho, x, m in its:
            if rho[:2] != (0, 0): col[rho] += m
        n = col.get((1, 0, 1), 0)
        if abs(n) != 3 or dict(col) != {(1, 0, 1): n, (1, 0, 0): -2 * n}: continue
        tgt = T.target(3, 1 if n > 0 else -1)
        ns = [it for it in its if it[0][:2] != (0, 0)]
        print('   ', sorted((r, m) for r, x, m in ns))
        tg1 = {k: v for k, v in tgt.items() if k[0][:2] != (0, 0)}
        try:
            sols, nodes = T.hypercharges(ns, tg1, len(basis), linear=True, limit=LIMIT, ineq=T.dominance(M, e, basis), log=2000)
            mx = T.maximal(sols)
            print(f'  emb {f},{g}: items {len(ns)} nodes {nodes} sols {len(sols)} maximal {len(mx)} dims {Counter(s.dim for s in mx)} {time.time()-t0:.0f}s', flush=True)
        except RuntimeError as ex:
            print(f'  emb {f},{g}: {ex} {time.time()-t0:.0f}s', flush=True)
