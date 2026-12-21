# ruff: noqa
"""Y-independent bound: S = all SU(3) x SU(2) singlet weights; alive(S) = those some D-flat
combination (with the FI term if anomalous) switches on; stabiliser of alive(S) and of S."""
import sys, time
from collections import Counter
from common import *
t0 = time.time()
for mi in range(len(THREE)) if len(sys.argv) < 2 else map(int, sys.argv[1].split(',')):
    dyn, a = THREE[mi]
    M, d = load(dyn, a)
    chains, embs = M.embeddings()
    L = tuple(sum(q[i] for q in M.fields) for i in range(22))
    anom = any(L)
    print('==', mi, dyn, 'anom', anom, [len(c) for c in chains], flush=True)
    for (f, g), e in embs.items():
        basis, its = T.items(M, e)
        col = Counter()
        for rho, x, m in its:
            if rho[:2] != (0, 0): col[rho] += m
        n = col.get((1, 0, 1), 0)
        if abs(n) != 3 or dict(col) != {(1, 0, 1): n, (1, 0, 0): -2 * n}: continue
        S = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
        ok, alive, h = T.d_flat_support(M, S, L if anom else None)
        print(f'  emb {f},{g}: singlet weights {len(S)} D-flat {ok} alive {len(alive)}',
              'stab(S)', T.stabiliser(M, e, S), 'stab(alive)', T.stabiliser(M, e, alive) if ok else None,
              f'{time.time()-t0:.0f}s', flush=True)
