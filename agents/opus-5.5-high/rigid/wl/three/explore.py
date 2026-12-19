# ruff: noqa
import sys, time
from collections import Counter
from common import *
t0=time.time()
for dyn, a in THREE[int(sys.argv[1]):int(sys.argv[2])]:
    M, d = load(dyn, a)
    chains, embs = M.embeddings()
    print('==', dyn, a, 'anom', d['anomalous'], 'fields', len(M.fields), [len(c) for c in chains], f'{time.time()-t0:.0f}s', flush=True)
    for (f, g), e in embs.items():
        basis, its = T.items(M, e)
        col = Counter()
        for rho, x, m in its:
            if rho[:2] != (0, 0):
                col[rho] += m
        n = col.get((1, 0, 1), 0)
        fam = n and dict(col) == {(1, 0, 1): n, (1, 0, 0): -2 * n} or False
        if abs(n) != 3 or not fam: continue
        nc = sum(1 for rho, x, m in its if rho[:2] != (0, 0))
        print(f'  emb {f},{g} dimC {len(basis)} items {len(its)} coloured {nc}',
              Counter(rho for rho,x,m in its if rho[:2]!=(0,0)), 'weak', Counter(rho for rho,x,m in its if rho[:2]==(0,0)), flush=True)
