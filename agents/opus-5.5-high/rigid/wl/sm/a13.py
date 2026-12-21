# ruff: noqa
from smv import *
import time; t0=time.time()
V = Vac(13)
S = V.S0
print('kernel', len(kernel(S)), 'stab', V.stab(S), 'cands', len(V.cands))
src = sources_all_orders(V, S)
for q, n, r in src:
    print(sum(n)+1, r, 'twist', V.twist[q], 'sm', V.sm(q), 'in cands', q in V.cands, n)
print(time.time()-t0)
