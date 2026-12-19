# ruff: noqa  (scratch)
"""Push one of the 68 undecided circuits to higher degree: first rule-passing member."""
from a5 import *
from k1 import K1
DM = int(sys.argv[1])
c0 = (6, 11, 13, 21, 29, 30, 33)
cm = load(); vs, _ = all_vertices(cm); c = cm.singlets(E23, Y23)
S = [c[i] for i in c0]; n0 = [1] * 7
k = K1(cm, vs, S, n0)
t0 = time.time()
print('I:', k.classify([], list(n0), dmax=DM, min_vevs=1), f'{time.time()-t0:.0f}s', flush=True)
for q in sorted(cm.fset - set(S)):
    n1 = k.tower(q)
    if n1 is None: continue
    print(k.classify([q], n1, dmax=DM), f'{time.time()-t0:.0f}s', flush=True)
