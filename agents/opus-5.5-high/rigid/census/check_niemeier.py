# ruff: noqa
"""Certify the 23 glue-code constructions (even, unimodular, |norm 2| = |R|) and |O(L)| by PARI."""
import time, cypari2
from strings4d.niemeier_glue import NAMES, gram, root_count, G_ORDER, GLUE, weyl_order
pari = cypari2.Pari(); pari.allocatemem(3*10**9)
import sys
for name in (sys.argv[1:] or NAMES):
    t=time.time()
    g = gram(name)
    ok = all(x.is_integer for x in g) and g.det() == 1 and all(g[i,i] % 2 == 0 for i in range(24))
    G0 = pari.matrix(24, 24, [int(x) for x in g]); T = pari.qflllgram(G0); G = T.mattranspose()*G0*T; print(max(int(G[i,i]) for i in range(24)), end=" ", flush=True)
    n2 = int(pari.qfminim(G, 2, 0, 2)[0])
    aut = pari.qfauto(G)
    W = 1
    for k, n in GLUE[name][0]: W *= weyl_order(k, n)
    print(name, ok, n2, root_count(name), int(aut[0]) == W*G_ORDER[name], f'{time.time()-t:.1f}s', flush=True)
