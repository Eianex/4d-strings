# ruff: noqa
import cProfile, pstats, itertools, time
from collections import Counter
from common import *
M, d = load(*THREE[12])
chains, embs = M.embeddings()
e = embs[0, 4]
tgt = T.target(3, 1)
simple = [s for ch in T.commutant_group(M, e) for s in ch]
r = len(simple)
def run():
    worst = []
    for free in itertools.combinations(range(r), 2):
        t0 = time.time()
        J = [simple[i] for i in range(r) if i not in free]
        b2, it2 = T.items(M, e, J)
        t1 = time.time()
        ineq = [tuple(M.ip(b, simple[i]) for b in b2) for i in free]
        sols, n = T.hypercharges(it2, tgt, len(b2), limit=20000, ineq=ineq)
        worst.append((time.time() - t1, t1 - t0, n, free, len(it2)))
    print(sorted(worst)[-5:])
cProfile.run('run()', 'prof.out')
pstats.Stats('prof.out').sort_stats('tottime').print_stats(12)
