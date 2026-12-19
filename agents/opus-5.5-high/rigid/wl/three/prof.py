# ruff: noqa
import cProfile, pstats, itertools
from collections import Counter
from common import *
M, d = load(*THREE[12])
chains, embs = M.embeddings()
e = embs[0, 4]
basis, its = T.items(M, e)
tgt = T.target(3, 1)
simple = [s for ch in T.commutant_group(M, e) for s in ch]
free = (5, 10, 11)
J = [simple[i] for i in range(len(simple)) if i not in free]
b2, it2 = T.items(M, e, J)
ineq = [tuple(M.ip(b, simple[i]) for b in b2) for i in free]
print(len(it2), len(b2))
cProfile.run('print(T.hypercharges(it2, tgt, len(b2), limit=3000, ineq=ineq)[1])', 'prof.out')
pstats.Stats('prof.out').sort_stats('cumulative').print_stats(14)
