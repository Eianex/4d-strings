# ruff: noqa
"""Exact check of an annealed support: kernel 0, exact positive FI weights, conflict-free,
stabiliser, all-order sources with the rules. Writes sup_<name>.pkl with S."""
import sys, time, pickle
from smv import *
mi, which, f = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
t0 = time.time()
V = Vac(mi, which); M = V.M
d = pickle.load(open(f, 'rb'))
S = [d['C'][i] for i in d['best'][1]]
assert not kernel(S)
sol = Solver(S)
w = sol(tuple(-x for x in V.L))
print('exact FI weights', w is not None and all(x > 0 for x in w), [str(x) for x in w] if w else None)
print('stab', V.stab(S), 'conflict-free', V.conflict_free(S), 'Y-neutral', all(M.ip(V.Y, c) == 0 for c in S))
src = sources_all_orders(V, S)
for q, n, r in src:
    print('  source degree', sum(n) + 1, r, 'twist', V.twist[q], n, flush=True)
print('singlet indices', [V.singlets.index(c) for c in S])
pickle.dump(dict(S=S, w=w, src=src), open(HERE / ('sup_' + Path(f).stem + '.pkl'), 'wb'))
print(f'{time.time()-t0:.0f}s')
