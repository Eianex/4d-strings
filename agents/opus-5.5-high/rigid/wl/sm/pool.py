# ruff: noqa
"""Rule-check the pool of low-score annealed supports: the first one whose all-order sources are
all excluded by the rules is an all-order F-flat vacuum under the selection rules."""
import sys, time, pickle
from smv import *
mi, which, f, LIM = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], float(sys.argv[4])
t0 = time.time()
V = Vac(mi, which); M = V.M
d = pickle.load(open(f, 'rb'))
C = d['C']
cache = {}
stats = Counter(); hits = []
pool = d['pool']
for k, idx in enumerate(pool):
    if time.time() - t0 > LIM: break
    S = [C[i] for i in idx]
    if kernel(S):
        stats['kernel'] += 1; continue
    sol = Solver(S)
    w = sol(tuple(-x for x in V.L))
    if w is None or not all(x > 0 for x in w):
        stats['w'] += 1; continue
    srcs = []
    Sset = set(S)
    for q in V.cands:
        if q in Sset: continue
        n = sol(tuple(-x for x in q))
        if n is not None and all(x >= 0 and x.denominator == 1 for x in n):
            srcs.append((q, tuple(sorted((S[i], int(x)) for i, x in enumerate(n) if x))))
    rs_ = []
    for q, nn in srcs:
        key = (q, nn)
        if key not in cache:
            cache[key] = V.rules([q] + [s for s, c in nn for _ in range(c)])
        rs_.append(cache[key])
        if cache[key] == 'pass': break
    npass = sum(r == 'pass' for r in rs_)
    stats['npass', min(npass, 1), len(srcs)] += 1
    if npass == 0:
        st = V.stab(S)
        cf = V.conflict_free(S)
        print('ALL BLOCKED: support', k, 'sources', len(srcs), [sum(c for _, c in nn) + 1 for _, nn in srcs], 'stab', st, 'cf', cf, f'{time.time()-t0:.0f}s', flush=True)
        if st == (6, 2, 1, (2, 6)) and cf:
            hits.append(dict(S=S, w=w, srcs=srcs, rules=rs_))
            if len(hits) >= 5: break
print(sorted(stats.items(), key=str), 'checked', k + 1, 'of', len(pool), f'{time.time()-t0:.0f}s')
pickle.dump(hits, open(HERE / f'hits_{mi}_{which}.pkl', 'wb'))
