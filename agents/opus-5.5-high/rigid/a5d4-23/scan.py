# ruff: noqa  (scratch)
"""All-order source scan of every kernel-1 support in a vac2 pickle (seed given)."""
from a5 import *
from k1 import K1
seed = int(sys.argv[1]); DMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 40
t0 = time.time()
cm = load(); M = cm.M
vs, _ = all_vertices(cm)
sups = pickle.load(open(VPKL / f'vac2_A54D4_23_0_s{seed}.pkl', 'rb'))
seen = set(); res = []
for si, sup in enumerate(sups):
    if sup['kernel'] != 1: continue
    key = frozenset(sup['S'])
    if key in seen: continue
    seen.add(key)
    S, n0 = sup['S'], sup['n0']
    k = K1(cm, vs, S, n0)
    g = k.classify([], list(n0), dmax=DMAX, min_vevs=1)   # vev-only: I^t (t >= 1)
    rows = []
    for q in sorted(cm.fset - set(S)):
        n1 = k.tower(q)
        if n1 is None: continue
        rows.append(k.classify([q], n1, dmax=DMAX))
    c = Counter(r[0] for r in rows)
    low = sorted(r[1] for r in rows if r[0] == 'pass')
    res.append((c['pass'], c['alive'], si, len(S), sum(n0), g, low[:6]))
    print(f'support {si}: {len(S)} vevs |n0|={sum(n0)} I:{g} towers {len(rows)} dead {c["dead"]} alive {c["alive"]} pass {c["pass"]} lowest {low[:6]}  {time.time()-t0:.0f}s', flush=True)
print('best (pass, alive, support, #vevs, |n0|, GIO, lowest):')
for r in sorted(res)[:15]: print(' ', r)
print('distinct kernel-1 supports', len(seen))
