# ruff: noqa
"""Model 14: exact Caratheodory reductions of the g14 supports (kernel 2 and 1) to kernel-0 supports
with positive FI weights; stabiliser; all-order sources with the rules."""
import sys, time, pickle, itertools
from smv import *
t0 = time.time()
out = []
for which in (0, 1):
    V = Vac(14, which); M = V.M
    S0 = V.S0
    w0 = pickle.load(open(THREE_DIR / 'g14.pkl', 'rb'))[which]['w']
    w0 = [Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in w0]
    target = V.stab(S0)
    print('which', which, 'support', len(S0), 'kernel', len(kernel(S0)), 'stab', target, flush=True)
    todo = [(S0, w0)]; seen = set()
    while todo:
        S, w = todo.pop()
        K = kernel(S)
        if not K:
            key = tuple(sorted(S))
            if key in seen: continue
            seen.add(key)
            st = V.stab(S)
            if st != target:
                print('  reduced support', len(S), 'stab', st); continue
            src = sources_all_orders(V, S)
            print('  kernel-0 support', len(S), 'stab', st, 'sources', sorted((sum(n) + 1, r) for _, n, r in src), f'{time.time()-t0:.0f}s', flush=True)
            out.append(dict(which=which, S=S, w=w, src=src))
            continue
        for k in K:
            for sgn in (1, -1):
                kk = [sgn * x for x in k]
                ts = [w[i] / kk[i] for i in range(len(S)) if kk[i] > 0]
                if not ts: continue
                t = min(ts)
                w2 = [w[i] - t * kk[i] for i in range(len(S))]
                S2 = [s for s, x in zip(S, w2) if x != 0]; w2 = [x for x in w2 if x != 0]
                assert all(x > 0 for x in w2)
                todo.append((S2, w2))
pickle.dump(out, open(HERE / 'red14.pkl', 'wb'))
print(f'{time.time()-t0:.0f}s')
