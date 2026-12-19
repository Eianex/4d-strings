# ruff: noqa  -- exploratory scratch script (class VI U(1)/SU(5)/SU(6)^2 vacua and class VII, notes 7.8)
import pickle, sys, time
from collections import Counter
import vi_u1_lib as ylib
from fractions import Fraction as Fr
import test_rigid_block_rules as br
A6 = br.A_CLASS_VI
vacs = {}
for s in (8, 9, 10):
    for r in pickle.load(open(f'seed{s}.pkl', 'rb')):
        vacs.setdefault(r['sup'], (s, r))
print('distinct', len(vacs))
only = sys.argv[1] if len(sys.argv) > 1 else None
summary = []
for sup, (s, r) in sorted(vacs.items(), key=lambda kv: ({(2, 30): 0, (2, 20, 30): 1, (2, 30, 30): 2}.get((tuple(kv[1][1]['comps']) if kv[1][1]['rank'] != 6 else ()), 9) - (kv[1][1]['rank'] == 8) * 1, kv[1][1]['comps'], kv[1][1]['rank'])):
    V = ylib.Vac(A6, sup)
    kind = (tuple(V.ns), V.rank - sum(n - 1 for n in V.ns))
    if only and V.ns[-1] == 6 and len(V.ns) - V.ns.count(2) == 1 and kind[1] == 0:
        continue  # SU(6) x SU(2)^k, no U(1): analysed in 7.7
    print('=== seed', s, 'sup', sup, 'SU(n)s', V.ns, 'U(1)s', kind[1], flush=True)
    for emb, col, lr in V.embeddings():
        t = time.time()
        basis, states, res = ylib.hyper_search(V, col, lr)
        agg = Counter()
        for A, n, ti, p in res:
            d, y = ylib.describe(V, basis, p)
            dd = [t_ if not isinstance(t_[0], str) else t_ for t_ in d]
            line = f'  {emb} n={n} sign={"+-"[ti]} free={len(A.free_dirs())} Y=' + str([tuple(str(x) for x in t_) for t_ in dd])
            yy, yr = ylib.u1_part(V, y)
            line += f' |Y|2={yy} U1part={yy - yr} kY={yy / (len(lr) * Fr(1, 2))}'
            if len(lr) == 1:
                cands, allowed, certs, ob = ylib.obstruction(V, col, lr, y)
                line += f' | all: {ob["all"]} | D: {ob["D"]} cert={None not in certs}'
            agg[line] += 1
        for l_, c_ in agg.items():
            print(c_, 'x', l_, flush=True)
        print('  ', emb, 'd', len(basis), 'sols', len(res), round(time.time() - t, 1), flush=True)
