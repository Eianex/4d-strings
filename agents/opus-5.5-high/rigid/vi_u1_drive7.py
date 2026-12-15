# ruff: noqa  -- exploratory scratch script (class VI U(1)/SU(5)/SU(6)^2 vacua and class VII, notes 7.8)
import pickle, time
from collections import Counter
from fractions import Fraction as Fr
import vi_u1_lib as ylib
A7 = (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0)
for r in pickle.load(open('vii_7_8_9_10.pkl', 'rb')):
    V = ylib.Vac(A7, r['sup'])
    print('=== VII sup', tuple(int(i) for i in r['sup']), V.ns, flush=True)
    for emb, col, lr in V.embeddings():
        t = time.time()
        basis, states, res = ylib.hyper_search(V, col, lr)
        agg = Counter()
        for A, n, ti, p in res:
            d, y = ylib.describe(V, basis, p)
            yy, yr = ylib.u1_part(V, y)
            line = f'  {emb} n={n} sign={"+-"[ti]} Y=' + str([tuple(str(x) for x in t_) for t_ in d]) + f' U1part={yy - yr} kY={yy / (len(lr) * Fr(1, 2))}'
            if len(lr) == 1:
                cands, allowed, certs, ob = ylib.obstruction(V, col, lr, y)
                line += f' | all: {ob["all"]} | D: {ob["D"]} cert={None not in certs}'
            agg[line] += 1
        for l_, c_ in agg.items():
            print(c_, 'x', l_, flush=True)
        print('  ', emb, 'd', len(basis), 'sols', len(res), round(time.time() - t, 1), flush=True)
