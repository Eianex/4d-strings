# ruff: noqa  -- scratch: per survivor, H-invariant FI cone, conflict-free D-flat supports, exact Y per vacuum
import sys, time, pickle, random
from collections import Counter
import numpy as np
from scipy.optimize import linprog
import dlib
cls = sys.argv[1]; start, stop = int(sys.argv[2]), int(sys.argv[3]); K = int(sys.argv[4]); nsel = int(sys.argv[5]) if len(sys.argv) > 5 else 0
out = pickle.load(open(f'local/scratch/diag/stab2_{cls}.pkl', 'rb'))
surv = [r for r in out if r[5] and r[2] == 'ok' and (not nsel or abs(r[0]['n']) == nsel)]
res = []
for i in range(start, min(stop, len(surv))):
    o, c, st, dim, peel, ok, ne = surv[i]
    t0 = time.time()
    em = dlib.Emb(cls, c)
    eff = em.eff
    A = np.array([[float(x) for x in mu] for _, mu, _ in eff]).T
    b = -np.array([float(x) for x in em.L])
    lp = linprog(np.zeros(len(eff)), A_eq=A, b_eq=b, bounds=[(0, None)] * len(eff), method='highs')
    r = dict(i=i, o=o, c=c, neff=len(eff), cone=lp.status == 0, sups=[], ys=[])
    if lp.status == 0:
        pairs = dlib.conflicts(cls, em)
        r['nconf'] = len(pairs)
        rng = random.Random(i)
        cuts = []
        tcap = time.time() + 900
        for k in range(K):
            if time.time() > tcap:
                r['milp_end'] = 'cap'
                break
            cost = None
            sup = dlib.milp_support(em, pairs, cost=cost, cuts=cuts)
            if sup is None or sup == 'timeout':
                r['milp_end'] = sup or 'infeasible'
                break
            cuts.append(sup)
            w = dlib.exact_weights(em, sup)
            vevs = [next(iter(eff[j][2])) for j in sup]
            ys, comp = dlib.ysearch(cls, em, vevs=vevs, singlets=True, budget=5000)
            r['sups'].append((sup, w is not None))
            r['ys'].append((len(ys), comp, ys))
            if ys:
                print('   Y FOUND', i, sup, [(n, s) for n, s, _ in ys], flush=True)
    res.append(r)
    print(i, o['n'], o['facs'], o['lv'], 'neff', len(eff), 'cone', r['cone'], 'conf', r.get('nconf'), r.get('milp_end'), 'nsups', len(r['sups']), 'sizes', sorted(Counter(len(s) for s, _ in r['sups']).items()),
          'allexact', all(e for _, e in r['sups']), 'withY', sum(1 for n, _, _ in r['ys'] if n), 'complete', all(cp for _, cp, _ in r['ys']), f'{time.time()-t0:.0f}s', flush=True)
pickle.dump(res, open(f'local/scratch/diag/vac_{cls}_n{nsel}_{start}_{stop}.pkl', 'wb'))
