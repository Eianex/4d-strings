# ruff: noqa  -- scratch: joint MILP with NO conflict constraint (any H-invariant vevs), all survivors
import sys, time, pickle
import dlib
cls = sys.argv[1]; start, stop = int(sys.argv[2]), int(sys.argv[3])
out = pickle.load(open(f'local/scratch/diag/stab2_{cls}.pkl', 'rb'))
nsel = int(sys.argv[4]) if len(sys.argv) > 4 else 0
surv = [r for r in out if r[5] and r[2] == 'ok' and (not nsel or abs(r[0]['n']) == nsel)]
res = []
for i in range(start, min(stop, len(surv))):
    o, c, st, dim, peel, ok, ne = surv[i]
    t0 = time.time()
    em = dlib.Emb(cls, c)
    status, found, tried = dlib.ymilp(cls, em, [], maxiter=10, tcap=150, log=lambda s: None)
    res.append(dict(i=i, o=o, c=c, status=status, found=found, tried=tried, neff=len(em.eff)))
    print(i, o['n'], o['facs'], o['lv'], 'neff', len(em.eff), 'status', status, 'tried', len(tried),
          'complete', all(t[2] for t in tried), f'{time.time()-t0:.0f}s', flush=True)
    if found:
        print('   FOUND', found[0][0], [(n, s) for n, s, _ in found[0][1]], flush=True)
        from fractions import Fraction as F
        for n_, s_, y in found[0][1][:3]:
            W = [{q: c * F(2 * k + 1, 3 * k + 7) for q, c in v.items()} for k, (_, _, v) in
                 enumerate(v_ for v_ in em.eff if dlib.ip(next(iter(v_[2])), y) == 0)]
            dim, peel = dlib.stab_char(cls, em, W)
            print('   Y |Y|^2', dlib.ip(y, y), 'levels', o['lv'], 'C(Y)', len(W), 'generic stabiliser', dim, peel,
                  'SM-only', dlib.sm_only(peel), flush=True)
    pickle.dump(res, open(f'local/scratch/diag/yall_{cls}_n{nsel}_{start}_{stop}.pkl', 'wb'))
