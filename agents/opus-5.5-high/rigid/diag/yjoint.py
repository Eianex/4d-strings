# ruff: noqa  -- scratch: joint MILP (support + Y in the first-moment space) per survivor
import sys, time, pickle
import dlib
cls = sys.argv[1]; nsel = int(sys.argv[2]); start, stop = int(sys.argv[3]), int(sys.argv[4])
out = pickle.load(open(f'local/scratch/diag/stab2_{cls}.pkl', 'rb'))
surv = [r for r in out if r[5] and r[2] == 'ok' and (not nsel or abs(r[0]['n']) == nsel)]
res = []
for i in range(start, min(stop, len(surv))):
    o, c, st, dim, peel, ok, ne = surv[i]
    t0 = time.time()
    em = dlib.Emb(cls, c)
    pairs = dlib.conflicts(cls, em)
    status, found, tried = dlib.ymilp(cls, em, pairs, log=lambda s: None)
    res.append(dict(i=i, o=o, c=c, status=status, found=found, tried=tried))
    print(i, o['n'], o['facs'], o['lv'], 'neff', len(em.eff), 'status', status, 'tried', len(tried),
          'complete', all(t[2] for t in tried), f'{time.time()-t0:.0f}s', flush=True)
    if found:
        print('   FOUND', found[0][0], [(n, s) for n, s, _ in found[0][1]], flush=True)
    pickle.dump(res, open(f'local/scratch/diag/yjoint_{cls}_n{nsel}_{start}_{stop}.pkl', 'wb'))
