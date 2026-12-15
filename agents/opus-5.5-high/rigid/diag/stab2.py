# ruff: noqa  -- scratch: H-graded generic stabiliser of the H-invariant subspace
import sys, time, pickle
from collections import Counter
import dlib
cls = sys.argv[1]
res = pickle.load(open(f'local/scratch/diag/ymom_{cls}.pkl', 'rb'))
out = []
t0 = time.time()
for i, (o, c, st, dims) in enumerate(res):
    em = dlib.Emb(cls, c)
    if not em.exact:
        continue
    dim, peel = dlib.stab_char(cls, em, dlib.generic_vecs(em))
    ok = dlib.sm_only(peel)
    out.append((o, c, st, dim, peel, ok, len(em.eff)))
    print(i, abs(o['n']), o['copies'], o['facs'], o['lv'], st[:5], 'dim', dim, 'peel', peel, 'SMonly', ok, f'{time.time()-t0:.0f}s', flush=True)
pickle.dump(out, open(f'local/scratch/diag/stab2_{cls}.pkl', 'wb'))
print('done', Counter((r[5], r[2][:5]) for r in out))
