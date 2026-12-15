# ruff: noqa  -- exploratory scratch (notes/rigid-diag-colour.md); PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/diag
"""Step 3: exact first-moment hypercharge test (vev independent) on every cone-passing
non-regular colour embedding, deduplicated to subgroups (3 <-> 3bar)."""
import sys, time, pickle
from collections import Counter
import dlib

def canon(e):
    return tuple(tuple(sorted(rep)) for rep in e)

def bar(e):
    sw = {(1, 0): (0, 1), (0, 1): (1, 0), (0, 0): (0, 0), (2, 0): (0, 2), (0, 2): (2, 0)}
    return canon(tuple(tuple((sw[c], k) for c, k in rep) for rep in e))

for cls in sys.argv[1:]:
    t0 = time.time()
    d = pickle.load(open(f'local/scratch/diag/scan_{cls}.pkl', 'rb'))
    dlib.data(cls)
    seen, res = set(), []
    for o in d['out']:
        if not o['cone']:
            continue
        c = min(canon(o['emb']), bar(o['emb']))
        if c in seen:
            continue
        seen.add(c)
        em = dlib.Emb(cls, c)
        if not em.exact:
            res.append((o, c, 'inexact', None))
            continue
        R, basis, st = dlib.first_moments(cls, em)
        res.append((o, c, st, (len(basis), None if R is None else len(R))))
    print(cls, 'subgroups', len(res), Counter(r[2] if not r[2].startswith('count') else 'count' for r in res), f'{time.time()-t0:.0f}s', flush=True)
    st = Counter((abs(r[0]['n']), r[0]['copies'], r[0]['facs'], r[2][:5]) for r in res)
    for k, v in sorted(st.items()):
        print('  ', k, v)
    pickle.dump(res, open(f'local/scratch/diag/ymom_{cls}.pkl', 'wb'))
