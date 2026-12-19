# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Fields that can never be Y-neutral: the exact hypercharge search with S = {i} fails (no LIMIT)."""
import vi, sys, time, pickle, os
from embs import EMBS
name = sys.argv[1]; lim = int(sys.argv[2])
e = vi.Emb(EMBS[name]); out = {}
for i in range(len(e.eff)):
    t0 = time.time()
    s, st, _ = vi.ysearch(e, (i,), lim)
    out[i] = (len(s), st)
    print(i, len(s), st, round(time.time() - t0, 1), flush=True)
pickle.dump(out, open(f'{os.path.dirname(vi.CACHE)}/single_{name}_{lim}.pkl', 'wb'))
