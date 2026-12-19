# ruff: noqa  (scratch)
"""For every SM-compatible hypercharge of rank_K0.pkl: recompute Y on its face, the full D-flat
stabiliser (hidden factors), and the number of fractionally charged multiplets."""
import pickle, itertools
from collections import Counter
from cv import *
import strings4d.rigid_census_vacua as V
out = pickle.load(open(str(HERE / 'rank_K0') + '.pkl', 'rb'))
res = []
for rec in out:
    hits = [(r['cls'], y) for r in rec['res'] for y in r['ys'] if y[2] and y[2][:3] == (6, 2, 1)]
    if not hits:
        continue
    X = Census(rec['name'], rec['pi'], rec['a']); M = X.M
    for ei, e in enumerate(X.embs):
        if X.emb_class[ei] not in [h[0] for h in hits]:
            continue
        basis, its = T.items(M, e)
        col = Counter()
        for rho, xx, m in its:
            if rho[:2] != (0, 0): col[rho] += m
        n3 = col.get((1, 0, 1), 0)
        tgt = T.target(3, 1 if n3 > 0 else -1)
        F = T.Frame(M, e)
        coords, it2, ineq = F.items(())
        sols, _ = T.hypercharges(it2, tgt, len(coords), limit=5000, ineq=ineq)
        S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
        for Sp in T.maximal(sols):
            Y = F.y(coords, Sp.point())
            Cn = [q for q in S_all if M.ip(q, Y) == 0]
            ok, alive, _ = T.d_flat_support(M, Cn, None)
            sd = T.stabiliser(M, e, alive) if ok else None
            if not sd or sd[:3] != (6, 2, 1):
                continue
            mult = V.multiplets(M, e, Y)
            frac = sum(m for (nm, y), m in mult.items() if V.fractional(nm, y))
            ok3 = V.net_families(M, e, Y) == tgt
            line = (rec['name'], rec['pi'], rec['label'], rec['a'], X.emb_class[ei], 2 * M.ip(Y, Y), sd, len(alive), frac, ok3, Sp.dim)
            res.append(line + (Y,))
            print(*line, flush=True)
pickle.dump(res, open(str(HERE / 'top_K0') + '.pkl', 'wb'))
print('done')
