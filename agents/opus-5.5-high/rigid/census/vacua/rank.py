# ruff: noqa  (scratch)
"""Cheap filters on the 107 three-family models without an anomalous U(1): per Weyl class of
regular three-family embedding, (a) the Y-independent D-flat bound (stabiliser of the D-alive
SM singlets: is colour SU(3), weak SU(2)?), (b) the exact hypercharge face search on the K = 0
face (no H root free) and, if time allows, K = 1, with the vacuum bound of each Y found, and
(c) the census wall flags. argv: K budget-seconds-per-model."""
import sys, time, itertools, pickle
from collections import Counter
from cv import *
K, BUD = int(sys.argv[1]), float(sys.argv[2])
t00 = time.time()
three = pickle.load(open(PKL / 'three_family.pkl', 'rb'))
walls = pickle.load(open(PKL / 'walls.pkl', 'rb'))
todo = [x for x in three if not x[5]]
done_tags = {('A7^2D5^2', 25), ('A5^4D4', 24), ('A6^4', 2), ('A11D7E6', 28)}
# both wall flags off first, then SU(5) relative with breakers, then the rest
def prio(x):
    w = walls[(x[0], x[1], x[3])]
    return (-(w['gg_break'] > 0 and w['ps_pair'] > 0), -(w['gg_break'] > 0), -(w['ps_pair'] > 0), x[0], x[1])
todo.sort(key=prio)
out = []
for x in todo:
    name, pi, label, a = x[0], x[1], x[2], x[3]
    if (name, pi) in done_tags and False:
        continue
    t0 = time.time()
    try:
        X = Census(name, pi, a)
    except Exception as ex:
        print('load failed', name, pi, ex, flush=True); continue
    M = X.M
    w = walls[(name, pi, a)]
    res = []
    for ei, e in enumerate(X.embs):
        basis, its = T.items(M, e)
        col = Counter()
        for rho, xx, m in its:
            if rho[:2] != (0, 0): col[rho] += m
        n3 = col.get((1, 0, 1), 0)
        if not (abs(n3) == 3 and dict(col) == {(1, 0, 1): n3, (1, 0, 0): -2 * n3}):
            continue
        tgt = T.target(3, 1 if n3 > 0 else -1)
        S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
        ok0, alive0, _ = T.d_flat_support(M, S_all, None)
        st0 = T.stabiliser(M, e, alive0) if ok0 else None
        F = T.Frame(M, e)
        ys, capped = [], 0
        for k in range(K + 1):
            if time.time() - t0 > BUD: break
            for free in itertools.combinations(range(F.ns), k):
                if time.time() - t0 > BUD: capped += 1; continue
                coords, it2, ineq = F.items(free)
                try:
                    sols, nodes = T.hypercharges(it2, tgt, len(coords), limit=5000, ineq=ineq)
                except RuntimeError:
                    capped += 1; continue
                for Sp in T.maximal(sols):
                    Y = F.y(coords, Sp.point())
                    Cn = [q for q in S_all if M.ip(q, Y) == 0]
                    ok, alive, _ = T.d_flat_support(M, Cn, None)
                    sd = T.stabiliser(M, e, alive) if ok else None
                    ys.append((free, 2 * M.ip(Y, Y), sd[:3] if sd else None))
        res.append(dict(cls=X.emb_class[ei], st0=st0[:3] if st0 else None, ys=ys, capped=capped))
    rec = dict(name=name, pi=pi, label=label, a=a, walls=(w['gg_break'] > 0, w['ps_pair'] > 0), res=res)
    out.append(rec)
    sm = [(r['cls'], y) for r in res for y in r['ys'] if y[2] and y[2][0] == 6 and y[2][1] == 2 and y[2][2] == 1]
    print(f"{name} #{pi} {label}: walls(SU5 breakers, SU4 pair) {rec['walls']}; classes {len(res)}; "
          f"Y-indep {[r['st0'] for r in res]}; Y found {sum(len(r['ys']) for r in res)}; SM-compatible {sm}; capped {sum(r['capped'] for r in res)} "
          f"{time.time()-t0:.0f}s (total {time.time()-t00:.0f}s)", flush=True)
    pickle.dump(out, open(str(HERE / f'rank_K{K}') + '.pkl', 'wb'))
print('done')
