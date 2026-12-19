# ruff: noqa  (scratch)
"""Exact hypercharge faces (|free| <= K) for every regular three-family embedding of one census
model, the minimal flats (most Y = 0 singlets) of each solution subspace, and the vacuum bound:
stabiliser of all candidates and of the D-flat ones (no FI term). argv: tag K [node limit]."""
import sys, time, itertools, pickle
from collections import Counter
from cv import *
t0 = time.time()
tag, K = sys.argv[1], int(sys.argv[2])
LIMIT = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
X = Census(*MODELS[tag]); M = X.M
print('==', tag, 'fields', len(M.fields), 'anom', X.anom, 'embs', len(X.embs), flush=True)


def flats(F, coords, p0, dirs, S):
    k = len(dirs)
    forms = []
    for c in S:
        kc = F.kappa[F.index[c]]
        x = [kc[j] for j in coords]
        forms.append((sum(pj * xj for pj, xj in zip(p0, x)),
                      tuple(sum(dk[j] * x[j] for j in range(len(x))) for dk in dirs)))
    out, seen = [], set()

    def rec(eqs):
        sol = T.solve_affine(eqs, k)
        if sol is None:
            return
        t0_, nb = sol
        key = (tuple(t0_), tuple(map(tuple, T._rref(nb, k)[0])) if nb else ())
        if key in seen:
            return
        seen.add(key)
        ext = False
        for c0, cw in forms:
            if any(sum(a_ * b_[i] for i, a_ in enumerate(cw)) for b_ in nb):
                ext = True
                rec(eqs + [(cw, -c0)])
        if not ext:
            out.append([p0[j] + sum(t0_[i] * dirs[i][j] for i in range(k)) for j in range(len(p0))])

    rec([])
    return out


records = []
EMBS = [int(x) for x in sys.argv[4].split(',')] if len(sys.argv) > 4 else range(len(X.embs))
for ei, e in enumerate(X.embs):
    if ei not in EMBS: continue
    print('  class (colour factor, weak factor)', X.emb_class[ei], flush=True)
    basis, its = T.items(M, e)
    col = Counter()
    for rho, x, m in its:
        if rho[:2] != (0, 0): col[rho] += m
    n3 = col.get((1, 0, 1), 0)
    assert abs(n3) == 3 and dict(col) == {(1, 0, 1): n3, (1, 0, 0): -2 * n3}, col
    tgt = T.target(3, 1 if n3 > 0 else -1)
    F = T.Frame(M, e)
    F.index = {q: i for i, q in enumerate(M.fields)}
    S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
    ok0, alive0, _ = T.d_flat_support(M, S_all, None)
    st0 = T.stabiliser(M, e, alive0) if ok0 else None
    print(f'  emb {ei}: H-rank {F.ns}; singlets {len(S_all)}, Y-independent D-flat stab {st0}', flush=True)
    nsol, capped, doneY = 0, 0, set()
    for k in range(K + 1):
        for free in itertools.combinations(range(F.ns), k):
            coords, it2, ineq = F.items(free)
            try:
                sols, nodes = T.hypercharges(it2, tgt, len(coords), limit=LIMIT, ineq=ineq)
            except RuntimeError:
                capped += 1
                continue
            for Sp in T.maximal(sols):
                nsol += 1
                for p in flats(F, coords, Sp.point(), Sp.directions(), S_all):
                    Y = F.y(coords, p)
                    if Y in doneY:
                        continue
                    doneY.add(Y)
                    Cn = [q for q in S_all if M.ip(q, Y) == 0]
                    sa = T.stabiliser(M, e, Cn)
                    ok, alive, h = T.d_flat_support(M, Cn, None)
                    sd = T.stabiliser(M, e, alive) if ok else None
                    sm = sd is not None and sd[0] == 6 and sd[1] == 2 and sd[2] == 1
                    rec = dict(emb=ei, free=free, Y=Y, kY=2 * M.ip(Y, Y), cand=len(Cn), all=sa, D=sd,
                               alive=alive, sm=sm, dim=Sp.dim)
                    records.append(rec)
                    if sm:
                        print(f'    SM-compatible: free {free} k_Y {rec["kY"]} cand {len(Cn)} alive {len(alive)} D {sd}', flush=True)
        print(f'    k<={k}: subspaces {nsol}, Y points {len(doneY)}, capped {capped} {time.time()-t0:.0f}s', flush=True)
    pickle.dump(records, open(str(HERE / f'hyp_{tag}_K{K}') + (('_e' + sys.argv[4].replace(',', '')) if len(sys.argv) > 4 else '') + '.pkl', 'wb'))
ks = Counter((r['emb'], r['kY'], r['sm'], r['D'][:3] if r['D'] else None) for r in records)
for k_, v in sorted(ks.items(), key=str):
    print('  ', k_, v)
print('done', f'{time.time()-t0:.0f}s')
