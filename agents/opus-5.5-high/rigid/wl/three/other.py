# ruff: noqa  (scratch)
"""The wl-three pipeline on the models / embeddings not run before (models 0-10, the other
embeddings of 9 and 10, embedding (2,1) of 14). For one model: every three-family embedding,
exact face search (<= K free H roots), minimal flats, 'all' and 'D' stabilisers (FI included),
an outcome class per Y, and for each SM-compatible Y: cubic source pairs among the D-alive
candidates, electric-charge integrality of the whole massless spectrum.
Records are saved after every embedding to other_<model>_K<K>.pkl.
argv: model, K, [emb filter like 2,1;0,3], [node limit]."""
import sys, time, itertools, pickle
from collections import Counter
sys.argv = ['pipeline.py', sys.argv[1], '0'] + sys.argv[2:]
_argv = list(sys.argv)
exec(open(__file__.replace('other.py', 'pipeline.py')).read().split('summary = Counter()')[0])
K = int(_argv[3]) if len(_argv) > 3 else 2
EMB = None
if len(_argv) > 4 and _argv[4] != 'all':
    EMB = {tuple(map(int, s.split(','))) for s in _argv[4].split(';')}
LIMIT = int(_argv[5]) if len(_argv) > 5 else 20000


def charge_type(e, Y):
    """'integer' if 3Q in Z and 3Q + eps (a - b) = 0 mod 3 for every massless weight (one eps = +-1),
    i.e. electric charges are integer for colour singlets and in Z/3 tied to triality."""
    bad = {1: 0, -1: 0}
    for q in M.fields:
        a, b, c = (Fr(M.ip(q, v)) for v in e)
        Q = c / 2 + Fr(M.ip(q, Y))
        for eps in (1, -1):
            x = 3 * Q + eps * (a - b)
            if x.denominator != 1 or x.numerator % 3:
                bad[eps] += 1
    return 'integer' if min(bad.values()) == 0 else f'fractional ({min(bad.values())} weights)'


def outcome(sa, ok, sd):
    if not ok:
        return 'FI uncancellable'
    cf, wf, u1, sizes = sd
    if cf > 6 and sa[0] > 6:
        return f'wall A (colour {cf} roots already in all)'
    if cf > 6:
        return f'wall B (colour {cf} roots after D)'
    if wf > 2:
        return f'weak extended ({wf} roots)'
    if u1 > 1:
        return f'{u1 - 1} extra U(1)'
    if u1 == 0:
        return 'no U(1)_Y ?'
    return 'SM'


records = []
out = HERE / f'other_{mi}_K{K}.pkl'
for (f, g), e in embs.items():
    if EMB is not None and (f, g) not in EMB:
        continue
    basis, its = T.items(M, e)
    col = Counter()
    for rho, x, m in its:
        if rho[:2] != (0, 0): col[rho] += m
    n3 = col.get((1, 0, 1), 0)
    if abs(n3) != 3 or dict(col) != {(1, 0, 1): n3, (1, 0, 0): -2 * n3}: continue
    tgt = T.target(3, 1 if n3 > 0 else -1)
    F = T.Frame(M, e)
    F.index = {q: i for i, q in enumerate(M.fields)}
    S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
    ok0, alive0, h0 = T.d_flat_support(M, S_all, L if anom else None)
    st0 = T.stabiliser(M, e, alive0) if ok0 else None
    print(f'  emb {f},{g}: H-rank {F.ns}; Y-independent: singlets {len(S_all)}, D-flat {ok0}, '
          f'stab {st0} {time.time()-t0:.0f}s', flush=True)
    records.append(dict(emb=(f, g), yfree=(len(S_all), ok0, st0, T.stabiliser(M, e, S_all)), K=K))
    # Y-independent walls: the Y-neutral candidates are a subset of S_all, so every D-flat vev
    # configuration for any Y lies in alive0 (and none exists if S_all cannot cancel the FI term)
    if not ok0 or st0[0] > 6 or st0[1] > 2:
        print(f'    Y-independent wall: {"FI uncancellable" if not ok0 else st0} -> skip faces', flush=True)
        pickle.dump(records, open(out, 'wb'))
        continue
    nsol, capped, doneY = 0, 0, set()
    keys = Counter()
    for k in range(K + 1):
        for free in itertools.combinations(range(F.ns), k):
            coords, it2, ineq = F.items(free)
            try:
                sols, nodes = T.hypercharges(it2, tgt, len(coords), limit=LIMIT, ineq=ineq)
            except RuntimeError:
                capped += 1
                records.append(dict(emb=(f, g), free=free, capped=True))
                continue
            for Sp in T.maximal(sols):
                nsol += 1
                for p in flats(F, coords, Sp.point(), Sp.directions(), S_all):
                    Y = F.y(coords, p)
                    if Y in doneY:
                        continue
                    doneY.add(Y)
                    C = [q for q in S_all if M.ip(q, Y) == 0]
                    sa = T.stabiliser(M, e, C)
                    ok, alive, h = T.d_flat_support(M, C, L if anom else None)
                    sd = T.stabiliser(M, e, alive) if ok else None
                    oc = outcome(sa, ok, sd)
                    rec = dict(emb=(f, g), free=free, Y=Y, kY=2 * M.ip(Y, Y), cand=len(C), all=sa,
                               D=sd, ok=ok, outcome=oc, alive=len(alive))
                    if oc == 'SM':
                        A = set(alive)
                        nbad = 0
                        for i, ci in enumerate(alive):
                            for cj in alive[i:]:
                                q = tuple(-(x + y) for x, y in zip(ci, cj))
                                if q in fset and rules([q, ci, cj]) == 'pass':
                                    nbad += 1
                        rec.update(nbad=nbad, charges=charge_type(e, Y))
                        print(f'    SM: free {free} k_Y {rec["kY"]} cand {len(C)} alive {len(alive)} '
                              f'D {sd} cubic-pairs {nbad} charges {rec["charges"]} {time.time()-t0:.0f}s',
                              flush=True)
                    keys[oc, rec['kY']] += 1
                    records.append(rec)
        print(f'    k<={k}: subspaces {nsol}, Y points {len(doneY)}, capped {capped} {time.time()-t0:.0f}s',
              flush=True)
        pickle.dump(records, open(out, 'wb'))
    for key, c in sorted(keys.items(), key=lambda kv: -kv[1]):
        print('    outcome', key[0], 'k_Y', key[1], 'x', c, flush=True)
    pickle.dump(records, open(out, 'wb'))
print('done', f'{time.time()-t0:.0f}s')
