# ruff: noqa
"""Vacuum bound for every hypercharge subspace in faces_<model>_K<K>.pkl: within each solution
subspace A (every point gives exactly 3 families), take the minimal flats of the arrangement
{<Y, c> = 0 : c an SM-singlet weight} (most candidates), and report the stabiliser of all
candidates ('all') and of the D-flat ones ('D', FI term included if anomalous)."""
import sys, pickle, time
from collections import Counter
from fractions import Fraction as Fr
from common import *
t0 = time.time()
mi, K = int(sys.argv[1]), int(sys.argv[2])
dyn, a = THREE[mi]
M, d = load(dyn, a)
chains, embs = M.embeddings()
L = tuple(sum(q[i] for q in M.fields) for i in range(22))
anom = any(L)
sols = pickle.load(open(HERE / f'faces_{mi}_K{K}.pkl', 'rb'))
print('==', mi, dyn, 'anom', anom, 'solutions', len(sols), flush=True)


def flats(M, F, coords, p0, dirs, S):
    """Minimal flats: [(point, directions)] of {p0 + span dirs} cut by <Y, c> = 0, c in S."""
    import strings4d.rigid_wl_three as T
    k = len(dirs)
    # y_c(t) = c0 + cw . t
    forms = []
    for c in S:
        kc = F.kappa[F.index[c]]
        x = [kc[j] for j in coords]
        c0 = sum(pj * xj for pj, xj in zip(p0, x))
        cw = tuple(sum(dk[j] * x[j] for j in range(len(x))) for dk in dirs)
        forms.append((c0, cw))
    out, seen = [], set()

    def rec(eqs):
        sol = T.solve_affine(eqs, k)
        if sol is None:
            return
        t0_, nb = sol
        key = (tuple(t0_), tuple(T._rref(nb, k)[0]) if nb else ())
        # canonical: reduce t0 modulo nb
        if key in seen:
            return
        seen.add(key)
        ext = False
        for c0, cw in forms:
            val = c0 + sum(a_ * b_ for a_, b_ in zip(cw, t0_))
            wn = [sum(a_ * b_[i] for i, a_ in enumerate(cw)) for b_ in nb]
            if any(wn):
                ext = True
                rec(eqs + [(cw, -c0)])
        if not ext:
            p = [p0[j] + sum(t0_[i] * dirs[i][j] for i in range(k)) for j in range(len(p0))]
            out.append(p)

    rec([])
    return out


res = Counter()
frames = {}
for ((f, g), free, idx), (coords, p0, dirs) in sols.items():
    e = embs[f, g]
    if (f, g) not in frames:
        F = T.Frame(M, e)
        F.index = {q: i for i, q in enumerate(M.fields)}
        frames[f, g] = F
    F = frames[f, g]
    S = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
    pts = flats(M, F, coords, p0, dirs, S)
    for p in pts:
        Y = F.y(coords, p)
        C = [q for q in S if M.ip(q, Y) == 0]
        st_all = T.stabiliser(M, e, C)
        ok, alive, h = T.d_flat_support(M, C, L if anom else None)
        st_d = T.stabiliser(M, e, alive) if ok else None
        key = ((f, g), st_all, ok, st_d)
        res[key] += 1
        if res[key] == 1:
            print(f'  emb {f},{g} free {free} |Y|^2 {M.ip(Y, Y)} cand {len(C)} all {st_all} Dflat {ok} D {st_d} {time.time()-t0:.0f}s', flush=True)
print(dict(res))
