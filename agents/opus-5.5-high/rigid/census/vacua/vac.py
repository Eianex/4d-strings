# ruff: noqa  (scratch)
"""Vacuum stage for one SM-compatible hypercharge of hyp_<tag>_K<K>.pkl (no FI term):
MILP for a minimal conflict-free D-flat support breaking every root outside SM x hidden (rank
cuts until the stabiliser equals that of all D-alive candidates), Caratheodory reduction of the
kernel, then the exact all-order source towers (kernel 1) or the MILP minimal degrees.
argv: tag K record-index [avoid-cubic 0/1]."""
import sys, time, itertools, pickle, random
from collections import Counter
from fractions import Fraction as Fr
from math import lcm, gcd
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
from cv import *
t0 = time.time()
tag, K, ri = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
AVOID = int(sys.argv[4]) if len(sys.argv) > 4 else 1
FEAS = int(sys.argv[5]) if len(sys.argv) > 5 else 0
recs = pickle.load(open(HERE / f'hyp_{tag}_K{K}.pkl', 'rb')) if not tag.endswith('X') else None
R = recs[ri]
X = Census(*MODELS[tag]); M = X.M
e, Y, Calive = X.embs[R['emb']], R['Y'], R['alive']
target = T.stabiliser(M, e, Calive)
print('==', tag, 'record', ri, 'emb', R['emb'], 'k_Y', R['kY'], 'alive', len(Calive), 'target stab', target, flush=True)
n = len(Calive)
keep = set(r for r in M.roots if all(M.ip(r, q) == 0 for q in Calive))
bad = []
if AVOID:
    for i in range(n):
        for j in range(i, n):
            q = tuple(-(x + y) for x, y in zip(Calive[i], Calive[j]))
            if q in X.fset and X.rules([q, Calive[i], Calive[j]]) == 'pass':
                bad.append((i, j))
conf = [(i, j) for i in range(n) for j in range(i + 1, n)
        if tuple(x - y for x, y in zip(Calive[i], Calive[j])) in X.rs and X.twist[Calive[i]] == X.twist[Calive[j]]
        and X.hmom[Calive[i]] == X.hmom[Calive[j]]]
print('cubic-bad pairs', len(bad), 'conflicts', len(conf), flush=True)


def support_milp(extra_cuts=(), ratio=1000.0, seed=0):
    nv = 2 * n
    A, lo, hi = [], [], []
    G = np.array([[float(x) for x in M.gvec(c)] for c in Calive]).T
    for row in G:
        A.append(np.r_[np.zeros(n), row]); lo.append(0); hi.append(0)
    for i in range(n):
        r = np.zeros(nv); r[i] = -1; r[n + i] = 1; A.append(r); lo.append(0); hi.append(np.inf)
        r = np.zeros(nv); r[i] = -ratio; r[n + i] = 1; A.append(r); lo.append(-np.inf); hi.append(0)
    xb = np.ones(n)
    for i, j in bad + conf:
        if i == j: xb[i] = 0; continue
        r = np.zeros(nv); r[i] = 1; r[j] = 1; A.append(r); lo.append(-np.inf); hi.append(1)
    seen = set()
    for rt in M.roots:
        if rt in keep: continue
        idx = tuple(i for i in range(n) if M.ip(rt, Calive[i]) != 0)
        if idx in seen: continue
        seen.add(idx)
        r = np.zeros(nv); r[list(idx)] = 1; A.append(r); lo.append(1); hi.append(np.inf)
    for r, l, h in extra_cuts:
        A.append(r); lo.append(l); hi.append(h)
    rng = np.random.default_rng(seed)
    cost = np.r_[(np.ones(n) + 1e-3 * rng.random(n)) * (0 if FEAS else 1), np.zeros(n)]
    res = milp(cost, constraints=LinearConstraint(np.array(A), lo, hi),
               integrality=np.r_[np.ones(n), np.zeros(n)], bounds=Bounds(np.zeros(nv), np.r_[xb, ratio * np.ones(n)]),
               options=dict(time_limit=600))
    return res


def kernel(S):
    return T.nullspace([list(col) for col in zip(*[M.gvec(c) for c in S])], len(S))


def positive_weights(S):
    """Exact w > 0 with sum w_i s_i = 0, or None."""
    Kb = kernel(S)
    if not Kb:
        return None
    lp = linprog(np.zeros(len(Kb)), A_ub=-np.array([[float(k[i]) for k in Kb] for i in range(len(S))]),
                 b_ub=-np.ones(len(S)), bounds=[(None, None)] * len(Kb), method='highs')
    if lp.status != 0:
        return None
    for den in (1, 2, 6, 12, 60, 840, 10 ** 4, 10 ** 6):
        t = [Fr(x).limit_denominator(den) for x in lp.x]
        w = [sum(tk * k[i] for tk, k in zip(t, Kb)) for i in range(len(S))]
        if all(x > 0 for x in w):
            L_ = lcm(*[x.denominator for x in w])
            w = [x * L_ for x in w]
            g = 0
            for x in w: g = gcd(g, int(x))
            return [Fr(int(x) // g) for x in w]
    return None


def reduce_kernel(S):
    """Caratheodory: move along kernel directions keeping w >= 0 and drop a vev while the
    stabiliser stays the target. Returns the reduced support."""
    S = list(S)
    changed = True
    while changed:
        changed = False
        Kb = kernel(S)
        if len(Kb) <= 1:
            break
        w = positive_weights(S)
        for k in Kb:
            for sg in (1, -1):
                d = [sg * x for x in k]
                ts = [(-wi / di, i) for i, (wi, di) in enumerate(zip(w, d)) if di < 0]
                if not ts: continue
                tmin, i0 = min(ts)
                w2 = [wi + tmin * di for wi, di in zip(w, d)]
                S2 = [c for c, x in zip(S, w2) if x > 0]
                if len(S2) < len(S) and T.stabiliser(M, e, S2) == target and positive_weights(S2):
                    S = S2; changed = True; break
            if changed: break
    return S


cuts, found = [], None
for attempt in range(40):
    res = support_milp(cuts, seed=attempt)
    if res.status != 0:
        print('MILP status', res.status, f'{time.time()-t0:.0f}s'); break
    idx = [i for i in range(n) if res.x[i] > 0.5]
    S = [Calive[i] for i in idx]
    st = T.stabiliser(M, e, S)
    print(f'  support {len(S)} stab {st} kernel {len(kernel(S))} {time.time()-t0:.0f}s', flush=True)
    if st == target:
        found = S; break
    Ub = T.nullspace([M.gvec(c) for c in S], 22)
    rr = random.Random(attempt)
    for _ in range(3):
        u = [sum(rr.randint(1, 97) * b[i] for b in Ub) for i in range(22)]
        hits = [i for i in range(n) if sum(a_ * b_ for a_, b_ in zip(M.gvec(Calive[i]), u))]
        r = np.zeros(2 * n); r[hits] = 1; cuts.append((r, 1, np.inf))
if found is None:
    print('no support'); sys.exit()
S = reduce_kernel(found)
w = positive_weights(S)
Kb = kernel(S)
print('reduced support', len(S), 'kernel', len(Kb), 'stab', T.stabiliser(M, e, S), 'w', [int(x) for x in w], flush=True)
print('conflict-free', X.conflict_free(S), 'exact D-flat', all(sum(wi * c[j] for wi, c in zip(w, S)) == 0 for j in range(22)))
print('twists', Counter(X.twist[c] for c in S))
pickle.dump(dict(rec=ri, S=S, w=w, kernel=len(Kb), Y=Y, emb=R['emb']), open(HERE / f'vac_{tag}_{ri}.pkl', 'wb'))
print('done', f'{time.time()-t0:.0f}s')
