# ruff: noqa
"""MILP with lazy cuts for an all-order F-flat vacuum (anomalous models 13, 14).
Variables: x_i (select candidate i), w_i = |vev_i|^2. Constraints: sum w c = -L (FI), eps x <= w <= R x,
sum x = 18 (rank of the complement of the SM Cartan), conflict-free, non-SM roots broken, and for
every rule-passing source psi * prod phi (support T) found so far: sum_{T} x <= |T| - 1.
Each MILP solution is checked exactly (kernel 0, exact positive weights, stabiliser, all-order
sources with the rules); passing sources become new cuts. Rank-deficient solutions get a no-good cut."""
import sys, time, pickle, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from smv import *
mi, which, LIM, PRE = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
t0 = time.time()
V = Vac(mi, which); M = V.M
ok, C, _ = T.d_flat_support(M, V.cands, V.L)
n = len(C); Ci = {c: i for i, c in enumerate(C)}
conf = [(i, j) for i in range(n) for j in range(i + 1, n)
        if tuple(x - y for x, y in zip(C[i], C[j])) in V.rs and V.twist[C[i]] == V.twist[C[j]] and V.hmom[C[i]] == V.hmom[C[j]]]
G = np.array([[float(x) for x in M.gvec(c)] for c in C]).T
rhs = -np.array([float(x) for x in M.gvec(V.L)])
target_stab = V.stab(C)
keep = set(r for r in M.roots if all(M.ip(r, q) == 0 for q in C))
cover = set()
for rt in M.roots:
    if rt in keep: continue
    cover.add(tuple(i for i in range(n) if M.ip(rt, C[i]) != 0))
rulecache = {}
def rule(q, T_):
    key = (q, T_)
    if key not in rulecache:
        rulecache[key] = V.rules([q] + [C[i] for i in T_])
    return rulecache[key]
# pre-enumerate low-degree sources psi + sum_{T} c = 0, |T| <= PRE (multisets)
cuts = set()
sums = {}
for k in range(1, PRE // 2 + 1 if PRE > 1 else 2):
    pass
pair = {}
for i in range(n):
    for j in range(i, n):
        pair.setdefault(tuple(a + b for a, b in zip(C[i], C[j])), []).append((i, j))
npre = Counter()
for q in V.cands:
    mq = tuple(-x for x in q)
    if PRE >= 2:
        for T_ in pair.get(mq, []):
            npre[3, rule(q, T_)] += 1
            if rulecache[q, T_] == 'pass': cuts.add(frozenset(T_))
    if PRE >= 3:
        for a in range(n):
            rest = tuple(x - y for x, y in zip(mq, C[a]))
            for (i, j) in pair.get(rest, []):
                if a <= i:
                    T_ = (a, i, j)
                    npre[4, rule(q, T_)] += 1
                    if rulecache[q, T_] == 'pass': cuts.add(frozenset(T_))
print('alive', n, 'conflicts', len(conf), 'target', target_stab, 'pre-sources', sorted(npre.items()), 'cuts', len(cuts), f'{time.time()-t0:.0f}s', flush=True)
nogood = []
R, EPS = float(sys.argv[5]), float(sys.argv[6])
GE = len(sys.argv) > 7 and sys.argv[7] == 'ge'
it_ = 0; found = None
while time.time() - t0 < LIM:
    it_ += 1
    nv = 2 * n
    A, lo, hi = [], [], []
    for row, b in zip(G, rhs):
        A.append(np.r_[np.zeros(n), row]); lo.append(b); hi.append(b)
    r = np.r_[np.ones(n), np.zeros(n)]; A.append(r); lo.append(18); hi.append(np.inf if GE else 18)
    for i in range(n):
        r = np.zeros(nv); r[i] = -EPS; r[n + i] = 1; A.append(r); lo.append(0); hi.append(np.inf)
        r = np.zeros(nv); r[i] = -R; r[n + i] = 1; A.append(r); lo.append(-np.inf); hi.append(0)
    for i, j in conf:
        r = np.zeros(nv); r[i] = 1; r[j] = 1; A.append(r); lo.append(-np.inf); hi.append(1)
    for idx in cover:
        r = np.zeros(nv); r[list(idx)] = 1; A.append(r); lo.append(1); hi.append(np.inf)
    for T_ in cuts:
        r = np.zeros(nv); r[list(T_)] = 1; A.append(r); lo.append(-np.inf); hi.append(len(T_) - 1)
    for ng in nogood:
        r = np.zeros(nv); r[list(ng)] = 1; A.append(r); lo.append(-np.inf); hi.append(len(ng) - 1)
    rng = np.random.default_rng(it_)
    res = milp(np.r_[rng.random(n) * 0.01, np.zeros(n)], constraints=LinearConstraint(np.array(A), lo, hi),
               integrality=np.r_[np.ones(n), np.zeros(n)], bounds=Bounds(np.zeros(nv), np.r_[np.ones(n), R * np.ones(n)]),
               options=dict(time_limit=max(10, min(600, LIM - (time.time() - t0)))))
    if res.x is None:
        print('MILP status', res.status, res.message, f'{time.time()-t0:.0f}s', flush=True); break
    sel = [i for i in range(n) if res.x[i] > 0.5]
    S = [C[i] for i in sel]
    if kernel(S):
        nogood.append(sel); print(' it', it_, 'kernel>0, no-good', flush=True); continue
    sol = Solver(S)
    w = sol(tuple(-x for x in V.L))
    if w is None or not all(x > 0 for x in w):
        nogood.append(sel); print(' it', it_, 'weights not positive', flush=True); continue
    st = V.stab(S)
    if st != target_stab:
        nogood.append(sel); print(' it', it_, 'stab', st, flush=True); continue
    newcuts = 0; srcs = []
    Sset = set(S)
    for q in V.cands:
        if q in Sset: continue
        nn = sol(tuple(-x for x in q))
        if nn is not None and all(x >= 0 and x.denominator == 1 for x in nn):
            T_ = tuple(sorted(sel[i] for i, x in enumerate(nn) for _ in range(int(x))))
            r_ = rule(q, T_)
            srcs.append((len(T_) + 1, r_))
            if r_ == 'pass':
                cuts.add(frozenset(T_)); newcuts += 1
    print(' it', it_, 'sources (degree, rule)', sorted(srcs), 'new cuts', newcuts, f'{time.time()-t0:.0f}s', flush=True)
    if newcuts == 0:
        found = dict(S=S, w=w, srcs=srcs, cf=V.conflict_free(S))
        print('FOUND all-order F-flat support (rules):', [V.singlets.index(c) for c in S], [str(x) for x in w], flush=True)
        break
pickle.dump(dict(found=found, cuts=cuts, nogood=nogood), open(HERE / f'fmilp_{mi}_{which}_{"ge" if GE else "eq"}.pkl', 'wb'))
print('done', f'{time.time()-t0:.0f}s')
