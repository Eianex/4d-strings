# ruff: noqa
"""Simulated annealing over 'positive bases': 18 conflict-free D-alive candidates, linearly
independent (rank 18 = all of the complement of the SM Cartan, so the unbroken group is exactly
SM x nothing abelian), with -L (FI) strictly inside their simplicial cone (model 12: a positive
kernel vector instead; see below). Score = number of fields psi with -psi = sum n_i s_i, n_i
non-negative integers (all-order gauge-allowed sources, unique since the basis is independent).
Float search, exact re-check of the winners."""
import sys, time, random, pickle
import numpy as np
from smv import *
mi, which, SEC, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
t0 = time.time()
V = Vac(mi, which)
M = V.M
assert V.anom
ok, C, _ = T.d_flat_support(M, V.cands, V.L)
n = len(C)
Cset = set(C)
conf = np.zeros((n, n), bool)
for i in range(n):
    for j in range(i + 1, n):
        if tuple(x - y for x, y in zip(C[i], C[j])) in V.rs and V.twist[C[i]] == V.twist[C[j]] and V.hmom[C[i]] == V.hmom[C[j]]:
            conf[i, j] = conf[j, i] = True
P = V.cands                                   # possible psi (others are not in the span)
# 18-dim coordinates: project onto an orthonormal basis of span(C)
Gc = np.array([[float(x) for x in M.gvec(c)] for c in C])
U, s_, Vt = np.linalg.svd(Gc)
RK = int((s_ > 1e-8).sum()); Bs = Vt[:RK]
print("rank", RK)
X = Gc @ Bs.T
Pi = {q: i for i, q in enumerate(P)}
XP = np.array([[float(x) for x in M.gvec(q)] for q in P]) @ Bs.T
cidx = [Pi[c] for c in C]                    # position of C[i] in P
l = np.array([float(x) for x in M.gvec(V.L)]) @ Bs.T
rng = random.Random(seed)
TW = int(sys.argv[5]) if len(sys.argv) > 5 else 0
tC = np.array([V.twist[c] for c in C]); tP = np.array([V.twist[q] for q in P])


def evaluate(S):
    B = X[S].T
    try:
        Binv = np.linalg.inv(B)
    except np.linalg.LinAlgError:
        return None
    if np.linalg.cond(B) > 1e9:
        return None
    w = Binv @ (-l)
    if w.min() < 1e-7:
        return None
    N = -(XP @ Binv.T)                       # rows: coefficients of -psi
    inS = np.zeros(len(P), bool); inS[[cidx[i] for i in S]] = True
    good = (np.abs(N - np.round(N)) < 1e-6).all(1) & (N > -1e-6).all(1) & ~inS
    if TW:
        tws = (np.round(N[good]) @ tC[S] + tP[good]) % 6
        return int((tws == 0).sum()) * 100 + int(good.sum()), w
    return int(good.sum()), w


def random_start():
    for _ in range(10000):
        order = list(range(n)); rng.shuffle(order)
        S = []
        for i in order:
            if conf[i, S].any() if S else False: continue
            if np.linalg.matrix_rank(X[S + [i]]) == len(S) + 1:
                S.append(i)
            if len(S) == RK: break
        if len(S) == RK:
            r = evaluate(S)
            if r is not None:
                return S, r
    # fall back: phase-1 style search by annealing on negativity is not implemented
    return None


best = None
why = Counter()
ITS = 30000; COOL = 0.9998
pool = set(); KEEP = int(sys.argv[6]) if len(sys.argv) > 6 else 3
starts = 0
while time.time() - t0 < SEC:
    st = None
    # random start: random positive basis via random LP with interior objective
    from scipy.optimize import linprog
    order = list(range(n)); rng.shuffle(order)
    sub = []
    for i in order:
        if not any(conf[i, j] for j in sub): sub.append(i)
    # max-support point on sub, then pick 18 independent among the support greedily by weight
    m_ = len(sub)
    lp = linprog(np.r_[np.zeros(m_), -np.ones(m_)], A_ub=np.hstack([-np.eye(m_), np.eye(m_)]), b_ub=np.zeros(m_),
                 A_eq=np.hstack([X[sub].T, np.zeros((X.shape[1], m_))]), b_eq=-l,
                 bounds=[(0, None)] * m_ + [(0, 1)] * m_, method='highs')
    if lp.status != 0:
        why['lp'] += 1; continue
    keep0 = lp.x[:m_] > 1e-7
    sub = [s for s, k in zip(sub, keep0) if k]
    lp.x = lp.x[:m_][keep0]
    if np.linalg.matrix_rank(X[sub]) < RK:
        why['rank', len(sub), int(np.linalg.matrix_rank(X[sub]))] += 1; continue
    # reduce an interior positive combination to a positive basis by Caratheodory moves (random)
    Ssub = list(sub); w = lp.x.copy()
    while len(Ssub) > RK:
        A = X[Ssub].T
        ns = np.linalg.svd(A)[2][-1] if len(Ssub) > RK else None
        if ns is None: break
        k = ns if rng.random() < 0.5 else -ns
        pos = k > 1e-12
        if not pos.any(): k = -k; pos = k > 1e-12
        t = min(w[pos] / k[pos])
        w = w - t * k
        keep = w > 1e-9
        Ssub = [s for s, kp in zip(Ssub, keep) if kp]; w = w[keep]
    if len(Ssub) != RK:
        why['cara', len(Ssub)] += 1; continue
    r = evaluate(Ssub)
    if r is None:
        why['eval'] += 1; continue
    starts += 1
    S, (sc, w) = Ssub, r
    temp = 2.0 if not TW else 100.0
    for it in range(ITS):
        out = rng.randrange(RK)
        inn = rng.randrange(n)
        if inn in S or any(conf[inn, j] for j in S if j != S[out]): continue
        S2 = S[:out] + [inn] + S[out + 1:]
        r2 = evaluate(S2)
        if r2 is None: continue
        if r2[0] <= sc or rng.random() < np.exp((sc - r2[0]) / temp):
            S, sc, w = S2, r2[0], r2[1]
        temp = max(0.05, temp * COOL)
        if sc <= KEEP:
            pool.add(tuple(sorted(S)))
        if best is None or sc < best[0]:
            best = (sc, sorted(S))
            print(f'  best {sc} start {starts} it {it} {time.time()-t0:.0f}s', flush=True)
print('why', sorted(why.items(), key=str)[:12]); print('starts', starts, 'best', best[0] if best else None)
print('pool', len(pool))
pickle.dump(dict(best=best, C=C, pool=sorted(pool)), open(HERE / f'anneal_{mi}_{which}_{seed}.pkl', 'wb'))
