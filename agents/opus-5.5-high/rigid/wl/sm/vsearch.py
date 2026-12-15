# ruff: noqa
"""Random LP vertices of {w >= 0 : sum w c = -L} on conflict-free subsets of the D-alive candidates:
kernel-0 supports. Count gauge-allowed sources psi*prod phi^n to all orders (exact)."""
import sys, time, random, pickle
import numpy as np
from scipy.optimize import linprog
from smv import *
mi, which, N = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
t0 = time.time()
V = Vac(mi, which)
M = V.M
ok, C, _ = T.d_flat_support(M, V.cands, V.L if V.anom else None)
n = len(C)
conf = [(i, j) for i in range(n) for j in range(i + 1, n)
        if tuple(x - y for x, y in zip(C[i], C[j])) in V.rs and V.twist[C[i]] == V.twist[C[j]] and V.hmom[C[i]] == V.hmom[C[j]]]
adj = {i: set() for i in range(n)}
for i, j in conf: adj[i].add(j); adj[j].add(i)
print('model', mi, which, 'alive', n, 'conflicts', len(conf), 'stab(alive)', V.stab(C), flush=True)
G = np.array([[float(x) for x in M.gvec(c)] for c in C]).T
rhs = -np.array([float(x) for x in M.gvec(V.L)]) if V.anom else np.zeros(22)
others = [q for q in M.fields]
rng = random.Random(1)
found = []
stats = Counter()
seen = set()
for trial in range(N):
    order = list(range(n)); rng.shuffle(order)
    sub = []
    for i in order:
        if not adj[i] & set(sub): sub.append(i)
    c = np.array([rng.random() for _ in sub])
    if V.anom:
        lp = linprog(c, A_eq=G[:, sub], b_eq=rhs, bounds=[(0, None)] * len(sub), method='highs-ds')
    else:
        lp = linprog(c, A_eq=np.vstack([G[:, sub], np.ones(len(sub))]), b_eq=np.r_[rhs, 1.0], bounds=[(0, None)] * len(sub), method='highs-ds')
    if lp.status != 0:
        stats['lp-infeasible'] += 1; continue
    S = sorted(C[sub[k]] for k in range(len(sub)) if lp.x[k] > 1e-9)
    key = tuple(S)
    if key in seen: stats['dup'] += 1; continue
    seen.add(key)
    if kernel(S):
        stats['kernel>0'] += 1; continue
    st = V.stab(S)
    if st[:3] != (6, 2, 1):
        stats['stab', st] += 1; continue
    sol = Solver(S)
    nsrc = []
    Sset = set(S)
    for q in M.fields:
        if q in Sset: continue
        x = sol(tuple(-v for v in q))
        if x is not None and all(v >= 0 and v.denominator == 1 for v in x):
            nsrc.append((q, tuple(int(v) for v in x)))
    stats['ok'] += 1
    stats['nsrc', min(len(nsrc), 10)] += 1
    found.append((len(nsrc), S, nsrc))
    if len(nsrc) <= 2:
        print('  trial', trial, 'support', len(S), 'stab', st, 'sources', len(nsrc), [sum(x) + 1 for _, x in nsrc], f'{time.time()-t0:.0f}s', flush=True)
    if time.time() - t0 > 40 * 60: break
print(sorted(stats.items(), key=str))
found.sort(key=lambda f: f[0])
pickle.dump(found[:50], open(HERE / f'vsearch_{mi}_{which}.pkl', 'wb'))
print('best', [f[0] for f in found[:20]], f'{time.time()-t0:.0f}s')
