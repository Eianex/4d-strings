# ruff: noqa
"""MILP: a support x in {0,1}^95 among the candidates with w >= x (w <= 50 x), sum w c = 0,
no two of it joined by a conflict or a cubic source (passing twist, H, block), and breaking every
root outside SU(3) x SU(2) x SU(3)_hid. Feasible supports are re-checked exactly (rank, stabiliser)."""
import pickle, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
exec(open(HERE_FILE := __file__.replace('fmilp.py', 'fsearch.py')).read().split("rng = random.Random")[0])
keep = set(r for r in M.roots if all(M.ip(r, q) == 0 for q in C))  # target group roots
print('target roots', len(keep))
brk = [r for r in M.roots if r not in keep]
nv = 2 * n
RATIO = float(sys.argv[1]) if len(sys.argv) > 1 else 50
EDGES = {'all': bad | conf, 'conf': conf, 'bad': bad, 'none': set()}[sys.argv[2] if len(sys.argv) > 2 else 'all']
A, lo, hi = [], [], []
G = np.array([[float(x) for x in M.gvec(c)] for c in C]).T
for row in G:
    A.append(np.r_[np.zeros(n), row]); lo.append(0); hi.append(0)
for i in range(n):  # w_i >= x_i, w_i <= 50 x_i
    r = np.zeros(nv); r[i] = -1; r[n + i] = 1; A.append(r); lo.append(0); hi.append(np.inf)
    r = np.zeros(nv); r[i] = -RATIO; r[n + i] = 1; A.append(r); lo.append(-np.inf); hi.append(0)
for i, j in EDGES:
    r = np.zeros(nv)
    r[i] += 1; r[j] += 1
    A.append(r); lo.append(-np.inf); hi.append(1)
seen = set()
for rt in brk:
    idx = tuple(i for i in range(n) if M.ip(rt, C[i]) != 0)
    if idx in seen: continue
    seen.add(idx)
    r = np.zeros(nv); r[list(idx)] = 1; A.append(r); lo.append(1); hi.append(np.inf)
integrality = np.r_[np.ones(n), np.zeros(n)]
res = milp(np.r_[np.ones(n), np.zeros(n)], constraints=LinearConstraint(np.array(A), lo, hi),
           integrality=integrality, bounds=Bounds(np.zeros(nv), np.r_[np.ones(n), RATIO * np.ones(n)]),
           options=dict(time_limit=600))
print('status', res.status, res.message, f'{time.time()-t0:.0f}s')
if res.x is not None:
    S = [C[i] for i in range(n) if res.x[i] > 0.5]
    print('support', len(S), 'good', good(S), 'stab', T.stabiliser(M, e, S))
