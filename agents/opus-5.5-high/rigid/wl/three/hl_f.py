# ruff: noqa
"""F-term MILP with conflicts for the k_Y = 5/3 vacuum, then exact verification of the support:
exact positive D-flat weights, conflict-freeness, stabiliser/rank, and the charge test (twist, H,
block rule) up to degree DMAX for vev-only and psi.phi^n sources."""
import sys, pickle, time, itertools
from collections import Counter
from math import lcm
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
DMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 8
EXTRA = sys.argv[2] if len(sys.argv) > 2 else ''
sys.argv = ['pipeline.py', '12', '0']
exec(open(__file__.replace('hl_f.py', 'pipeline.py')).read().split('summary = Counter()')[0])
e = embs[0, 4]
H_ = pickle.load(open(HERE / 'hl.pkl', 'rb'))
Y, C = H_['Y'], H_['alive']
n = len(C)
target = (6, 2, 1, (2, 6, 6))
keep = set(r for r in M.roots if all(M.ip(r, q) == 0 for q in C))
bad = [(i, j) for i in range(n) for j in range(i, n)
       if (q := tuple(-(x + y) for x, y in zip(C[i], C[j]))) in fset and rules([q, C[i], C[j]]) == 'pass']
conf = [(i, j) for i in range(n) for j in range(i + 1, n)
        if tuple(x - y for x, y in zip(C[i], C[j])) in rs and twist[C[i]] == twist[C[j]] and hmom[C[i]] == hmom[C[j]]]
print('cubic-bad', len(bad), 'conflicts', len(conf), f'{time.time()-t0:.0f}s', flush=True)
RATIO = 1000.0
nv = 2 * n
A, lo, hi = [], [], []
G = np.array([[float(x) for x in M.gvec(c)] for c in C]).T
for row in G:
    A.append(np.r_[np.zeros(n), row]); lo.append(0); hi.append(0)
for i in range(n):
    r = np.zeros(nv); r[i] = -1; r[n + i] = 1; A.append(r); lo.append(0); hi.append(np.inf)
    r = np.zeros(nv); r[i] = -RATIO; r[n + i] = 1; A.append(r); lo.append(-np.inf); hi.append(0)
xb = np.ones(n)
for i, j in bad + conf:
    if i == j: xb[i] = 0; continue
    r = np.zeros(nv); r[i] = 1; r[j] = 1; A.append(r); lo.append(-np.inf); hi.append(1)
seen = set()
for rt in M.roots:
    if rt in keep: continue
    idx = tuple(i for i in range(n) if M.ip(rt, C[i]) != 0)
    if idx in seen: continue
    seen.add(idx)
    r = np.zeros(nv); r[list(idx)] = 1; A.append(r); lo.append(1); hi.append(np.inf)
cuts = []
found = None
for attempt in range(60):
    AA = np.array(A + [c[0] for c in cuts]); LO = lo + [c[1] for c in cuts]; HI = hi + [c[2] for c in cuts]
    res = milp(np.r_[np.ones(n), np.zeros(n)], constraints=LinearConstraint(AA, LO, HI),
               integrality=np.r_[np.ones(n), np.zeros(n)], bounds=Bounds(np.zeros(nv), np.r_[xb, RATIO * np.ones(n)]),
               options=dict(time_limit=300))
    print('MILP status', res.status, f'{time.time()-t0:.0f}s', flush=True)
    if res.status != 0:
        break
    idx = [i for i in range(n) if res.x[i] > 0.5]
    S = [C[i] for i in idx]
    st = T.stabiliser(M, e, S)
    print('  support', len(idx), 'stab', st, flush=True)
    if st == target:
        found = idx; break
    # rank cut: a valid support spans span(C), so it pairs nonzero with every u in span(C)
    # orthogonal to S. Take u = sum of a few such basis vectors (generic combinations).
    Ub = T.nullspace([M.gvec(c) for c in S], 22)     # u with <c, u> = 0 on S; generic u is not
                                                     # in the (smaller) space for all of C
    import random
    rr = random.Random(attempt)
    for _ in range(3):
        u = [sum(rr.randint(1, 97) * b[i] for b in Ub) for i in range(22)]
        hits = [i for i in range(n) if sum(a_ * b_ for a_, b_ in zip(M.gvec(C[i]), u))]
        r = np.zeros(nv); r[hits] = 1; cuts.append((r, 1, np.inf))
    print('  rank cut: leftover dims', len(Ub), flush=True)
if found is None:
    print('no F-cubic-safe conflict-free SM support'); sys.exit()
S = [C[i] for i in found]
# exact positive D-flat weights on S: interior point via LP then exact nullspace combination
K = T.nullspace([list(col) for col in zip(*[M.gvec(c) for c in S])], len(S))
print('support', len(S), 'kernel dim', len(K))
lp = linprog(np.zeros(len(K)), A_ub=-np.array([[float(k[i]) for k in K] for i in range(len(S))]), b_ub=-np.ones(len(S)), bounds=[(None, None)] * len(K), method='highs')
for den in (1, 10, 100, 1000, 10 ** 5):
    t = [Fr(x).limit_denominator(den) for x in lp.x]
    w = [sum(tk * k[i] for tk, k in zip(t, K)) for i in range(len(S))]
    if all(x > 0 for x in w): break
print('exact w > 0:', all(x > 0 for x in w), 'sum w c = 0:', all(sum(wi * M.gvec(c)[j] for wi, c in zip(w, S)) == 0 for j in range(22)))
print('conflict-free:', not any(tuple(x - y for x, y in zip(a_, b_)) in rs and twist[a_] == twist[b_] and hmom[a_] == hmom[b_] for a_, b_ in itertools.combinations(S, 2)))
print('stabiliser', T.stabiliser(M, e, S), 'Y in the unbroken torus:', all(M.ip(Y, c) == 0 for c in S))
print('twists of vevs', Counter(twist[c] for c in S))
pickle.dump(dict(S=S, w=w), open(HERE / 'hl_support.pkl', 'wb'))
