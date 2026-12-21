# ruff: noqa  -- exploratory scratch script (class VI seed scan with astra's block rule, notes 7.7)
# usage: PYTHONPATH=src python agents/opus-5.5-high/rigid/vi_seedscan.py <seed> <draws>  (writes seed<seed>.pkl)
# sample class VI D-flat supports (indep.py method), keep those with no source passing factor_allowed
import sys, pickle, time
sys.path.insert(0, 'tests')
import numpy as np, sympy as sp
from fractions import Fraction as Fr
from collections import Counter, defaultdict
from scipy.optimize import linprog
import test_rigid_class_vi_sm as T
from strings4d.class_v_sources import factor_allowed
qs, info, gi, roots, verts = T._model()
n = len(qs)
L = [sum(q[i] for q in qs) for i in range(22)]
conf = [set() for _ in qs]
idx = {q: i for i, q in enumerate(qs)}
for i in range(n):
    for j in range(i + 1, n):
        if T._sub(qs[i], qs[j]) in roots:
            conf[i].add(j); conf[j].add(i)
Lf = np.array([float(x) for x in L])
seed, draws = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(seed)
sups = set()
for _ in range(draws):
    order = rng.permutation(n); chosen = []; banned = set()
    for i in order:
        if i in banned: continue
        chosen.append(i); banned |= conf[i]; banned.add(i)
    S = np.array([[float(x) for x in qs[i]] for i in chosen]).T
    res = linprog(np.r_[rng.exponential(size=len(chosen)), 0], A_eq=np.hstack([S, Lf[:, None]]),
                  b_eq=np.zeros(22), bounds=[(0, None)] * len(chosen) + [(1, 1)], method='highs')
    if res.status == 0:
        sups.add(tuple(sorted(chosen[k] for k in range(len(chosen)) if res.x[k] > 1e-9)))
print('seed', seed, 'distinct supports', len(sups), flush=True)
out = []
t0 = time.time()
for si, sup in enumerate(sorted(sups)):
    vev = [qs[i] for i in sup]
    B = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q] for q in vev])
    if B.rank() < len(vev):
        continue
    P = B.T * (B * B.T).inv()
    P = [[Fr(str(P[i, j])) for j in range(len(vev))] for i in range(22)]
    def split(q):
        c = [sum(q[i] * P[i][j] for i in range(22) if q[i]) for j in range(len(vev))]
        r = any(q[i] - sum(c[j] * vev[j][i] for j in range(len(vev))) for i in range(22))
        return c, r
    w, _ = split(tuple(-x for x in L))
    if min(w) <= 0:
        continue
    # chiral?
    ub = frozenset(r for r in roots if all(T._ip(r, v) == 0 for v in vev))
    srcs = []
    for q in qs:
        if q in vev: continue
        c, r = split(q)
        if r: continue
        nn = [-x for x in c]
        if not all(x.denominator == 1 and x >= 0 for x in nn) or sum(nn) < 2: continue
        term = [q] + [p for x, p in zip(nn, vev) for _ in range(int(x))]
        if sum(info[x][0] for x in term) % 6: continue
        if len(term) == 3 and tuple(map(sum, zip(*(info[x][1] for x in term)))) != (1, 1, 1): continue
        srcs.append((len(term), factor_allowed([verts[x] for x in term])))
    if any(ok for _, ok in srcs):
        continue
    comps = T._factors(ub)
    # net chiral count via projection on the unbroken Cartan (pairings with unbroken roots + U(1) part)
    Bm = B
    G = sp.Matrix([[sp.Rational(str(x)) for x in row] for row in gi])
    mi = (Bm * G * Bm.T).inv()
    Pc = Counter()
    for q in qs:
        v = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q]])
        Pc[tuple(v - (v * G * Bm.T) * mi * Bm)] += 1
    ch = {q: m - Pc.get(tuple(-x for x in q), 0) for q, m in Pc.items()}
    nch = sum(m for m in ch.values() if m > 0)
    rec = dict(sup=sup, srcs=srcs, comps=[len(c) for c in comps], rank=22 - len(vev), chiral=nch)
    out.append(rec)
    print(si, 'F-SAFE', rec['comps'], 'rank', rec['rank'], 'chiral', nch, 'srcs', sorted(srcs), flush=True)
print('done', len(out), time.time() - t0, flush=True)
pickle.dump(out, open(f'seed{seed}.pkl', 'wb'))
