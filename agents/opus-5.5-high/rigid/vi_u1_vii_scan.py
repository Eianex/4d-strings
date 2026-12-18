# ruff: noqa  -- exploratory scratch script (class VI U(1)/SU(5)/SU(6)^2 vacua and class VII, notes 7.8)
# class VII: adapter check + seed scan with the charge test and astra's factor_allowed (scratch)
import sys, pickle, time
import numpy as np, sympy as sp
from fractions import Fraction as Fr
from collections import Counter
from scipy.optimize import linprog
import vi_u1_lib as ylib
import test_rigid_non_chiral as rn
from strings4d.class_v_sources import factor_allowed
T = ylib.T
A7 = (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0)
qs, info, gi, roots, verts, mult = ylib.model(A7)
print('fields', len(qs), 'max mult', max(mult.values()), 'sum', sum(mult.values()))
ours = sorted((tuple(T._fr(sp.Rational(x)) if not isinstance(x, Fr) else x for x in q), t, tuple(T._fr(sp.Rational(x)) if not isinstance(x, Fr) else x for x in r)) for q, t, r in rn._rigid_fields(A7))
theirs = sorted((q, info[q][0], info[q][1]) for q in qs)
print('ours', len(ours), 'match', ours == theirs)
if ours != theirs:
    print(ours[:3]); print(theirs[:3])
ip = ylib.ipf(gi)
n = len(qs)
L = [sum(q[i] for q in qs) for i in range(22)]
conf = [set() for _ in qs]
for i in range(n):
    for j in range(i + 1, n):
        if T._sub(qs[i], qs[j]) in roots:
            conf[i].add(j); conf[j].add(i)
Lf = np.array([float(x) for x in L])
out = []
for seed in map(int, sys.argv[1:]):
    rng = np.random.default_rng(seed)
    sups = set()
    for _ in range(300):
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
    stats = Counter()
    for si, sup in enumerate(sorted(sups)):
        vev = [qs[i] for i in sup]
        B = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q] for q in vev])
        if B.rank() < len(vev):
            stats['dependent'] += 1
            continue
        P = B.T * (B * B.T).inv()
        P = [[Fr(str(P[i, j])) for j in range(len(vev))] for i in range(22)]
        def split(q):
            c = [sum(q[i] * P[i][j] for i in range(22) if q[i]) for j in range(len(vev))]
            r = any(q[i] - sum(c[j] * vev[j][i] for j in range(len(vev))) for i in range(22))
            return c, r
        w, _ = split(tuple(-x for x in L))
        if min(w) <= 0:
            stats['not D-flat'] += 1
            continue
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
        ct = not srcs
        bt = not any(ok for _, ok in srcs)
        stats['charge-test safe'] += ct
        stats['block safe'] += bt
        stats['ok'] += 1
        if bt:
            out.append(dict(seed=seed, sup=sup, srcs=srcs))
            print(si, 'F-SAFE', 'charge-test-safe' if ct else '', sorted(srcs), flush=True)
    print('seed', seed, dict(stats), flush=True)
pickle.dump(out, open('vii_' + '_'.join(sys.argv[1:]) + '.pkl', 'wb'))
