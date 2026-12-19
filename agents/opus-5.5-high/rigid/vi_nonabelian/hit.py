# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Analyse a ycone hit: the Y solutions on null(S), their Y-neutral fields, conflicts, FI cone, k_Y,
and the generic stabiliser of the Y-neutral span."""
import vi, ysm, sys, pickle, random, os
from fractions import Fraction as F
from embs import EMBS
import numpy as np
from scipy.optimize import linprog

name = sys.argv[1]
e = vi.Emb(EMBS[name]); D = len(e.H)
log = pickle.load(open(f'local/scratch/vithree/ycone_{name}_0.pkl', 'rb'))['log']
S = next(x[0] for x in log if x[0] != 'end' and x[1])
print('S', S)
st = vi.data()['states']
G = ysm.groups_of(st, lambda q: tuple(int(x) for x in e.hw(q)), e.tc)
rows = [list(e.eff[i][1]) + [F(0)] for i in S]
sols, stt = ysm.search(G, D, rows, 100000)
print('sols', len(sols), stt)
conf = vi.conflicts(e)
rep = [next(iter(v)) for k, mu, v in e.eff]
Hm = e.H
def y22(c): return [sum(c[k] * Hm[k][j] for k in range(D)) for j in range(22)]
out = []
rnd = random.Random(3)
for si, R in enumerate(sols):
    Rr, piv = ysm.rref(R, D + 1)
    c0 = [F(0)] * D
    for i, p in enumerate(piv): c0[p] = Rr[i][D]
    dirs = vi.nullspace([r[:D] for r in Rr], D)
    c = [a + sum(F(rnd.randint(-40, 40), rnd.randint(1, 20)) * d[k] for d in dirs) for k, a in enumerate(c0)]
    Y = y22(c)
    neutral = [i for i in range(len(e.eff)) if sum(a * b for a, b in zip(e.eff[i][1], c)) == 0]
    kY = 2 * vi.ip(Y, Y)
    pairs = sum(1 for a in neutral for b in conf[a] if b in neutral and a < b)
    A = np.array([[float(x) for x in e.eff[i][1]] for i in neutral]).T
    r = linprog(np.zeros(len(neutral)), A_eq=A, b_eq=-np.array([float(x) for x in e.Lc]), bounds=[(0, None)] * len(neutral), method='highs')
    print(si, 'affdim', len(dirs), 'neutral', len(neutral), 'conflict pairs', pairs, 'cone', r.status == 0, 'kY(random pt)', float(kY), flush=True)
    out.append(dict(R=R, c0=c0, dirs=dirs, c=c, neutral=neutral))
pickle.dump(dict(S=S, sols=out), open(f'local/scratch/vithree/hit_{name}.pkl', 'wb'))
