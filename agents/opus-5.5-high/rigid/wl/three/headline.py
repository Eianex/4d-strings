# ruff: noqa
"""Exact checks of the k_Y = 5/3 Standard-Model vacuum: model 12, emb (0,4), face free (6, 11)."""
import sys, pickle, time, itertools, random
from collections import Counter
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import milp, LinearConstraint, Bounds, linprog
sys.argv = ['pipeline.py', '12', '0']
src = open(__file__.replace('headline.py', 'pipeline.py')).read().split('summary = Counter()')[0]
exec(src)
e = embs[0, 4]
F = T.Frame(M, e); F.index = {q: i for i, q in enumerate(M.fields)}
basis, its = T.items(M, e)
tgt = T.target(3, 1)
coords, it2, ineq = F.items((6, 11))
sols, nodes = T.hypercharges(it2, tgt, len(coords), limit=20000, ineq=ineq)
mx = T.maximal(sols)
print('subspaces in face (6,11):', [(s.dim, [str(x) for x in s.point()]) for s in mx])
S_all = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
Sp = mx[0]
pts = flats(F, coords, Sp.point(), Sp.directions(), S_all)
print('minimal flats', len(pts))
Y = F.y(coords, pts[0])
print('Y.Y', M.ip(Y, Y), 'k_Y', 2 * M.ip(Y, Y))
print('Y on simple roots of G:', [[str(M.ip(Y, r)) for r in ch] for ch in chains])
# exact content
raw = Counter((M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, Y)) for q in M.fields)
net = {k: raw[k] - raw.get(tuple(-x for x in k), 0) for k in raw}
net = {k: v for k, v in net.items() if v > 0}
fam = {(1, 0, 1, Fr(1, 6)), (1, 0, -1, Fr(1, 6)), (-1, 1, 1, Fr(1, 6)), (-1, 1, -1, Fr(1, 6)), (0, -1, 1, Fr(1, 6)), (0, -1, -1, Fr(1, 6)),
       (0, 1, 0, Fr(-2, 3)), (1, -1, 0, Fr(-2, 3)), (-1, 0, 0, Fr(-2, 3)), (0, 1, 0, Fr(1, 3)), (1, -1, 0, Fr(1, 3)), (-1, 0, 0, Fr(1, 3)),
       (0, 0, 1, Fr(-1, 2)), (0, 0, -1, Fr(-1, 2)), (0, 0, 0, Fr(1))}
print('net content = 3 families exactly:', net == {k: 3 for k in fam})
C = [q for q in S_all if M.ip(q, Y) == 0]
ok, alive, h = T.d_flat_support(M, C, None)
print('candidates', len(C), 'D-flat', ok, 'alive', len(alive), 'stab all', T.stabiliser(M, e, C), 'stab D', T.stabiliser(M, e, alive))
pickle.dump(dict(Y=Y, C=C, alive=alive), open(HERE / 'hl.pkl', 'wb'))
