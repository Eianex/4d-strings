# ruff: noqa
"""Exact inspection of one candidate Standard-Model vacuum: model 12, emb (0,4), face free (4,7)."""
import sys, pickle
from collections import Counter
from fractions import Fraction as Fr
from common import *
mi = 12
M, d = load(*THREE[mi])
chains, embs = M.embeddings()
fg = (0, 4); free = (4, 7)
e = embs[fg]
F = T.Frame(M, e)
sols = pickle.load(open(HERE / 'faces_12_K2.pkl', 'rb'))
(coords, p0, dirs), = [v for k, v in sols.items() if k[0] == fg and k[1] == free]
assert not dirs
Y = F.y(coords, p0)
print('Y.Y', M.ip(Y, Y), 'k_Y', 2 * M.ip(Y, Y), 'sin2', 1 / (1 + 2 * M.ip(Y, Y)))
Hch = T.commutant_group(M, e)
print('H factor sizes', [len(c) for c in M.factors([r for c in Hch for r in c] and [r for r in M.roots if all(M.ip(r, v) == 0 for v in e)])])
for i in free:
    s = F.simple[i]
    print('free root', i, 'in G factor of size', next(len(c) for c in M.factors() if s in c))
print('colour factor size', next(len(c) for c in M.factors() if e[0] in c), 'weak', next(len(c) for c in M.factors() if e[2] in c))
# Y restricted: values on roots of G
print('Y on G simple chains:', [[str(M.ip(Y, r)) for r in ch] for ch in chains])
# exact content at weight level
raw = Counter((M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, Y)) for q in M.fields)
net = {k: raw[k] - raw.get(tuple(-x for x in k), 0) for k in raw}
net = {k: v for k, v in net.items() if v > 0}
fam = Counter()
for (a, b), t, y, n in [((1, 0), 1, Fr(1, 6), 3)]: pass
print('net SM weights:', sorted((tuple(str(x) for x in k), v) for k, v in net.items()))
# ---- the vacuum
S = sorted(set(q for q in M.fields if all(M.ip(q, v) == 0 for v in e)))
C = [q for q in S if M.ip(q, Y) == 0]
print('SM singlet weights', len(S), 'candidates', len(C), 'distinct', len(set(C)))
print('stab all', T.stabiliser(M, e, C))
ok, alive, h = T.d_flat_support(M, C, None)
print('D-flat', ok, 'alive', len(alive), 'stab D', T.stabiliser(M, e, alive))
# twist sectors of candidates
tw = {}
for (q, t, r), n in d['fields'].items():
    tw.setdefault(tuple(fr(x) for x in q), []).append((t, tuple(fr(x) for x in r)))
print('candidate twists', Counter(t for q in C for t, _ in tw[q]))
# root differences among candidates
rs = set(M.roots)
conf = [(i, j) for i in range(len(C)) for j in range(i + 1, len(C)) if tuple(a - b for a, b in zip(C[i], C[j])) in rs]
print('candidate pairs differing by a root', len(conf))
# rank of candidates
print('rank of candidates', T.rank([M.gvec(c) for c in C], 22))
pickle.dump(dict(Y=Y, C=C, tw=tw), open(HERE / 'sm12.pkl', 'wb'))
