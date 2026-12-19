# ruff: noqa  (scratch)
"""Vector-like SM-charged states (weights, conjugate pairs) of the model-13 k_Y = 17/3 vacuum."""
import pickle
from collections import Counter
from common import *
M, d = load(*THREE[13])
_, embs = M.embeddings()
r = pickle.load(open(HERE / 'g13.pkl', 'rb'))[0]
e, Y = embs[r['emb']], r['Y']
sm = Counter((M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, Y)) for q in M.fields)
vl = Counter()
for k, v in sm.items():
    kb = tuple(-x for x in k)
    if k != kb and k > kb:
        vl[k] = min(v, sm.get(kb, 0))
def kind(k):
    c = 'singlet' if k[:2] == (0, 0) else 'triplet'
    return c, abs(k[3])
agg = Counter()
for k, v in vl.items():
    agg[kind(k)] += v
for (c, y), v in sorted(agg.items()):
    if v: print(c, 'weight pairs', v, '|Y|', y)
qem = Counter()
for k, v in vl.items():
    if v: qem[str(abs(k[2] / 2 + k[3]))] += v
print('|Q_em| of the pairs', sorted(qem.items()))
