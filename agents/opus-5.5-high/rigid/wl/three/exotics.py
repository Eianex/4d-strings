# ruff: noqa
"""Net chiral content of the k_Y = 5/3 vacuum under SU(3) x SU(2) x U(1)_Y x SU(3)_hid, and the
vector-like SM-charged states (exotics) with their hypercharges."""
import pickle
from collections import Counter
from common import *
M, d = load(*THREE[12])
chains, embs = M.embeddings()
e = embs[0, 4]
H_ = pickle.load(open(HERE / 'hl_final.pkl', 'rb'))
Y = pickle.load(open(HERE / 'hl.pkl', 'rb'))['Y']
S = H_['S']
ub = [r for r in M.roots if all(M.ip(r, q) == 0 for q in S)]
facs = M.factors(ub)
hid = next(c for c in facs if len(c) == 6 and e[0] not in c)
hch = M.chain(hid)
lab = lambda q: (M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, Y), M.ip(q, hch[0]), M.ip(q, hch[1]))
raw = Counter(lab(q) for q in M.fields if q not in set(S))
net = {k: raw[k] - raw.get(tuple(-x for x in k), 0) for k in raw}
chi = {k: v for k, v in net.items() if v > 0}
print('net chiral weights (colour a,b, 2T3, Y, hidden a,b):')
hidc = Counter((k[4], k[5]) != (0, 0) for k in chi for _ in range(chi[k]))
print(' total', sum(chi.values()), 'hidden-charged', hidc[True])
print(' SM-charged net:', sorted((tuple(map(str, k)), v) for k, v in chi.items() if k[:3] != (0, 0, 0) or k[3] != 0))
# vector-like SM-charged pairs (by SM weight incl. Y)
sm = Counter((M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, Y)) for q in M.fields)
vl = Counter()
for k, v in sm.items():
    kb = tuple(-x for x in k)
    if (k[:3] != (0, 0, 0) or k[3] != 0) and k > kb:
        vl[k] = min(v, sm.get(kb, 0))
print(' vector-like SM-charged weight pairs', sum(vl.values()))
ys = Counter()
for k, v in vl.items(): ys[k[3] if k[3] >= 0 else -k[3]] += v
print(' by |Y|', sorted((str(a), b) for a, b in ys.items()))
fr_ = Counter(str(abs(k[3]) % Fr(1, 1)) for k in vl for _ in range(vl[k]))
# vector-like multiplets by SM irrep via the multiplet decomposition with Y
import strings4d.rigid_wl_three as T2
from collections import defaultdict
g = defaultdict(Counter)
for q in M.fields:
    g[M.ip(q, Y)][(int(M.ip(q, e[0])), int(M.ip(q, e[1])), int(M.ip(q, e[2])))] += 1
tot = Counter()
for y, w in g.items():
    for rho, m in T2.decompose(w).items():
        tot[rho, y] += m
vlm = Counter()
for (rho, y), m in tot.items():
    c = tot.get((T2.conj(rho), -y), 0)
    if (rho, y) >= (T2.conj(rho), -y) and min(m, c) and (rho != (0, 0, 0) or y != 0):
        vlm[rho, y] = min(m, c) if (rho, y) != (T2.conj(rho), -y) else m // 2
names = {(1, 0, 1): '(3,2)', (1, 0, 0): '(3,1)', (0, 1, 0): '(3b,1)', (0, 0, 1): '(1,2)', (0, 0, 0): '(1,1)', (0, 1, 1): '(3b,2)'}
print('vector-like pairs (irrep, Y): ', sorted(((names.get(r, r), str(y)), m) for (r, y), m in vlm.items()))
