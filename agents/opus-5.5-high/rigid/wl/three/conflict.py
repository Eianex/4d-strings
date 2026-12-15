# ruff: noqa
"""Search a conflict-free (no two vev weights of one field differ by a root) D-flat support with
stabiliser SU(3) x SU(2) x SU(3)_hid x U(1)_Y among the 95 candidates."""
import pickle, random
from collections import Counter
from common import *
M, d = load(*THREE[12])
chains, embs = M.embeddings()
e = embs[0, 4]
D_ = pickle.load(open(HERE / 'sm12.pkl', 'rb'))
C, tw = D_['C'], D_['tw']
rs = set(M.roots)
lab = {q: tw[q] for q in C}
print('multiple realisations', sum(len(v) > 1 for v in lab.values()))
def conflict(a, b):
    return tuple(x - y for x, y in zip(a, b)) in rs and set(lab[a]) & set(lab[b])
conf = {i: set() for i in range(len(C))}
for i in range(len(C)):
    for j in range(len(C)):
        if i != j and conflict(C[i], C[j]): conf[i].add(j)
print('same-(t,r) root conflicts', sum(len(v) for v in conf.values()) // 2)
target = (6, 2, 1, (2, 6, 6))
best = None
rng = random.Random(1)
for trial in range(400):
    order = list(range(len(C))); rng.shuffle(order)
    S = []
    for i in order:
        if not conf[i] & set(S): S.append(i)
    ok, alive, h = T.d_flat_support(M, [C[i] for i in S], None)
    st = T.stabiliser(M, e, alive) if ok and alive else None
    if st == target:
        idx = [C.index(a) for a in alive]
        if best is None or len(idx) < len(best):
            best = idx
            print('trial', trial, 'support', len(S), 'alive', len(alive), st, flush=True)
pickle.dump(best, open(HERE / 'sm12_support.pkl', 'wb'))
