# ruff: noqa
import pickle, numpy as np, sympy as sp
from pathlib import Path
from scipy.optimize import linprog
import strings4d.rigid_wilson_lines as W
D = pickle.load(open(Path(__file__).with_name('spectra.pkl'), 'rb'))
d = next(v for k, v in D.items() if k[1] == 'E6 D5 A4 A4')
m = W.model('E6^4', d['u'], d['w'])
_, g1 = W.invariant_data(m); gi = np.array([[float(x) for x in r] for r in g1.inv().tolist()])
R = np.array([[float(x) for x in r] for r in W.root_charges('E6^4', m).tolist()])
Q = np.array([[float(x) for x in q] for q, _, _ in d['fields']])
# E6 roots: component of size 72
adj = np.abs(R @ gi @ R.T) > 1e-9
for s in range(len(R)):
    comp, todo = {s}, [s]
    while todo:
        x = todo.pop()
        for y in np.nonzero(adj[x])[0]:
            if int(y) not in comp: comp.add(int(y)); todo.append(int(y))
    if len(comp) == 72: break
E6 = R[sorted(comp)]
e6ch = np.any(np.abs(Q @ gi @ E6.T) > 1e-9, axis=1)
print('E6-charged fields', e6ch.sum(), 'of', len(Q))
# h in Cartan (22-dim charge coords, pairing q.gi.h): q.gi.h >= 0 all, >= 1 on E6-charged
A = Q @ gi
res = linprog(np.zeros(22), A_ub=np.vstack([-A[~e6ch], -A[e6ch]]), b_ub=np.r_[np.zeros((~e6ch).sum()), -np.ones(e6ch.sum())],
              bounds=[(None, None)] * 22, method='highs')
print('status', res.status)
if res.status == 0:
    h = res.x; v = A @ h
    print('min over all', v.min(), 'min on E6', v[e6ch].min())
    # orthogonal to E6 roots?
    print('h . E6 roots max', np.abs(E6 @ gi @ h).max())
    # distinct charge values along h
    print(sorted(set(np.round(v[e6ch], 4)))[:10])
