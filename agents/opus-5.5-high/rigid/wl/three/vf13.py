# ruff: noqa  (scratch)
"""Exact check of the model-13 SM-compatible vacua (A8 A5 A5, anomalous U(1)) found by pipeline.py:
3 families for Y, exact D-flat weights with the FI term on the F-MILP support, stabiliser, no
cubic source among the candidates, and the net chiral content under the unbroken group."""
import pickle, sys
from collections import Counter
import numpy as np
from scipy.optimize import linprog
from common import *

mi = int(sys.argv[1]) if len(sys.argv) > 1 else 13
M, d = load(*THREE[mi])
recs = pickle.load(open(HERE / f'pipe_{mi}_K2.pkl', 'rb'))
_, embs = M.embeddings()
L = tuple(sum(q[i] for q in M.fields) for i in range(22))
import sympy as sp
out = []
for r in recs:
    if r.get('fmilp') != 0:
        continue
    e = embs[r['emb']]
    Y, S = r['Y'], r['Fsupport']
    print('== emb', r['emb'], 'free', r['free'], 'k_Y', r['kY'], 'support', len(S))
    # 3 families (weights): net SM weights vs target
    lab = lambda q: (M.ip(q, e[0]), M.ip(q, e[1]), M.ip(q, e[2]), M.ip(q, Y))
    raw = Counter(lab(q) for q in M.fields)
    net = Counter({k: raw[k] - raw.get(tuple(-x for x in k), 0) for k in raw})
    net = Counter({k: v for k, v in net.items() if v > 0})
    print('  net chiral SM weights', sum(net.values()), 'distinct', len(net), 'mult', sorted(set(net.values())))
    print('  Y values', sorted(set(str(k[3]) for k in net)))
    # exact D-flatness with FI: sum w_c c = -L (as gvec), w > 0
    G = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in M.gvec(c)] for c in S]).T
    b = -sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in M.gvec(L)])
    sol, params = G.gauss_jordan_solve(b)
    n = len(S)
    # float LP for an interior point in the parameters, then round
    P = list(params)
    w0 = sol.subs({p: 0 for p in P})
    A = np.array([[float(sol[i].diff(p)) for p in P] for i in range(n)]) if P else np.zeros((n, 0))
    c0 = np.array([float(x) for x in w0])
    if P:
        lp = linprog(np.r_[np.zeros(len(P)), -1.0], A_ub=np.hstack([-A, np.ones((n, 1))]), b_ub=c0,
                     bounds=[(None, None)] * len(P) + [(None, 1)], method='highs')
        t = [sp.Rational(round(x * 64), 64) for x in lp.x[:-1]]
        print('  LP margin', lp.x[-1])
    else:
        t = []
    w = sol.subs(dict(zip(P, t)))
    assert G * w == b
    print('  exact D-flat with FI: min w', min(w), 'all >0', all(x > 0 for x in w), 'kernel dim', len(P))
    st = T.stabiliser(M, e, S)
    print('  stabiliser', st, 'Y-neutral', all(M.ip(q, Y) == 0 for q in S))
    roots_conf = [(i, j) for i in range(n) for j in range(i + 1, n)
                  if tuple(x - y for x, y in zip(S[i], S[j])) in set(M.roots)]
    print('  root-conflicts', len(roots_conf))
    ub = [r for r in M.roots if all(M.ip(r, q) == 0 for q in S)]
    print('  unbroken roots', len(ub), 'factors', sorted(len(c) for c in M.factors(ub)))
    out.append((r, net, S, w))
pickle.dump(out, open(HERE / f'vf{mi}.pkl', 'wb'))
