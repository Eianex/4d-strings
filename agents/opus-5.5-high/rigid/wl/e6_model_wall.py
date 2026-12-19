# ruff: noqa  (scratch analysis)
"""The 4-family E6 Wilson-line model (E6^4 background, shift _E6_SHIFT): for every regular SU(3) x SU(2)
in E6 and every hypercharge Y in the E6 Cartan that turns each net 27 into one SM family + vector-like
pairs: the SM-singlet Y = 0 candidates among ALL massless field weights, the E6 roots orthogonal to
all of them ("all"), and those orthogonal to the candidates that survive the D-terms (no FI term in
this model: D_h = sum |c|^2 <h, c> = 0 for every Cartan h; LP over w >= 0) ("D")."""
import itertools, pickle, sys
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.optimize import linprog
import strings4d.rigid_wilson_lines as W

here = Path(__file__).parent
D = pickle.load(open(here / 'spectra.pkl', 'rb'))
key = next(k for k in D if k[0] == 'E6^4' and k[1] == 'E6 D5 A4 A4')
d = D[key]
m = W.model('E6^4', d['u'], d['w'])
_, g1 = W.invariant_data(m)
gi = g1.inv()
gif = np.array([[float(x) for x in r] for r in gi.tolist()])
rq = W.root_charges('E6^4', m)
R = np.array([[float(x) for x in r] for r in rq.tolist()])
adj = np.abs(R @ gif @ R.T) > 1e-9
# E6 component
for s in range(len(R)):
    comp, todo = {s}, [s]
    while todo:
        x = todo.pop()
        for y in np.nonzero(adj[x])[0]:
            if int(y) not in comp: comp.add(int(y)); todo.append(int(y))
    if len(comp) == 72: break
E6 = sorted(comp)
E6r = [rq.row(i) for i in E6]
fields = d['fields']
Qs = [sp.Matrix([q]) for q, _, _ in fields]
Qf = np.array([[float(x) for x in q] for q, _, _ in fields])
ip = lambda a, b: (a * gi * b.T)[0]
pos = [r for r in E6r if float((r * gi * sp.Matrix([list(range(1, 23))]).T)[0]) > 0]
al, be = next((a, b) for a, b in itertools.combinations(pos, 2) if ip(a, b) == -1)
weaks = [g for g in pos if ip(g, al) == 0 and ip(g, be) == 0]
E6span = sp.Matrix.vstack(*E6r)  # rows in charge coords (as covectors); Y as a charge-space vector
print('E6 roots', len(E6r), 'weak choices', len(weaks), 'fields', len(fields))
good = {(True, True, F(1, 6)): 6, (False, True, F(-1, 2)): 4, (False, True, F(1, 2)): 2,
        (False, False, F(1)): 1, (False, False, F(0)): 2, (True, False, F(-2, 3)): 3,
        (True, False, F(1, 3)): 6, (True, False, F(-1, 3)): 3}
# one net 27: E6-charged weights of twist 1
lab = lambda q, g: (int(ip(q, al)), int(ip(q, be)), int(ip(q, g)))
res = Counter()
for g in weaks:
    # Y = sum c_i r_i over E6 roots (charge coords) orthogonal (via gi) to al, be, g
    A = sp.Matrix([[ip(r, x) for r in E6r] for x in (al, be, g)])
    ns = A.nullspace()
    Ybasis = []
    for n in ns:
        y = sum((n[i] * E6r[i] for i in range(len(E6r))), sp.zeros(1, 22))
        if any(y) and sp.Matrix.vstack(*(Ybasis + [y])).rank() > len(Ybasis):
            Ybasis.append(y)
    assert len(Ybasis) == 3
    # the 27 of one field: take one E6-charged t=1 field and its E6 multiplet = fields differing by E6 roots
    e6q = [i for i, (q, t, _) in enumerate(fields) if any(ip(Qs[i], r) for r in E6r)]
    # family states: SM labels + X values over all E6-charged fields; count per field group by non-E6 part
    cs = sp.symbols('c0:3')
    Xs = {i: [ip(Qs[i], y) for y in Ybasis] for i in e6q}
    labs = {i: lab(Qs[i], g) for i in e6q}
    q32 = [i for i in e6q if labs[i][2] != 0 and labs[i][:2] != (0, 0)]
    if not q32:
        continue
    sols = []
    for sgn in (1, -1):
        eqs = [sum(c * x for c, x in zip(cs, Xs[i])) - sgn * sp.Rational(1, 6) for i in q32]
        so = sp.solve(eqs, cs, dict=True)
        if so: sols.append((sgn, so[0]))
    for sgn, so in sols:
        free = [c for c in cs if c not in so]
        for vals in itertools.product([sp.Rational(k, 6) for k in range(-12, 13)], repeat=len(free)):
            sub = dict(zip(free, vals))
            cv = [sp.nsimplify(sp.sympify(so.get(c, c)).subs(sub)) for c in cs]
            Y = sum((cv[k] * Ybasis[k] for k in range(3)), sp.zeros(1, 22)) * sgn
            Yf = np.array([float(x) for x in Y])
            yall = Qf @ gif @ Yf
            yv = {i: F(round(yall[i] * 72), 72) for i in e6q}
            # simple test: the multiset over all E6 fields of (coloured, doublet, Y) must be a multiple of good
            cnt = Counter()
            for i in e6q:
                cnt[(labs[i][:2] != (0, 0), labs[i][2] != 0, yv[i])] += 1
            k = len(e6q) // 27
            if dict(cnt) != {kk: v * k for kk, v in good.items()}:
                continue
            # candidates: all field weights that are SM singlets with Y = 0
            lab3 = np.rint(Qf @ gif @ np.array([[float(x) for x in v] for v in (al, be, g)]).T)
            cand = [i for i in range(len(fields)) if not lab3[i].any() and abs(yall[i]) < 1e-9]
            C = Qf[cand]
            n = len(cand)
            M = (C @ gif).T  # 22 x n : Cartan components
            lp = linprog(np.r_[np.zeros(n), -np.ones(n)], A_ub=np.hstack([-np.eye(n), np.eye(n)]),
                         b_ub=np.zeros(n), A_eq=np.hstack([M, np.zeros_like(M)]), b_eq=np.zeros(22),
                         bounds=[(0, 1e4)] * n + [(0, 1)] * n, method='highs')
            alive = [cand[j] for j in range(n) if lp.x[n + j] > 0.5]
            E6f = R[E6]
            def unb(idx):
                return int(np.all(np.abs(E6f @ gif @ Qf[idx].T) < 1e-9, axis=1).sum()) if idx else 72
            res[(len(cand), unb(cand), len(alive), unb(alive))] += 1
            print('weak', E6r.index(g) if g in E6r else -1, 'Y', [str(x) for x in cv], 'cand', len(cand),
                  'E6 roots unbroken: all', unb(cand), 'D', unb(alive), flush=True)
print(res)
