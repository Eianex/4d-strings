# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
"""Does the affine space {c : R c = rhs} (rref rows, last entry rhs) meet the cone {lam_i . c >= 0}?
Float LP; an 'empty' answer is certified by an exact Farkas vector (else we answer 'maybe')."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
import test_rigid_vi_three as vt

def param(R, piv, D):
    c0 = [F(0)] * D
    for row, p in zip(R, piv):
        c0[p] = row[D]
    free = [j for j in range(D) if j not in piv]
    N = []
    for f in free:
        v = [F(0)] * D; v[f] = F(1)
        for row, p in zip(R, piv):
            v[p] = -row[f]
        N.append(v)
    return c0, N

def meets(R, piv, D, lams):
    c0, N = param(R, piv, D)
    M = [[sum(l[k] * v[k] for k in range(D)) for v in N] for l in lams]   # M t >= b
    b = [-sum(l[k] * c0[k] for k in range(D)) for l in lams]
    m = len(lams)
    if not N:
        return all(x <= 0 for x in b)
    # Farkas: y >= 0, M^T y = 0, b^T y = 1  feasible  <=>  empty
    A = np.array([[float(M[i][j]) for i in range(m)] for j in range(len(N))] + [[float(x) for x in b]])
    rhs = np.r_[np.zeros(len(N)), 1.0]
    r = linprog(np.ones(m), A_eq=A, b_eq=rhs, bounds=[(0, None)] * m, method='highs')
    if r.status != 0:
        return True
    J = [i for i in range(m) if r.x[i] > 1e-9]
    rows = [[M[i][j] for i in J] + [F(0)] for j in range(len(N))] + [[b[i] for i in J] + [F(1)]]
    RR, pv = vt._rref(rows, len(J) + 1)
    if len(J) in pv or len(pv) < len(J):
        return True  # no unique exact certificate: do not prune
    y = [F(0)] * len(J)
    for row, p in zip(RR, pv):
        y[p] = row[-1]
    if all(x >= 0 for x in y):
        assert all(sum(y[a] * M[i][j] for a, i in enumerate(J)) == 0 for j in range(len(N)))
        assert sum(y[a] * b[i] for a, i in enumerate(J)) == 1
        return False
    return True
