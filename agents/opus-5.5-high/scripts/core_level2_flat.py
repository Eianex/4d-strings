# ruff: noqa: E501
r"""CORE-15, point 2: is D = 0 with F = 0 at cubic order possible, keeping chosen values on?  (R10980-R10999)

An integer programme over the neutral fields (weight by weight).  Sufficient conditions, monomial by monomial:
  D: sum c p = - sum of all p for the 22 Cartan charges, and no two values of the same right-moving state whose left charges differ by a gauge root (off-diagonal D);
  F: for every cubic term, at most one of any two values whose product is some F_x.
A solution is an existence statement at cubic order only.  No solution means: none monomial by monomial."""
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def programme(S, M, neutral, cu, need=(), charged_ok=True, most=True, fixed_off=(), limit=60):
    """need: lists of fields of which at least one must be on, or tuples ("all", fields).  Returns the fields on and their |v|^2, or None."""
    at = {x: i for i, x in enumerate(neutral)}
    P, T, n = M.P[neutral], M.P.sum(0), len(neutral)
    U = np.linalg.svd(M.P, full_matrices=False)
    U = U[2][U[1] > 1e-6]
    bad = set()
    for t in cu:
        for a, b in ((t[0], t[1]), (t[0], t[2]), (t[1], t[2])):
            if a in at and b in at:
                bad.add((min(at[a], at[b]), max(at[a], at[b])))
    nf = len(bad)
    R = {tuple(np.round(36 * r).astype(int)) for r in S.roots()}
    kh = np.round(np.c_[M.k, M.h][neutral] * 72).astype(int)
    for i in range(n):
        for j in range(i + 1, n):
            if (kh[i] == kh[j]).all() and tuple(np.round(36 * (P[i] - P[j])).astype(int)) in R:
                bad.add((i, j))
    big, small = 50., .05
    rows, lo, hi = [], [], []
    def add(r, a, b):
        rows.append(r)
        lo.append(a)
        hi.append(b)
    for u in U:
        add(dict(enumerate(P @ u)), -T @ u, -T @ u)
    for i in range(n):
        add({i: 1, n + i: -big}, -np.inf, 0)
        add({i: 1, n + i: -small}, 0, np.inf)
    for i, j in bad:
        add({n + i: 1, n + j: 1} if i != j else {n + i: 1}, 0, 1 if i != j else 0)
    for q in need:
        if q[0] == "all":
            for x in q[1]:
                add({n + at[x]: 1}, 1, 1)
        else:
            add({n + at[x]: 1 for x in q}, 1, np.inf)
    for x in fixed_off:
        if x in at:
            add({n + at[x]: 1}, 0, 0)
    r, c, v = zip(*[(k, i, x) for k, q in enumerate(rows) for i, x in q.items()], strict=True)
    A = coo_matrix((v, (r, c)), shape=(len(rows), 2 * n)).tocsr()
    z = milp(np.r_[np.zeros(n), (-1 if most else 1) * np.ones(n)], constraints=LinearConstraint(A, lo, hi), integrality=np.r_[np.zeros(n), np.ones(n)],
             bounds=Bounds(np.zeros(2 * n), np.r_[np.full(n, big), np.ones(n)]), options={"time_limit": limit})
    if z.x is None:
        return z.status, None, nf, len(bad)
    on = [i for i in range(n) if z.x[n + i] > .5]
    return [neutral[i] for i in on], z.x[on], nf, len(bad)
