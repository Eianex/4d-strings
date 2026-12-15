# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
"""MILP + exact cuts with the hitting constraints imposed a priori.
Variables: u (Y in orthonormal t' coords, |u_k| <= sqrt(kmax/2)), w_i >= 0, z_i binary.
z_i = 1 forces <mu_i, Y> = 0; w_i > 0 needs z_i = 1; sum w mu = -L; first moments; Weyl chamber;
for every H-charged root X outside H: sum_{g in Gamma_X} z_g >= 1.
Loop: proposal S = {z = 1}; exact DFS on null(mu_S): no Y -> deletion-filter core, cut;
Y found -> report it (all X are hit by S), stop."""
import sys, time
import numpy as np
from fractions import Fraction as F
from scipy.optimize import Bounds, LinearConstraint, milp
import test_rigid_vi_three as vt
import test_rigid_vi_nonabelian as vn
import ys
FILTER = False


def run(eff, D, groups, gam, L, lams, tgram, kmax=100.0, maxit=500, tl=300, log=print,
        fi=True, covers=(), orbit=None):
    n = len(eff)
    M = 2 * kmax ** 0.5 + 2
    gram = np.array([[float(x) for x in r] for r in tgram])
    B = np.linalg.inv(np.linalg.cholesky(gram))

    def crow(r):
        return B @ np.array([float(x) for x in r])

    nv = D + 2 * n
    rows, lo, hi = [], [], []

    def add(u=None, w=None, z=None, lo_=-np.inf, hi_=np.inf):
        r = np.zeros(nv)
        if u is not None:
            r[:D] = u
        for i, x in (w or {}).items():
            r[D + i] = x
        for i, x in (z or {}).items():
            r[D + n + i] = x
        rows.append(r); lo.append(lo_); hi.append(hi_)

    for row, rhs in vn._moment_rows(groups, D):
        add(u=crow(row), lo_=float(rhs), hi_=float(rhs))
    if fi:
        for j in range(D):
            add(w={i: float(eff[i][1][j]) for i in range(n) if eff[i][1][j]},
                lo_=-float(L[j]), hi_=-float(L[j]))
    for i in range(n):
        mu = crow(eff[i][1])
        add(u=mu, z={i: M}, hi_=M)
        add(u=-mu, z={i: M}, hi_=M)
        add(w={i: 1.0}, z={i: -1e4}, hi_=0.0)
    for lam in lams:
        add(u=crow(lam), lo_=0.0)
    for G in {frozenset(G) for G in gam}:
        add(z={i: 1.0 for i in G}, lo_=1.0)
    for N in covers:
        add(z={i: 1.0 for i in range(n) if i not in N}, lo_=1.0)
    umax = (kmax / 2) ** 0.5
    cuts = []
    for it in range(maxit):
        t0 = time.time()
        A = list(rows); l2 = list(lo); h2 = list(hi)
        for c in cuts:
            r = np.zeros(nv)
            for i in c:
                r[D + n + i] = 1
            A.append(r); l2.append(-np.inf); h2.append(len(c) - 1.0)
        res = milp(np.r_[np.zeros(D + n), np.ones(n)],
                   constraints=[LinearConstraint(np.array(A), l2, h2)],
                   integrality=np.r_[np.zeros(D + n), np.ones(n)],
                   bounds=Bounds(np.r_[np.full(D, -umax), np.zeros(2 * n)],
                                 np.r_[np.full(D, umax), np.full(n, np.inf), np.ones(n)]),
                   options=dict(time_limit=tl))
        if res.status != 0 or res.x is None:
            log(f'{it} END status {res.status} {res.message[:60]} {time.time()-t0:.1f}s cuts {len(cuts)}')
            return 'end', res.status, cuts, None
        S = tuple(i for i in range(n) if res.x[D + n + i] > 0.5)
        rws = [[*eff[i][1], F(0)] for i in S]
        sols, done = ys.ysearch(groups, D, rws, limit=200000)
        log(f'{it} |S|={len(S)} Y={len(sols)} done={done} {time.time()-t0:.1f}s')
        if sols:
            return 'found', S, cuts, sols
        if not done:
            return 'dfs-limit', S, cuts, None
        core = list(S)
        if done and FILTER:
            for k in list(S):
                trial = [x for x in core if x != k]
                s2, d2 = ys.ysearch(groups, D, [[*eff[i][1], F(0)] for i in trial], limit=300)
                if not s2 and d2:
                    core = trial
        log(f'   core {len(core)} {tuple(core)}')
        new = orbit(core) if orbit else {tuple(core)}
        cuts.extend(sorted(new))
        log(f'   orbit {len(new)} total cuts {len(cuts)}')
    return 'maxit', None, cuts, None
