# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
"""S1 cut loop with exact rational effective fields (alib.Blocks), exact centraliser roots, Weyl
orbits of cores, float MILP (as test_b6_no_hypercharge_compatible_with_the_fi_term)."""
import sys, time, pickle
from fractions import Fraction as F
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
import alib, cent2, ys
import test_rigid_vi_three as vt
import test_rigid_vi_nonabelian as vn

BL = {'S1': ((2, 0, 2), (2, 2, 3), (3, 0, 2), (5, 0, 2))}


def groups_of(e):
    P = {}
    from collections import Counter
    P = Counter()
    for q in vt._data()[0]:
        s = (int(vt._ip(q, e.col[0])), int(vt._ip(q, e.col[1])), int(sum(vt._ip(q, w) for w in e.wk)))
        mu = e.tc(q)
        P[(s, mu)] += 1
        P[(tuple(-x for x in s), vt._neg(mu))] -= 1
    return [(s, mu, n) for (s, mu), n in P.items() if n and min(s) >= 0]


def orbit(e, core, lams):
    D = len(e.t)
    gram = [[vt._ip(a, b) for b in e.t] for a in e.t]
    inv = [r[D:] for r in vt._rref([gram[i] + [F(int(i == j)) for j in range(D)] for i in range(D)], 2 * D)[0]]

    def dot(x, y):
        return sum(x[i] * inv[i][j] * y[j] for i in range(D) for j in range(D) if x[i] and y[j])
    key = {(k, mu): i for i, (k, mu, _) in enumerate(e.eff)}
    start = frozenset((e.eff[i][0], e.eff[i][1]) for i in core)
    seen, todo = {start}, [start]
    while todo:
        cur = todo.pop()
        for lam in lams:
            ll = dot(lam, lam)
            img = frozenset((k, tuple(a - 2 * dot(mu, lam) / ll * b for a, b in zip(mu, lam))) for k, mu in cur)
            if img not in seen:
                seen.add(img); todo.append(img)
    return {tuple(sorted(key[x] for x in o)) for o in seen}


name = sys.argv[1]
t0 = time.time()
e = alib.Blocks(BL[name])
D, n = len(e.t), len(e.eff)
hops = [[(r, F(1))] for c in e.col for r in (c, vt._neg(c))] + [e.jp, e.jm]
cc = cent2.centraliser(e, hops)
lams = cent2.simple_roots(cc, D)
print('D', D, 'eff', n, 'centraliser roots', sum(k for k, _ in cc.values()), 'simple', len(lams),
      [vt._root_index()[cc[l][1][0]] for l in lams], round(time.time() - t0), flush=True)
groups = groups_of(e)
kmax = 100.0; M = 2 * kmax ** 0.5 + 2
gram = np.array([[float(vt._ip(a, b)) for b in e.t] for a in e.t])
B = np.linalg.inv(np.linalg.cholesky(gram))
crow = lambda r: B @ np.array([float(x) for x in r])
cores, cuts = [], set()
for it in range(50):
    rows, lo, hi = [], [], []
    nv = D + 2 * n

    def add(u=None, w=None, z=None, lo_=-np.inf, hi_=np.inf):
        r = np.zeros(nv)
        if u is not None: r[:D] = u
        for i, x in (w or {}).items(): r[D + i] = x
        for i, x in (z or {}).items(): r[D + n + i] = x
        rows.append(r); lo.append(lo_); hi.append(hi_)
    for row, rhs in vn._moment_rows(groups, D):
        add(u=crow(row), lo_=float(rhs), hi_=float(rhs))
    for j in range(D):
        add(w={i: float(e.eff[i][1][j]) for i in range(n)}, lo_=-float(e.L[j]), hi_=-float(e.L[j]))
    for i in range(n):
        mu = crow(e.eff[i][1])
        add(u=mu, z={i: M}, hi_=M); add(u=-mu, z={i: M}, hi_=M); add(w={i: 1.0}, z={i: -1e4}, hi_=0.0)
    for lam in lams:
        add(u=crow(lam), lo_=0.0)
    for c in cuts:
        add(z={i: 1.0 for i in c}, hi_=len(c) - 1.0)
    umax = (kmax / 2) ** 0.5
    res = milp(np.r_[np.zeros(D + n), np.ones(n)], constraints=[LinearConstraint(np.array(rows), lo, hi)],
               integrality=np.r_[np.zeros(D + n), np.ones(n)],
               bounds=Bounds(np.r_[np.full(D, -umax), np.zeros(2 * n)], np.r_[np.full(D, umax), np.full(n, np.inf), np.ones(n)]),
               options=dict(time_limit=120))
    if res.status != 0:
        print(it, 'END', res.status, round(time.time() - t0), flush=True); break
    S = [i for i in range(n) if res.x[D + n + i] > 0.5]
    sols, done = ys.ysearch(groups, D, [[*e.eff[i][1], F(0)] for i in S], limit=20000)
    print(it, 'S', len(S), 'Y', len(sols), done, flush=True)
    if sols or not done:
        print('STOP'); break
    core = list(S)
    for k in list(S):
        tr = [x for x in core if x != k]
        s2, d2 = ys.ysearch(groups, D, [[*e.eff[i][1], F(0)] for i in tr], limit=300)
        if not s2 and d2: core = tr
    orb = orbit(e, core, lams)
    print('  core', core, 'orbit', len(orb), flush=True)
    cores.append(tuple(core)); cuts |= orb
print('CORES', cores, 'LAMS-roots', [vt._root_index()[cc[l][1][0]] for l in lams])
pickle.dump((cores, lams), open(f'{alib._S}/s1loop_{name}.pkl', 'wb'))
