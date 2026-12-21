# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
"""Generic hitting enumeration (as hit.py) for any embedding given by: eff list, D, groups,
moment rows, gam = [(root, frozenset of fields it moves)]."""
import sys, time, ys
from collections import Counter
from fractions import Fraction as F
import test_rigid_vi_three as vt

def groups_of(states, shape, tc):
    P = Counter()
    for q in states:
        s, mu = shape(q), tc(q)
        P[(s, mu)] += 1
        P[(tuple(-x for x in s), tuple(-x for x in mu))] -= 1
    return [(s, mu, n) for (s, mu), n in P.items() if n and min(s) >= 0]

def run(eff, D, groups, gam, leafcap=10**7, dfslimit=10**6, log=print, shapes=None, lams=None):
    import chamber
    import test_rigid_vi_nonabelian as vn
    n = len(eff)
    base = [list(r) + [b] for r, b in vn._moment_rows(groups, D)]
    sets = sorted({G for _, G in gam}, key=len)
    if any(not G for G in sets):
        return dict(empty=True), []
    mus = [eff[k][1] for k in range(n)]
    seen = set(); stats = Counter(); sols = []
    def status(R, piv, k):
        v = list(mus[k]); acc = F(0)
        for row, p in zip(R, piv):
            if v[p]:
                f = v[p]; acc += f * row[D]; v = [x - f * y for x, y in zip(v, row[:D])]
        if any(v): return 'free'
        return 'zero' if acc == 0 else 'never'
    def rec(rows):
        R, piv = vt._rref(rows, D + 1)
        if D in piv: return
        key = tuple(map(tuple, R))
        if key in seen: return
        seen.add(key); stats['nodes'] += 1
        if lams and not chamber.meets(R, piv, D, lams):
            stats['pruned'] += 1; return
        st = [status(R, piv, k) for k in range(n)]
        best = None
        for G in sets:
            if any(st[k] == 'zero' for k in G): continue
            cand = [k for k in G if st[k] == 'free']
            if not cand: return
            if best is None or len(cand) < len(best): best = cand
            if len(best) == 1: break
        if best is None:
            stats['leaves'] += 1
            stats['leafdim%d' % (D - len(piv))] += 1
            cs = []
            s, done = ys.ysearch(groups, D, [list(r) for r in R], shapes=shapes, limit=dfslimit, stats=cs)
            stats['dfscalls'] += cs[0]
            if not done:
                stats['incomplete'] += 1; log('DFS LIMIT at leaf dim', D - len(piv))
            sols.extend(s)
            if stats['leaves'] % 20 == 0: log(dict(stats))
            return
        for k in best:
            rec([list(r) for r in R] + [[*mus[k], F(0)]])
    rec(base)
    return dict(stats), sols
