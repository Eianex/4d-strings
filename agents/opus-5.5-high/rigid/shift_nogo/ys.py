# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
"""Exact DFS (port of test_rigid_vi_nonabelian._ysearch) with the target restricted to a set of
shapes (a relaxation: no solution => no full solution)."""
from collections import Counter, defaultdict
from fractions import Fraction as F
import test_rigid_vi_three as vt
import test_rigid_vi_nonabelian as vn

def ysearch(groups, D, rows, shapes=None, limit=10**6, stats=None):
    target0 = vn._target()
    if shapes is not None:
        groups = [g for g in groups if g[0] in shapes]
        target0 = {k: v for k, v in target0.items() if k[0] in shapes}
    Z, ZT, T1 = Counter(), Counter(), Counter()
    for s, _, n in groups:
        Z[s] += n
    for (s, y), n in target0.items():
        ZT[s] += n
        T1[s] += n * y
    q = Z[(1, 0, 1)]
    sign, nf = (1 if q > 0 else -1), abs(q)
    assert {k: v for k, v in Z.items() if v} == {k: sign * nf * v for k, v in ZT.items() if v}
    base = [list(r) for r in rows]
    for s in set(s for s, _, _ in groups) | set(T1):
        row = [F(0)] * D
        for s2, mu, n in groups:
            if s2 == s:
                row = [x + n * y for x, y in zip(row, mu)]
        base.append(row + [sign * nf * T1.get(s, 0)])
    R0, piv0 = vt._rref(base, D + 1)
    if D in piv0:
        return [], True
    tvals = defaultdict(set)
    for s, y in target0:
        tvals[s].add(y)
    target = {k: sign * nf * v for k, v in target0.items()}
    sols, seen, calls = [], set(), [0]

    def normal(mu, R, piv):
        v, acc = list(mu), F(0)
        for row, p in zip(R, piv):
            if v[p]:
                f = v[p]
                acc += f * row[D]
                v = [x - f * y for x, y in zip(v, row[:D])]
        return tuple(v), acc

    def rec(R, piv):
        calls[0] += 1
        key = tuple(map(tuple, R))
        if calls[0] > limit or key in seen:
            return
        seen.add(key)
        merged = Counter()
        for s, mu, n in groups:
            merged[(s, *normal(mu, R, piv))] += n
        merged = [(k, n) for k, n in merged.items() if n]
        bys = defaultdict(list)
        for k, n in merged:
            bys[k[0]].append((k, n))
        best = None
        for (s, res, acc), n in merged:
            partners = [k2 for k2, n2 in bys[s] if (n2 > 0) != (n > 0) and k2 != (s, res, acc)]
            if not any(res):
                if acc in tvals[s] or any(any(k2[1]) for k2 in partners):
                    continue
                return
            opts = [("v", res, acc, t) for t in tvals[s]]
            opts += [("p", res, acc, k2) for k2 in partners]
            if best is None or len(opts) < len(best):
                best = opts
        if best is None:
            if {(k[0], k[2]): n for k, n in merged} == target:
                sols.append(R)
            return
        for kind, res, acc, x in best:
            if kind == "v":
                row = [*res, x - acc]
            else:
                row = [a - b for a, b in zip(res, x[1])] + [x[2] - acc]
            RR, pv = vt._rref(R + [row], D + 1)
            if D not in pv:
                rec(RR, pv)

    rec(R0, piv0)
    if stats is not None:
        stats.append(calls[0])
    return sols, calls[0] <= limit
