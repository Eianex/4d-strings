# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
"""Unified exact search: Y in t' (coordinates c) such that
 (a) the net chiral content is exactly n SM families (+ vector-like pairs): the depth-first logic of
     test_rigid_vi_nonabelian._ysearch (each net (shape, weight) group takes an SM value of its shape
     or cancels against an opposite-sign group of the same shape);
 (b) for every root X in `gam` (H-charged generator outside H) some field of Gamma_X is Y-neutral;
 (c) optionally Y in a closed Weyl chamber of the centraliser (lams), pruned with exact Farkas
     certificates.
Branches on the disjunction with fewest live options. Returns (solutions as rref systems, stats)."""
from collections import Counter, defaultdict
from fractions import Fraction as F

import test_rigid_vi_three as vt
import test_rigid_vi_nonabelian as vn


def search(groups, D, mus, gam, lams=None, rows=(), limit=10**7, log=None):
    import chamber
    target0 = vn._target()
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
    tvals = defaultdict(set)
    for s, y in target0:
        tvals[s].add(y)
    target = {k: sign * nf * v for k, v in target0.items()}
    sets = sorted({G for G in gam}, key=len)
    stats = Counter()
    sols, seen = [], set()

    def normal(mu, R, piv):
        v, acc = list(mu), F(0)
        for row, p in zip(R, piv):
            if v[p]:
                f = v[p]
                acc += f * row[D]
                v = [x - f * y for x, y in zip(v, row[:D])]
        return tuple(v), acc

    def rec(rows_):
        R, piv = vt._rref(rows_, D + 1)
        if D in piv:
            return
        key = tuple(map(tuple, R))
        if key in seen:
            return
        seen.add(key)
        stats['nodes'] += 1
        if stats['nodes'] > limit:
            stats['limit'] += 1
            return
        if log and stats['nodes'] % 2000 == 0:
            log(dict(stats))
        if lams and not chamber.meets(R, piv, D, lams):
            stats['pruned'] += 1
            return
        # (b) hitting
        nm = [normal(m, R, piv) for m in mus]
        best_h = None
        for G in sets:
            if any(not any(nm[k][0]) and nm[k][1] == 0 for k in G):
                continue
            cand = [k for k in G if any(nm[k][0])]
            if not cand:
                stats['dead_hit'] += 1
                return
            if best_h is None or len(cand) < len(best_h):
                best_h = cand
        # (a) families
        merged = Counter()
        for s, mu, n in groups:
            merged[(s, *normal(mu, R, piv))] += n
        merged = [(k, n) for k, n in merged.items() if n]
        bys = defaultdict(list)
        for k, n in merged:
            bys[k[0]].append((k, n))
        best_f = None
        for (s, res, acc), n in merged:
            partners = [k2 for k2, n2 in bys[s] if (n2 > 0) != (n > 0) and k2 != (s, res, acc)]
            if not any(res):
                if acc in tvals[s] or any(any(k2[1]) for k2 in partners):
                    continue
                stats['dead_fam'] += 1
                return
            opts = [[*res, t - acc] for t in tvals[s]]
            opts += [[a - b for a, b in zip(res, k2[1])] + [k2[2] - acc] for k2 in partners]
            if best_f is None or len(opts) < len(best_f):
                best_f = opts
        if best_f is None:
            if {(k[0], k[2]): n for k, n in merged} != target:
                stats['dead_leaf'] += 1
                return
            if best_h is None:
                sols.append(R)
                stats['solutions'] += 1
                return
        if best_h is not None and (best_f is None or len(best_h) <= len(best_f)):
            for k in best_h:
                rec(R + [[*mus[k], F(0)]])
        else:
            for row in best_f:
                rec(R + [row])

    rec(base)
    return sols, dict(stats)
