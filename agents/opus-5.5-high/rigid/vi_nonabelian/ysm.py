# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Self-contained exact hypercharge search in t' coordinates (port of survey.hypercharge_search):
Y = sum_k c_k H_k; the charge of a state q is tc(q) . c. Extra linear rows (e.g. mu_i . c = 0 for the
vevs) restrict c. Returns (solutions, status)."""
from collections import Counter, defaultdict
from fractions import Fraction as F

SM = {((1, 0, 1), F(1, 6)): 1, ((0, 1, 0), F(-2, 3)): 1, ((0, 1, 0), F(1, 3)): 1,
      ((0, 0, 1), F(-1, 2)): 1, ((0, 0, 0), F(1)): 1}

def _target():
    T = Counter()
    for (s, y), n in SM.items():
        T[(s, y)] += n
        T[((s[1], s[0], s[2]), -y)] -= n
    return {k: v for k, v in T.items() if v}

TARGET = _target()

def rref(rows, ncols):
    M = [list(r) for r in rows]; piv = []; r = 0
    for c in range(ncols):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        pv = M[r][c]; M[r] = [x / pv for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv.append(c); r += 1
        if r == len(M): break
    return M[:r], piv

def groups_of(states, shape, tc):
    """Net (shape, t'-weight) groups over dominant shapes: states is an iterable of charge vectors."""
    P = Counter()
    for q in states:
        s = shape(q); mu = tc(q)
        P[(s, mu)] += 1; P[(tuple(-x for x in s), tuple(-x for x in mu))] -= 1
    return [(s, mu, n) for (s, mu), n in P.items() if n and min(s) >= 0]

def search(groups, D, rows=(), limit=100000):
    Z = Counter()
    for s, _, n in groups: Z[s] += n
    Z = {k: v for k, v in Z.items() if v}
    ZT = Counter(); T1 = Counter()
    for (s, y), n in TARGET.items(): ZT[s] += n; T1[s] += n * y
    q = Z.get((1, 0, 1), 0)
    if q == 0: return [], 'no (3,2)'
    sign = 1 if q > 0 else -1; nf = abs(q)
    if Z != {k: sign * nf * v for k, v in ZT.items() if v}: return [], 'shape counts'
    base = [list(r) for r in rows]
    for s in set(s for s, _, _ in groups) | set(T1):
        row = [F(0)] * D
        for s2, mu, n in groups:
            if s2 == s: row = [x + n * y for x, y in zip(row, mu)]
        base.append(row + [sign * nf * T1.get(s, 0)])
    R0, piv0 = rref(base, D + 1)
    if D in piv0: return [], 'first moments'
    tvals = defaultdict(set)
    for (s, y) in TARGET: tvals[s].add(y)
    target = {k: sign * nf * v for k, v in TARGET.items()}
    sols = []; seen = set(); calls = [0]

    def normal(mu, R, piv):
        v = list(mu); acc = F(0)
        for row, p in zip(R, piv):
            if v[p] != 0:
                f = v[p]; acc += f * row[D]; v = [x - f * y for x, y in zip(v, row[:D])]
        return tuple(v), acc

    def rec(R, piv):
        calls[0] += 1
        if calls[0] > limit: return
        key = tuple(map(tuple, R))
        if key in seen: return
        seen.add(key)
        merged = Counter()
        for s, mu, n in groups: merged[(s,) + normal(mu, R, piv)] += n
        merged = [(k, n) for k, n in merged.items() if n]
        bys = defaultdict(list)
        for k, n in merged: bys[k[0]].append((k, n))
        best = None
        for (s, res, acc), n in merged:
            partners = [k2 for k2, n2 in bys[s] if (n2 > 0) != (n > 0) and k2 != (s, res, acc)]
            if not any(res):
                if acc in tvals[s] or any(any(k2[1]) for k2 in partners): continue
                return
            opts = [('v', res, acc, t) for t in tvals[s]] + [('p', res, acc, k2) for k2 in partners]
            if best is None or len(opts) < len(best): best = opts
        if best is None:
            if {(k[0], k[2]): n for k, n in merged} == target: sols.append([list(x) for x in R])
            return
        for kind, res, acc, x in best:
            row = list(res) + [x - acc] if kind == 'v' else [a - b for a, b in zip(res, x[1])] + [x[2] - acc]
            RR, pv = rref(R + [row], D + 1)
            if D not in pv: rec(RR, pv)
    rec(R0, piv0)
    st = f'n={nf} sign={sign} calls={calls[0]}' + (' LIMIT' if calls[0] > limit else '')
    return sols, st
