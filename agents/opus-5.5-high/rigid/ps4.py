# ruff: noqa  -- scratch: 15 + 15bar extension of the PS vacuum (session 21)
import sys, pickle, itertools, sympy as sp
from collections import Counter, defaultdict
D = pickle.load(open(sys.argv[1], 'rb')); E = pickle.load(open(sys.argv[2], 'rb'))
fields, gi, pos, vev = D['fields'], D['gi'], D['pos'], D['vev']
roots = set(pos) | {tuple(-x for x in r) for r in pos}
ip = lambda x, y: (sp.Matrix([x]) * gi * sp.Matrix(y))[0]
sub = lambda x, y: tuple(p - q for p, q in zip(x, y))
add = lambda x, y: tuple(p + q for p, q in zip(x, y))
neg = lambda x: tuple(-p for p in x)
PQ = E['PQ']; info = {q: (t, r) for q, t, r, _ in fields}
c = E['out'][0]
w = [x for x in c if x['dim6'] == 15]
plus = [x for x in w if x['pq'] == w[0]['pq']]; minus = [x for x in w if x['pq'] == neg(w[0]['pq'])]
if len(plus) < len(minus): plus, minus = minus, plus
print(len(plus), len(minus))
B0 = sp.Matrix([list(q) for q in vev])
for xp in plus:
    for xm in minus:
        new = [xp['q'], xm['q']]
        V = vev + new
        rd = [(i, j) for i in range(len(V)) for j in range(len(V)) if i != j and sub(V[i], V[j]) in roots]
        M = sp.Matrix([list(q) for q in V])
        K = M.T.nullspace()
        print('pair tw', xp['t'], xm['t'], 'root diffs', rd, 'rank', M.rank(), 'kernel', [list(k.T) for k in K])
# --- the (2,2) pair: F charge test with one relation, unbroken group, chiral content
xp = [x for x in plus if x['t'] == 2][0]; xm = minus[0]
V = vev + [xp['q'], xm['q']]
M = sp.Matrix([list(q) for q in V])
k = M.T.nullspace()[0]; k = k * sp.ilcm(*[sp.fraction(x)[1] for x in k]); print('k', list(k.T))
tw = [info[q][0] for q in V]; hr = [info[q][1] for q in V]; print('vev twists', tw)
src = []
for q, t, r, _ in fields:
    if q in V: continue
    try:
        n0, free = M.T.gauss_jordan_solve(-sp.Matrix(q))
    except ValueError:
        continue
    n0 = n0.subs({s: 0 for s in free})
    # n = n0 + s k ; integral and >= 0
    lo, hi = -sp.oo, sp.oo
    for a_, b_ in zip(n0, k):
        if b_ > 0: lo = max(lo, -a_ / b_)
        elif b_ < 0: hi = min(hi, -a_ / b_)
        elif a_ < 0: lo, hi = 1, 0
    if lo > hi: continue
    for s in range(int(sp.ceiling(lo)) - 1, int(sp.floor(hi)) + 2):
        n = n0 + s * k
        if all(x.is_integer and x >= 0 for x in n):
            deg = sum(n)
            tws = (t + sum(ni * ti for ni, ti in zip(n, tw))) % 6
            h = None
            if deg == 2:
                h = tuple(sp.Rational(x) for x in r)
                for ni, ri in zip(n, hr):
                    h = tuple(a + ni * sp.Rational(b) for a, b in zip(h, ri))
            src.append((deg, t, tws, h, list(n)))
for s_ in sorted(src, key=lambda z: z[0]): print('source', s_)
B = M
gb = B * gi
unb = [r for r in roots if not any(sp.Matrix([r]) * gb.T)]
ub = set(unb); par = {r: r for r in unb}
def find(x):
    while par[x] != x: x = par[x]
    return x
for r in unb:
    for s in unb:
        if add(r, s) in ub: par[find(r)] = find(s)
comps = defaultdict(list)
for r in unb: comps[find(r)].append(r)
print('components', sorted(len(v) for v in comps.values()))
Mn = sp.Matrix.vstack(gb, *[sp.Matrix([r]) * gi for r in pos if r in ub])
u1 = Mn.nullspace(); print('U(1)s', len(u1))
Bi = sp.Matrix([list(q) for q in M.rowspace()]) if False else None
rows = M.rowspace(); Bm = sp.Matrix.vstack(*rows)
mi = (Bm * gi * Bm.T).inv()
proj = lambda q: tuple(sp.Matrix([q]) - (sp.Matrix([q]) * gi * Bm.T) * mi * Bm)
P2 = Counter(proj(q) for q, *_ in fields)
ch = {q: n - P2.get(neg(q), 0) for q, n in P2.items()}; ch = {q: n for q, n in ch.items() if n > 0}
print('net chiral weights', sum(ch.values()))
for v in u1:
    print(' U1 on chiral', Counter((sp.Matrix([q]) * gi * v)[0] for q in ch))
e, yv = E['res'][0]
print('Y on chiral', Counter(ip(q, yv) for q in ch))
print('Y unbroken?', [ip(yv, r) for r in []], all((sp.Matrix([yv]).T * gi * sp.Matrix(q))[0] == 0 for q in V))
