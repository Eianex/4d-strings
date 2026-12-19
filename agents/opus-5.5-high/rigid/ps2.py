# ruff: noqa  -- scratch: PS -> SM second stage (session 21)
import sys, pickle, itertools, sympy as sp
from collections import Counter, defaultdict
D = pickle.load(open(sys.argv[1], 'rb'))
fields, gi, pos, vev = D['fields'], D['gi'], D['pos'], D['vev']
roots = set(pos) | {tuple(-x for x in r) for r in pos}
ip = lambda x, y: (sp.Matrix([x]) * gi * sp.Matrix(y))[0]
sub = lambda x, y: tuple(p - q for p, q in zip(x, y))
add = lambda x, y: tuple(p + q for p, q in zip(x, y))
neg = lambda x: tuple(-p for p in x)
B = sp.Matrix([list(q) for q in vev])
unb = [r for r in roots if not any(sp.Matrix([r]) * gi * B.T)]
ub = set(unb); par = {r: r for r in unb}
def find(x):
    while par[x] != x: x = par[x]
    return x
for r in unb:
    for s in unb:
        if add(r, s) in ub: par[find(r)] = find(s)
comps = defaultdict(list)
for r in unb: comps[find(r)].append(r)
mi = (B * gi * B.T).inv()
proj = lambda q: tuple(sp.Matrix([q]) - (sp.Matrix([q]) * gi * B.T) * mi * B)
PQ = {q: proj(q) for q, *_ in fields}
P = Counter(PQ.values())
chiral = {q: n - P.get(neg(q), 0) for q, n in P.items()}
chiral = {q: n for q, n in chiral.items() if n > 0}
s6 = next(c for c in comps.values() if len(c) == 30 and any(ip(q, r) for q in chiral for r in c))
h6 = next(c for c in comps.values() if len(c) == 30 and c is not s6)
su2 = [c[0] for c in comps.values() if len(c) == 1]
su2 = [x for x in su2 if x > neg(x)]
s6set = set(s6)
q0 = next(q for q in chiral if all(ip(q, e) != 0 for e in su2)
          and sum(1 for y in chiral if sub(y, q) in s6set) == 5)
mus = [q0] + [y for y in chiral if sub(y, q0) in s6set]
basis = sp.Matrix.hstack(*[sp.Matrix(x) for x in s6]).columnspace()[:5]
lam = sp.symbols('l0:6')
colour, pair, lep = (0, 1, 2), (3, 4), 5
res = {}
for ie, e in enumerate(su2):
    y = [sp.Rational(1, 6)] * 3 + [0, 0, sp.Rational(-1, 2)]
    v = sum((x * b for x, b in zip(lam[:5], basis)), sp.zeros(22, 1)) + lam[5] * sp.Matrix(e)
    eqs = [ip(mus[i], v) - ip(mus[0], v) - (y[i] - y[0]) for i in range(1, 6)]
    eqs += [ip(e, v) - 1, ip(mus[0], v) - y[0] - sp.sign(ip(mus[0], e)) / 2]
    sol = sp.solve(eqs, lam, dict=True)
    if not sol: print('SU2', ie, 'no Y'); continue
    yv = tuple(v.subs(sol[0]).subs({x: 0 for x in lam}))
    res[ie] = (e, yv)
print('SU(2)_R options', list(res))
c3 = [sub(mus[i], mus[j]) for i in colour for j in colour if i != j]
c2 = [sub(mus[3], mus[4]), sub(mus[4], mus[3])]
assert all(r in s6set for r in c3 + c2)
out = {}
for ie, (e, yv) in res.items():
    eo = [x for x in su2 if x != e][0]
    cands = []
    for q, t, r, n in fields:
        if q in vev: continue
        if any(ip(q, x) for x in c3 + c2) or ip(q, yv): continue
        pq = PQ[q]
        if not any(pq): continue
        # classify by s6 weight
        w6 = tuple(ip(pq, mus[i] if False else x) for x in [sub(mus[i], mus[0]) for i in range(1, 6)])
        rep_s6 = sum(1 for x in s6 if add(pq, x) in P or False)
        cands.append(dict(q=q, t=t, r=r, pq=pq, T3R=ip(q, e) / 2, Tother=ip(q, eo) / 2,
                          hid=any(ip(q, x) for x in h6),
                          s6=any(ip(q, x) for x in s6), BL=None))
    out[ie] = cands
    print('== SU(2)_R =', ie, 'candidates', len(cands))
    for c in cands:
        # size of the unbroken-group orbit of its projected weight among P, and SU(6) orbit
        o6, todo = {c['pq']}, [c['pq']]
        while todo:
            x = todo.pop()
            for rr in s6:
                yy = add(x, rr)
                if yy in P and yy not in o6: o6.add(yy); todo.append(yy)
        c['dim6'] = len(o6)
        c['vl'] = P.get(neg(c['pq']), 0)
        c['chiral'] = chiral.get(c['pq'], 0) - chiral.get(neg(c['pq']), 0)
        print(' t', c['t'], 'r', c['r'], 'dim6', c['dim6'], 'T3R', c['T3R'], 'Toth', c['Tother'],
              'hid', c['hid'], 'mult', P[c['pq']], 'conj mult', c['vl'])
pickle.dump(dict(out=out, res=res, mus=mus, s6=s6, h6=h6, su2=su2, unb=unb, chiral=chiral,
                 PQ=PQ, comps=dict(comps)), open(sys.argv[2], 'wb'))
