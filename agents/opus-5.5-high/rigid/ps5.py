# ruff: noqa  -- scratch: obstruction checks and the generalized-hypercharge loophole (session 21)
import sys, pickle, itertools, sympy as sp
from collections import Counter, defaultdict
D = pickle.load(open(sys.argv[1], 'rb')); E = pickle.load(open(sys.argv[2], 'rb'))
fields, gi, pos, vev = D['fields'], D['gi'], D['pos'], D['vev']
ip = lambda x, y: (sp.Matrix([x]) * gi * sp.Matrix(y))[0]
sub = lambda x, y: tuple(p - q for p, q in zip(x, y))
neg = lambda x: tuple(-p for p in x)
PQ, s6, su2, mus = E['PQ'], E['s6'], E['su2'], E['mus']
B = sp.Matrix([list(q) for q in vev])
ub = set(E['unb'])
Mn = sp.Matrix.vstack(B * gi, *[sp.Matrix([r]) * gi for r in pos if r in ub])
X = [gi * v for v in Mn.nullspace()]
c3 = [sub(mus[i], mus[j]) for i in (0, 1, 2) for j in (0, 1, 2) if i != j]
c2 = [sub(mus[3], mus[4])]
su4 = [sub(mus[i], mus[j]) for i in (0, 1, 2, 5) for j in (0, 1, 2, 5) if i != j]
for ie in (0, 1):
    e, yv = E['res'][ie]
    eo = [x for x in su2 if x != e][0]
    S = [(q, t) for q, t, r, n in fields if q not in vev and not any(ip(q, x) for x in c3 + c2)]
    # obstruction check: Y=0 and T3R=0 => neutral under SU(4) roots and e
    for q, t in S:
        if ip(q, yv) == 0 and ip(q, e) == 0:
            assert not any(ip(q, x) for x in su4)
    tab = Counter()
    for q, t in S:
        T3 = ip(q, e) / 2
        if T3 == 0: continue
        BL = 2 * (ip(q, yv) - T3)
        xs = tuple((sp.Matrix([q]) * v)[0] for v in X)
        tab[(T3, BL, ip(q, eo) / 2, xs, t)] += 1
    print('SU2R', ie)
    for k, n in sorted(tab.items(), key=str): print('  T3R,B-L,T3o,X,t', k, n)
print('--- all SU(3)xSU(2)_L singlets with B-L != 0 (SU2R choice 0)')
e, yv = E['res'][0]
tab = Counter()
for q, t, r, n in fields:
    if q in vev or any(ip(q, x) for x in c3 + c2): continue
    T3 = ip(q, e) / 2; BL = 2 * (ip(q, yv) - T3)
    if BL == 0: continue
    xs = tuple((sp.Matrix([q]) * v)[0] for v in X)
    tab[(BL, T3, xs, t)] += 1
for k, n in sorted(tab.items(), key=str): print(' B-L,T3R,X,t', k, n)
