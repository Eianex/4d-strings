# ruff: noqa  -- exploratory scratch script: classify the F-safe supports of vi_seedscan.py (notes 7.7)
import sys, pickle
sys.path.insert(0, 'tests')
import sympy as sp
from fractions import Fraction as Fr
from collections import Counter
import test_rigid_class_vi_sm as T
qs, info, gi, roots, verts = T._model()
G = sp.Matrix([[sp.Rational(str(x)) for x in row] for row in gi])
seen = {}
for s in (7, 8, 9, 10):
    for r in pickle.load(open(f'seed{s}.pkl', 'rb')):
        seen.setdefault(r['sup'], (s, r))
print('unique F-safe', len(seen))
types = Counter()
for sup, (s, r) in seen.items():
    vev = [qs[i] for i in sup]
    B = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q] for q in vev])
    mi = (B * G * B.T).inv()
    def pr(q):
        v = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q]])
        return tuple(Fr(str(x)) for x in (v - (v * G * B.T) * mi * B))
    P = Counter(pr(q) for q in qs if q not in vev)
    ch = {q: m - P.get(T._neg(q), 0) for q, m in P.items()}
    ch = {q: m for q, m in ch.items() if m > 0}
    ub = frozenset(x for x in roots if all(T._ip(x, v) == 0 for v in vev))
    comps = T._factors(ub)
    # orbits of chiral weights under each factor and under all
    def orbit(q, rts):
        o, todo = {q}, [q]
        while todo:
            x = todo.pop()
            for rt in rts:
                y = T._add(x, rt)
                if y in ch and y not in o:
                    o.add(y); todo.append(y)
        return o
    done = set(); reps = Counter()
    for q in ch:
        if q in done: continue
        o = orbit(q, ub); done |= o
        dims = tuple(len(orbit(q, c)) for c in comps if len(c) > 2) + tuple(len(orbit(q, c)) for c in comps if len(c) == 2)
        reps[dims, ch[q]] += 1
    nu1 = 22 - len(vev) - sum({2: 1, 20: 4, 30: 5, 12: 3, 6: 2}[len(c)] for c in comps)
    key = (tuple(len(c) for c in comps), nu1, tuple(sorted(reps.items())))
    types[key] += 1
    if types[key] == 1:
        print('seed', s, 'sup', sup)
for k, v in types.items():
    print(v, 'x groups', k[0], 'U(1)s', k[1], 'chiral reps', k[2])
