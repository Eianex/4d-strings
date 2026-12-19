# ruff: noqa  -- exploratory scratch script (class VI U(1)/SU(5)/SU(6)^2 vacua and class VII, notes 7.8)
import sys, pickle
import sympy as sp
from fractions import Fraction as Fr
from collections import Counter
import vi_u1_lib as ylib
T = ylib.T
A7 = (2, 4, 2, 2, 4, 0, 0, 0, 0, 0, 3, 5, 4, 3, 2, 1, 0, 0, 0, 4, 2, 0)
recs = pickle.load(open(sys.argv[1], 'rb'))
for r in recs:
    V = ylib.Vac(A7, r['sup'])
    print('sup', tuple(int(i) for i in r['sup']), 'seed', r['seed'], 'srcs', r['srcs'])
    print(' SU(n)s', V.ns, 'rank', V.rank, 'U(1)s', V.rank - sum(n - 1 for n in V.ns))
    G = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in row] for row in V.gi])
    B = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q] for q in V.vev])
    mi = (B * G * B.T).inv()
    def pr(q):
        v = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in q]])
        return tuple(Fr(str(x)) for x in (v - (v * G * B.T) * mi * B))
    P = Counter(pr(q) for q in V.fields)
    ch = {q: m - P.get(T._neg(q), 0) for q, m in P.items()}
    ch = {q: m for q, m in ch.items() if m > 0}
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
        o = orbit(q, V.ub); done |= o
        dims = tuple(len(orbit(q, c)) for c in V.comps)
        reps[dims, ch[q]] += 1
    print(' net chiral (dims per factor', [len(c) for c in V.comps], '):', sorted(reps.items()), 'total', sum(ch.values()))
