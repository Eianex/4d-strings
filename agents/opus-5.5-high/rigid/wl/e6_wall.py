# ruff: noqa  (scratch check)
"""Wall A inside E6: for every regular SU(3) x SU(2) in E6 (colour = an A2, weak = a root orthogonal
to it) and every hypercharge Y in the Cartan commutant that turns the 27 into exactly one SM family
plus vector-like pairs, the Y = 0 SM-singlet weights of 27 + 27bar leave which E6 roots unbroken?"""
import itertools
from fractions import Fraction as F
import numpy as np
import sympy as sp
from strings4d.rigid_wilson_lines import cartan

C = cartan('E', 6)
Ci = C.inv()
Cf = np.array(C.tolist(), dtype=float)
# roots in root coordinates
from strings4d.leech import short_vectors
roots = [np.array(z) for z in short_vectors([[F(int(x)) for x in r] for r in C.tolist()], 2.0) if any(z)]
assert len(roots) == 72
# weights of the 27: Weyl orbit of omega1 (root coordinates, rational)
w1 = np.array([float(x) for x in Ci.row(0)])
orb = {tuple(np.round(w1, 9))}
front = [w1]
while front:
    nxt = []
    for v in front:
        for i in range(6):
            a = np.zeros(6); a[i] = 1
            u = v - (v @ Cf @ a) * a
            k = tuple(np.round(u, 9))
            if k not in orb:
                orb.add(k); nxt.append(u)
    front = nxt
W27 = np.array(sorted(orb)); assert len(W27) == 27
R = np.array(roots, dtype=float)
pos = [r for r in R if r @ np.arange(1, 7) > 0]
results = set()
for a, b in itertools.combinations(range(len(pos)), 2):
    al, be = pos[a], pos[b]
    if abs(al @ Cf @ be + 1) > 1e-9:
        continue
    for ga in pos:
        if abs(ga @ Cf @ al) > 1e-9 or abs(ga @ Cf @ be) > 1e-9:
            continue
        # commutant of (al, be, ga) in the Cartan: vectors h with h.al = h.be = h.ga = 0
        M = sp.Matrix([list((sp.Matrix([list(map(sp.nsimplify, x))]) * C)) for x in (al, be, ga)])
        ns = M.nullspace()
        # SM labels of each weight
        lab = [(round(w @ Cf @ al), round(w @ Cf @ be), round(w @ Cf @ ga)) for w in W27]
        # quark doublets: weights with colour labels of a triplet (1,0)/(−1,1)/(0,−1) and weak ±1
        X = [[sp.nsimplify(float(w @ Cf @ np.array([float(t) for t in n]))) for n in ns] for w in W27]
        # Y = sum c_i X_i; family pattern: Q (3,2) 1/6, u^c (3b,1) -2/3, d^c (3b,1) 1/3, L 1/2-, e^c 1, nu^c 0
        # in the 27 under a regular SU(3)xSU(2): one (3,2), (3b,1) x3, (3,1) x1? solve by requiring the
        # (3,2) states to have Y = 1/6 and the weights to give the SM multiset {..} incl. D, Dbar, H, Hbar, S
        cs = sp.symbols(f'c0:{len(ns)}')
        Yv = [sum(c * x for c, x in zip(cs, row)) for row in X]
        q32 = [i for i, l in enumerate(lab) if l[2] != 0 and l[:2] != (0, 0)]
        if len(q32) != 6:
            continue  # not a family-type colour/weak placement
        eqs = [Yv[i] - sp.Rational(1, 6) for i in q32]
        sol = sp.solve(eqs, cs, dict=True)
        if not sol:
            # try conjugate orientation
            sol = sp.solve([Yv[i] + sp.Rational(1, 6) for i in q32], cs, dict=True)
            sgn = -1
        else:
            sgn = 1
        if not sol:
            continue
        free = [c for c in cs if c not in sol[0]]
        # scan free parameters on a small grid
        for vals in itertools.product([sp.Rational(k, 6) for k in range(-6, 7)], repeat=len(free)):
            sub = dict(zip(free, vals))
            Y = [sgn * sp.nsimplify(y.subs(sol[0]).subs(sub)) for y in Yv]
            # SM multiset of 27 (one family + D + Dbar + H + Hbar + S): check charges
            col = [(lab[i][:2] != (0, 0), lab[i][2] != 0, Y[i]) for i in range(27)]
            cnt = {}
            for c_, w_, y in col:
                cnt[(c_, w_, y)] = cnt.get((c_, w_, y), 0) + 1
            good = {(True, True, sp.Rational(1, 6)): 6, (False, True, sp.Rational(-1, 2)): 4,
                    (False, True, sp.Rational(1, 2)): 2, (False, False, 1): 1, (False, False, 0): 2,
                    (True, False, sp.Rational(-2, 3)): 3, (True, False, sp.Rational(1, 3)): 6,
                    (True, False, sp.Rational(-1, 3)): 3}
            if cnt != good:
                continue
            # candidate vevs: weights of 27 and 27bar that are SM singlets (colour 0, weak 0) with Y = 0
            cand = [W27[i] for i in range(27) if lab[i] == (0, 0, 0) and Y[i] == 0]
            cand += [-W27[i] for i in range(27) if lab[i] == (0, 0, 0) and Y[i] == 0]
            unb = [r for r in R if all(abs(r @ Cf @ c) < 1e-9 for c in cand)]
            results.add((len(cand) // 2, len(unb), tuple(sorted(str(y) for y in set(Y)))))
print('(Y=0 singlet weights of the 27, unbroken E6 roots, Y values) over all regular embeddings:')
for r in sorted(results):
    print(r)
