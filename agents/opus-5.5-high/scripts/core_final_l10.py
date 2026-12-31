"""Three small exact checks for core-final, sixth pass (sympy).

1. Three null legs p, k, P with k.P = 0, P real: modulo P the transverse part of k obeys
   sum x_i^2 = 0. In D = 4 it splits into two lines (spinor branches), exchanged by complex
   conjugation; in D = 5, 6 it is irreducible (its quadratic form has rank >= 3).
2. D = 5: the field (e.X_L) eps_ijk e_i X_L^j X_R^k, with X_R in its zero mode p, contains
   -i p3 (e.a)(e.b), a term without z = e.p. The same eps with two e's vanishes in SO(5).
3. p = z ebar + p3 u + beta e reaches p^2 = -M^2 with z and p3 free.
"""
import itertools

import sympy as sp

x, y, w, v = sp.symbols("x y w v")


def cone(vs):
    return sum(t**2 for t in vs)


f4 = sp.factor_list(cone([x, y]), gaussian=True)[1]
assert len(f4) == 2
branch = [sp.solve(g, x)[0] / y for g, _ in f4]
assert sp.simplify(sp.conjugate(sp.simplify(branch[0])) - branch[1]) == 0
for vs in ([x, y, w], [x, y, w, v]):
    assert sp.hessian(cone(vs), vs).rank() >= 3
    assert len(sp.factor_list(cone(vs), gaussian=True)[1]) == 1

z, p3, beta, M = sp.symbols("z p3 beta M")
e = sp.Matrix([1, sp.I, 0])
ebar = sp.Matrix([1, -sp.I, 0]) / 2  # e.ebar = 1
u = sp.Matrix([0, 0, 1])
p = z * ebar + p3 * u + beta * e
assert sp.expand(e.dot(p)) == z
a, b = (sp.Matrix(sp.symbols(f"{n}1:4")) for n in "ab")
term = sp.expand(e.dot(a) * e.cross(b).dot(p))
assert sp.expand(term.subs(z, 0) + sp.I * p3 * e.dot(a) * e.dot(b)) == 0
sol = sp.solve(p.dot(p) + M**2, beta)
assert len(sol) == 1 and sp.simplify(sol[0] + (M**2 + p3**2) / (2 * z)) == 0
e5 = [1, sp.I, 0, 0, 0]
for k, m, n in itertools.product(range(5), repeat=3):
    pairs = itertools.product(range(2), repeat=2)
    total = sum(sp.LeviCivita(i, j, k, m, n) * e5[i] * e5[j] for i, j in pairs)
    assert sp.simplify(total) == 0
print("ok: two conjugate branches in D = 4 only; D = 5 term -i p3 (e.a)(e.b), p3 free;")
print("    none in SO(5)")
