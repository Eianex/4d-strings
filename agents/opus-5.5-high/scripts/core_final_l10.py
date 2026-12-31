"""Five small exact checks for core-final, Lemma 10 and the D = 5 field (sympy).

1. Three null legs p, k, P with k.P = 0, P real: modulo P the transverse part of k obeys
   sum x_i^2 = 0. In D = 4 it splits into two lines (spinor branches), exchanged by complex
   conjugation; in D = 5, 6 it is irreducible (its quadratic form has rank >= 3).
2. D = 5: the field (e.X_L) eps_ijk e_i X_L^j X_R^k, with X_R in its zero mode p, contains
   -i p3 (e.a)(e.b), a term without z = e.p. The same eps with two e's vanishes in SO(5).
3. p = z ebar + p3 u + beta e reaches p^2 = -M^2 with z and p3 free.
4. D = 4, two null vertices that share a null leg (example by Astra): on the same branch
   (s, t, u) = (0, 0, 0), on opposite branches (0, 1, -1).
5. D = 4, the chain of four null vertices that certifies the rank in half of the collision:
   with alternating branches only the three pole invariants of the six legs vanish, so the
   nested residue is isolated; with the same branch at the middle joint others vanish too.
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


def inv(legs):
    """Square of a sum of 2 x 2 momenta, normalised as det (so <ij>[ij] for two null legs)."""
    total = sp.zeros(2, 2)
    for leg in legs:
        total += leg
    return total.det()


u2, v2 = sp.Matrix([1, 0]), sp.Matrix([0, 1])
p1, p2 = u2 * u2.T, u2 * v2.T
for p3m, want in ((u2 * (2 * u2 + 3 * v2).T, (0, 0, 0)), (v2 * (u2 + v2).T, (0, 1, -1))):
    p4 = -p1 - p2 - p3m
    assert all(m.det() == 0 for m in (p1, p2, p3m, p4))
    assert (inv([p1, p2]), inv([p1, p3m]), inv([p2, p3m])) == want


def chain(branches):
    """Null p -> k + (null rest), four times; branch 0 shares the left spinor, 1 the right one."""
    left, right = sp.Matrix([2, 3]), sp.Matrix([5, -1])
    legs = [-left * right.T]
    cuts = [sp.Matrix(c) for c in ([1, 4], [-3, 2], [7, 1], [2, -5])]
    for branch, c in zip(branches, cuts, strict=True):
        if branch == 0:
            legs.append(left * c.T)
            right = right - c
        else:
            legs.append(c * right.T)
            left = left - c
    legs.append(left * right.T)
    assert inv(legs) == 0 and sum(legs, sp.zeros(2, 2)) == sp.zeros(2, 2)
    assert all(leg.det() == 0 for leg in legs)
    sets = [s for n in (2, 3) for s in itertools.combinations(range(6), n) if n == 2 or 0 in s]
    return {s for s in sets if inv([legs[i] for i in s]) == 0}


poles = {(0, 1), (0, 1, 2), (4, 5)}
assert chain((0, 1, 0, 1)) == poles and chain((1, 0, 1, 0)) == poles
same = chain((0, 1, 1, 0))
assert poles < same
print("ok: two conjugate branches in D = 4 only; D = 5 term -i p3 (e.a)(e.b), p3 free;")
print("    none in SO(5); same branch (0, 0, 0), opposite (0, 1, -1);")
print("    alternating chain: only its 3 poles; same branch at the joint: extra", same - poles)
