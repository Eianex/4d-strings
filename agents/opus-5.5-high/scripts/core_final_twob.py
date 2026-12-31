"""Two copies of the two-index field in D = 8 (core-final, 4.3). Exact arithmetic.

1. Astra's control: k3 = (1, 0), k2 = (1, 0), a = (0, 1) at lowest order, one-loop k2 = (0, x).
   It passes the old steps (one copy joins pairs; k3.a = 0; colour sum untouched) and pays N/12.
2. Why a string cannot have it: the pull of graviton m on the copies is a number, N_m delta_{nr},
   and the three-graviton vertex is symmetric in its three labels. For 2 or more copies in one
   world the only solution is N = 0.
"""
from fractions import Fraction as F
from itertools import permutations, product

import sympy as sp


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


unpaid = F(1, 4)  # N/12 with N = 3
k3, k2, a0 = (1, 0), (1, 0), (0, 1)
k3_1, k2_1, a1 = (0, 0), (0, -unpaid), (0, 0)
assert dot(k3, a0) == 0 and dot(k2, a0) == 0          # nothing at lowest order
colour = dot(k3, a1) + dot(k3_1, a0)                  # tr C^3 tr C^2 at one loop
mixed = unpaid + dot(k2, a1) + dot(k2_1, a0)          # tr C^3 tr W^2 at one loop
assert colour == 0 and mixed == 0
print("control: all sums closed with two copies; the old step 5 does not exclude it")

for n in (1, 2, 3):
    pull = sp.symbols(f"N0:{n}")

    def vertex(m, i, j, pull=pull):
        return pull[m] if i == j else sp.Integer(0)

    eqs = [vertex(*t) - vertex(*(t[k] for k in s))
           for t in product(range(n), repeat=3) for s in permutations(range(3))]
    eqs = [e for e in eqs if e != 0]
    sol = sp.solve(eqs, pull, dict=True) if eqs else "free"
    print(n, "copies in one world, pull:", sol)
    assert (n == 1) == (sol == "free")
    assert n == 1 or all(v == 0 for v in sol[0].values())

# three-graviton vertex, second order in momenta: quadratic form in x, y, w (one per pair of legs);
# changing leg 1, 2, 3 by its momentum gives F_x = F_w, F_x = F_y, F_y = F_w.
x, y, w = sp.symbols("x y w")
c = sp.symbols("c0:6")
form = sum(q * m for q, m in zip(c, (x * x, y * y, w * w, x * y, y * w, w * x), strict=True))
dx, dy, dw = (sp.diff(form, v) for v in (x, y, w))
lin = [q for e in (dx - dy, dy - dw) for q in sp.Poly(sp.expand(e), x, y, w).coeffs()]
rest = sp.solve(lin, c, dict=True)[0]
assert sp.expand(form.subs(rest) - rest.get(c[0], c[0]) * (x + y + w) ** 2) == 0
print("three gravitons: only (x + y + w)^2, symmetric in the three legs")
