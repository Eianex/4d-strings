"""Net Standard Model contents without exotics allowed by anomalies at levels (2, 2, 10/3).

Cubic identity sum n (p.v)^3 = v^2 sum n (p.v) / 4 on the span of colour, weak and Y (y^2 = 5/3).
Run: python FILE
"""
import sympy as sp

Q, u, d, L, e = x = sp.symbols("Q u d L e")
R = sp.Rational
Y = {Q: R(1, 6), u: R(-2, 3), d: R(1, 3), L: R(-1, 2), e: R(1)}
dim = {Q: 6, u: 3, d: 3, L: 2, e: 1}
tr = sum(dim[f] * Y[f] * f for f in x)
# polarised: sum n (p.v)^2 (p.y) = v^2 Tr Y / 12, v = coroot (v^2 = 4),
# and the sum over weights of (p.v)^2 is 2
eq = [2 * Q - u - d,
      2 * (2 * Q * Y[Q] + u * Y[u] + d * Y[d]) - 4 * tr / 12,
      2 * (3 * Q * Y[Q] + L * Y[L]) - 4 * tr / 12,
      sum(dim[f] * Y[f]**3 * f for f in x) - R(5, 3) * tr / 4]
ns = sp.Matrix(eq).jacobian(x).nullspace()
print("solutions:", [list(v) for v in ns])
for v in ([1, 1, 1, 1, 1], [0, -1, 1, -2, 1]):
    s = dict(zip(x, v, strict=True))
    print(v, "equations", [sp.simplify(t.subs(s)) for t in eq], "Tr Y =", tr.subs(s))
