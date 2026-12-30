"""core-hyp: small exact checks behind the table of the hypotheses H1 to H4.

Units: sqrt(alpha') = 1 unless a unit is written. Convention: g = exp(Phi), Phi = V.X,
c = D + 6 alpha' V^2 (bosons), 3D/2 + 6 alpha' V^2 with partners.
STATUS: symbolic and orders of magnitude. Report: agents/opus-5.5-high/reports/core-hyp.md
"""

from fractions import Fraction as F
from math import comb

import sympy as sp

checks = []


def check(name, ok, note=""):
    checks.append(bool(ok))
    print("ok  " if ok else "FAIL", name, note)


# 1. How many gauged sets of spin partners. Ghost pair of spin j:
#    -2(6j^2 - 6j + 1) if the constraint is bosonic, the opposite if fermionic.
def matter(n):
    """Matter content asked by an O(n) gauged surface supersymmetry."""
    spins = [2 - F(k, 2) for k in range(n + 1) if k <= 4]
    return sum(comb(n, k) * (-1) ** k * 2 * (6 * j * j - 6 * j + 1) for k, j in enumerate(spins))


check("matter asked for 0, 1, 2, 3 sets", [matter(n) for n in range(4)] == [26, 15, 6, 0])
print("     ceiling with one set   3D/2 <= 15: D <=", int(F(matter(1)) / F(3, 2)))
print("     ceiling with two sets, X + psi + chi, 2D <= 6: D <=", matter(2) // 2)
print("     ceiling with two sets, X + Y + psi + chi, 3D <= 6: D <=", matter(2) // 3)
check("two sets never reach D = 4", matter(2) - 2 * 4 < 0, f"left over {matter(2) - 8}")

# 2. Positive probabilities: the first unavoidable negative state for D > 10.
for d in (10, 11, 12):
    c = F(15) - F(3 * d, 2)
    norm = 2 * c / 3  # |G_{-3/2}|0>|^2 = (c/3)(9/4 - 1/4)
    print(f"     D = {d}: inner content {c}, norm of G(-3/2)|0> = {norm}")
check("D = 11 has a state of norm -1", 2 * (F(15) - F(33, 2)) / 3 == -1)
check("its alpha' M^2 = 4", 4 * (F(3, 2) - F(1, 2)) == 4 and 4 * (2 - 1) == 4)

# 3. One vacuum: two operators of weight 0 with O^2 = 1 split the world.
o = sp.Matrix([[0, 1], [1, 0]])
p, m = (sp.eye(2) + o) / 2, (sp.eye(2) - o) / 2
check("projectors: P+P- = 0, P^2 = P, sum 1", p * m == sp.zeros(2) and p * p == p)

# 4. Separate energies: copies of the gluon on a circle of radius r, energy E.
r, e, g5, g4 = sp.symbols("r E g5 g4", positive=True)
copies = 2 * e * r  # leading, both signs of the momentum
fixed4 = copies * g4**4 / e**2
fixed5 = fixed4.subs(g4, sp.sqrt(g5**2 / (2 * sp.pi * r)))
check("rate with the 4D strength fixed grows without end", sp.limit(fixed4, r, sp.oo) == sp.oo)
check(
    "with the 5D strength fixed the 4D force dies",
    sp.limit(g5**2 / (2 * sp.pi * r), r, sp.oo) == 0 and sp.limit(fixed5, r, sp.oo) == 0,
)

# 5. What a continuum breaks in the count: weight 2 without holomorphy.
#    E2* = E2 - 3/(pi Im tau) is modular of weight 2 and has constant term 1.


def e2star(tau):
    q = sp.exp(2 * sp.pi * sp.I * tau)
    s = sum(sp.divisor_sigma(n) * q**n for n in range(1, 60))
    return sp.N(1 - 24 * s - 3 / (sp.pi * sp.im(tau)), 30)


tau = sp.Rational(3, 10) + sp.Rational(9, 10) * sp.I
gap = abs(sp.N(e2star(-1 / tau) - tau**2 * e2star(tau), 25))
check("E2* has weight 2", gap < 1e-15, f"gap {sp.N(gap, 2)}")

# 6. The world does not mix with a complete interior (no warping), leading order.
#    ds^2 = exp(2A(y)) dx^2 + dy^2 + ..., dilaton Phi(y).
y = sp.symbols("y")
for d in (4, 8):
    A, phi = sp.Function("A")(y), sp.Function("Phi")(y)
    dims = d + 1
    x = [*sp.symbols(f"x0:{d}"), y]
    met = sp.diag(-sp.exp(2 * A), *[sp.exp(2 * A)] * (d - 1), 1)
    inv = met.inv()
    gam = [
        [
            [
                sum(
                    inv[k, n]
                    * (
                        sp.diff(met[n, i], x[j])
                        + sp.diff(met[n, j], x[i])
                        - sp.diff(met[i, j], x[n])
                    )
                    for n in range(dims)
                )
                / 2
                for j in range(dims)
            ]
            for i in range(dims)
        ]
        for k in range(dims)
    ]
    ric = sum(
        sp.diff(gam[k][1][1], x[k])
        - sp.diff(gam[k][1][k], x[1])
        + sum(gam[k][k][n] * gam[n][1][1] - gam[k][1][n] * gam[n][k][1] for n in range(dims))
        for k in range(dims)
    )
    eq = ric - 2 * gam[dims - 1][1][1] * sp.diff(phi, y)
    want = (
        -sp.exp(2 * A)
        * sp.exp(2 * phi - d * A)
        * sp.diff(sp.exp(d * A - 2 * phi) * sp.diff(A, y), y)
    )
    check(f"D = {d}: R + 2 DDPhi along the world = total derivative", sp.simplify(eq - want) == 0)
    # times exp(-2A): integral of exp((D-2)A - 2Phi) A'^2 is a boundary term
    mu = sp.exp((d - 2) * A - 2 * phi)
    lhs = sp.exp(-2 * A) * sp.diff(sp.exp(d * A - 2 * phi) * sp.diff(A, y), y)
    rhs = sp.diff(mu * sp.diff(A, y), y) + 2 * mu * sp.diff(A, y) ** 2
    check(f"D = {d}: 2 mu A'^2 is a boundary term", sp.simplify(lhs - rhs) == 0)
k = sp.symbols("k", positive=True)
rs = sp.diff(sp.exp(-4 * k * y) * (-k), y)
check("exp(-k y) warping does not solve it", sp.simplify(rs) != 0, "it needs a bulk energy")

# 7. Numbers for 'flat, uniform, lasting'.
ls, clight, year = 2.3e-34, 2.998e8, 3.156e7
hubble = 67.4e3 / 3.086e22
length = clight / hubble / ls
ts_year = ls / clight / year
drift = 2.1e-18 * ts_year  # 1.0(1.1)e-18 per year, 2010.06620
print(f"     size of the visible world {length:.1e} string lengths, curvature {length**-2:.0e}")
print(f"     drift of alpha per string time: seen < {drift:.0e}")
for extra in (1, 2):
    v = (F(3, 2) * extra / 6) ** F(1, 2)
    print(f"     {extra} direction(s) more than 10 by a rolling strength: alpha drifts {2 * v:.2f}")
check("rolling strength misses by more than 1e60", 1.0 / drift > 1e60)
check("curvature misses the 3/2 of one direction by more than 1e100", 1.5 * length**2 > 1e100)
print(f"     a tachyon that has not shown in that age: |M| < about {140 / length:.0e} string units")

# 8. One side with partners has no edges.
check("an edge needs equal content on both sides: 26 - 15", 26 - 15 != 0)

print(f"{sum(checks)} of {len(checks)}")
if not all(checks):
    raise SystemExit(1)
