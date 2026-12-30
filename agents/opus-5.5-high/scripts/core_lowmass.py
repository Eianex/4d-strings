"""core-lowmass: does weak colour at the string length make light bodies, and only in D = 4?

Units: string length l = 1, masses in string units M_s = 1/l. a = strength at l, defined by the
force F = a / r^(D-2) (as in core_light.py; in D = 4 a = g^2/4 pi, in D = 3 a = g^2/2 pi,
in D = 2 a = g^2/2). b = 11 - 2 n/3 with n light quarks.

One-loop flow used for every D (exact power of the distance plus the four-dimensional loop term,
so only an estimate away from D = 4):  da/dt = (4 - D) a + b a^2 / 2 pi,  t = ln(r/l).
"""

import math
from fractions import Fraction as Fr

import sympy as sp

CHECKS = []
PI2 = 2 * math.pi


def check(name, ok):
    CHECKS.append(bool(ok))
    print(f"[{'ok' if ok else 'FAIL'}] {name}")


def b(n):
    return 11 - 2 * n / 3


def light(inv, bb):
    """Mass made by colour in D = 4, one loop, string units."""
    return math.exp(-PI2 * inv / bb)


print("== 1. The flow: distance where the force becomes strong")
t, a, B, e = sp.symbols("t a B e", positive=True)
sol = a * sp.exp(e * t) / (1 - B * a * (sp.exp(e * t) - 1) / e)  # e = 4 - D, B = b / 2 pi
check("solution of da/dt = e a + B a^2", sp.simplify(sp.diff(sol, t) - e * sol - B * sol**2) == 0)
tstar = sp.log(1 + e / (B * a)) / e
check(
    "strong at t* = ln(1 + e/(B a))/e; D -> 4 gives 1/(B a)",
    sp.simplify(sp.limit(tstar, e, 0) - 1 / (B * a)) == 0,
)
for D in range(5, 11):
    top = PI2 * (D - 4) / 7
    print(f"  D={D}: strong far away only if a > 2 pi (D-4)/7 = {top:.2f}; {top * 25:.0f} x 1/25")
    check(f"D={D}: 1/25 and 1/50 fade", top > 10 / 25)

print("== 2. Mass that colour alone makes (no quarks needed), string units")
G3 = 4.329 * 0.5530 * PI2  # hep-lat/9804008: m(0++)/sqrt(sigma), sqrt(sigma)/g^2, g^2 = 2 pi a
print(f"  D=3: lightest glue body = {G3:.1f} a; D=2: sqrt(sigma) = sqrt(4a/3)")
for inv in (25, 50):
    print(
        f"  a=1/{inv}: D=2 {math.sqrt(4 / 3 / inv):.2f} (string tension only: no glue body), "
        f"D=3 {G3 / inv:.2f}, D=4 b=11 {light(inv, 11):.1e}, b=7 {light(inv, 7):.1e}"
    )
for goal in (1e-10, 1e-18):
    L = -math.log(goal) / PI2
    print(
        f"  goal {goal:g}: D=2 a<{0.75 * goal**2:.0e}; D=3 a<{goal / G3:.0e}; "
        f"D=4 1/a>{11 * L:.1f} (b=11), >{7 * L:.1f} (b=7), i.e. {L:.3f} b"
    )
print("  largest b with a body below 1e-10 at a=1/50:", round(50 * PI2 / math.log(1e10), 1))
for name, bb in (("SU(3)", 11), ("SU(4)", 44 / 3), ("SU(5)", 55 / 3), ("E8", 110)):
    print(f"    glue alone, {name}: b={bb:.1f}, a=1/50 -> {light(50, bb):.1e}")

print("== 3. Our colour, measured value run up")


def run(inv, x0, x1, n, loops, steps=4000):
    """1/alpha from ln mu = x0 to x1 with n quarks."""
    c0, c1 = b(n) / PI2, (102 - 38 * n / 3) / (8 * math.pi**2) * (loops > 1)

    def f(y):
        return c0 + c1 / y

    h = (x1 - x0) / steps
    for _ in range(steps):
        k1 = f(inv)
        k2 = f(inv + h * k1 / 2)
        k3 = f(inv + h * k2 / 2)
        inv += h * (k1 + 2 * k2 + 2 * k3 + f(inv + h * k3)) / 6
    return inv


check("coefficients with six quarks", abs(b(6) - 7) < 1e-12 and abs(102 - 38 * 6 / 3 - 26) < 1e-12)
for al in (0.117, 0.118, 0.119):
    r = [
        run(run(1 / al, math.log(91.19), math.log(173), 5, k), math.log(173), math.log(1e18), 6, k)
        for k in (1, 2)
    ]
    print(
        f"  alpha_s(MZ)={al}: 1/a3(1e18 GeV) = {r[0]:.1f} one loop, {r[1]:.1f} two loops; "
        f"1e18 exp(-2 pi/7a) = {1e18 * light(r[0], 7):.2f}, {1e18 * light(r[1], 7):.2f} GeV"
    )
print(f"  one unit more in 1/a divides the mass by {math.exp(PI2 / 7):.2f}")
print("  quarks as heavy as the string, 1/a = 48.5:")
for n in (0, 2, 3, 6):
    print(
        f"    {n} light quarks: 1e18 x {light(48.5, b(n)):.1e} = {1e18 * light(48.5, b(n)):.1e} GeV"
    )

print("== 4. How much matter")
print("  first loop: n <= 16 since b(16) =", Fr(33 - 32, 3), " b(17) =", Fr(33 - 34, 3))
print("  second loop changes sign at n =", float(Fr(102 * 3, 38)))
check("16 yes, 17 no", b(16) > 0 > b(17))
for name, Q, d, octet in (("M62", 3, 8, 0), ("M1", 1, 8, 1)):
    extra = 2 * Q + d + 3 * octet
    print(f"  {name}: with superpartners b = 3 - {extra} = {3 - extra} while all is light")
print("  ln(M_s/M) = 2 pi/(7a) + (4/7) ln(M_s/m_S) + (extra/7) ln(M_s/M_x):")
for inv, mS in ((25, 3e3), (25, 1e8)):
    Ms = 3.7e17
    p, q = PI2 * inv / 7, 4 / 7 * math.log(Ms / mS)
    print(f"    a=1/{inv}, m_S={mS:g}: {p:.1f} + {q:.1f} -> {Ms * math.exp(-p - q):.1e} GeV")

print("== 5. Escape in D = 2 and 3: light bodies made of light pieces")
print("  D=2: M ~ m^(1/(1+c)) g^(c/(1+c)), c = 8/(3(3+n)) (hep-ph/0502193), so m/M ~ (M/g)^c")
print("  D=3: conformal for many flavours; leading 1/n: m/M ~ (M/g^2)^c, c = 64 (8/3)/(6 pi^2 n)")
obs, small = 3.4e-3 / 0.938, 1e-18
need = math.log(obs) / math.log(small)
crit = 128 / (3 * math.pi**2) * 8 / 3
c3 = 64 * 8 / 3 / (6 * math.pi**2)
print(f"  seen: m/M = {obs:.1e} with M = 1e-18 M_s, i.e. c = {need:.3f}")
for n in (2, 6, 12, 16, 17, 22):
    print(
        f"    n={n}: D=2 c={8 / 3 / (3 + n):.3f}, m/M={small ** (8 / 3 / (3 + n)):.1e}; "
        f"D=3 c={c3 / n:.3f}, m/M={small ** (c3 / n):.1e}"
    )
print(f"  D=3 threshold for SU(3): {crit:.1f} quarks (1606.07067 quoting Schwinger-Dyson)")
check("six quarks are below the D=3 threshold", 6 < crit)
check(
    "six quarks miss the seen pair of ratios in D=2 by more than 100", small ** (8 / 27) < obs / 100
)

print("== 6. Electric atoms in D = 2 and 3 (correction to R13463)")
for inv in (25, 50):
    sch = math.sqrt(2 / inv / math.pi)
    print(
        f"  D=2, a=1/{inv}: one massless species: exact mass e/sqrt(pi) = {sch:.3f}; "
        f"R13463 said at least {1.10 * math.sqrt(2 / inv):.3f}"
    )
    check("the exact Schwinger mass is below that 'least mass'", sch < math.sqrt(2 / inv))
x, m, N, g = sp.symbols("x m N g", positive=True)  # x = q / 2m, one loop, N four-component species
q = 2 * m * x
Pi = N * g / (4 * sp.pi) * (2 * m / q**2 + (q**2 - 4 * m**2) / q**3 * sp.atan(x))
check(
    "D=3 screening: q -> 0 gives N e^2/(6 pi m)",
    sp.simplify(sp.limit(Pi, x, 0) - N * g / (6 * sp.pi * m)) == 0,
)
check(
    "D=3 screening: massless limit N e^2/(8 q)",
    sp.simplify(sp.limit(Pi * q, x, sp.oo) - N * g / 8) == 0,
)
print("  so for m << N e^2 the far force has strength e_far^2/2 pi = 3 m/N: it scales with m")
eff = sum(3 * (3 * z**2 + 3 * w**2) + 3 for z, w in [(Fr(2, 3), Fr(1, 3))])
print(
    f"  D=3 electric threshold 32/pi^2 = {32 / math.pi**2:.2f} species; "
    f"our charges squared add to {eff}, the leptons alone to 3"
)

print("== 7. World without a Higgs value (0901.3958)")
print(
    f"  M_W = g f/2 = {0.65 * 87 / 2:.0f} MeV with f = 87 MeV: colour itself breaks the weak force"
)
print(f"{sum(CHECKS)} of {len(CHECKS)} checks")
