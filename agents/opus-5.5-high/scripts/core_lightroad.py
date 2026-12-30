"""Bookkeeping for core-lightroad: which observed facts leave D = 4, and with which premises.

Units: the string length l is 1.  a0 is the colour strength at l, a(r) the strength at r.
Exact parts: wave polarisations, dimensions of couplings, CPT and hand.  The one-loop
running outside D = 4 uses the four-dimensional loop and is an ESTIMATE.
"""

from fractions import Fraction as F
from math import log, log10, pi

checks = []


def check(name, ok):
    checks.append((name, bool(ok)))


print("1. Polarisations of massless waves (exact)")
print("   D  light D-2  gravity D(D-3)/2")
for d in range(2, 13):
    print(f"  {d:2d}  {d - 2:6d}  {max(0, d * (d - 3) // 2):6d}")
least_light = min(d for d in range(2, 13) if d - 2 >= 2)
least_grav = min(d for d in range(3, 13) if d * (d - 3) // 2 >= 1)
check("two polarisations of light, or a shear wave, need D >= 4", least_light == least_grav == 4)

print("\n2. Mass dimension of each coupling: >= 0 can matter far away (exact power counting)")


def dimension(d, bosons, fermions, derivatives=0):
    """Dimension of the coupling of a term with canonical fields."""
    return d - bosons * F(d - 2, 2) - fermions * F(d - 1, 2) - derivatives


terms = {
    "gauge force on a quark": (1, 2, 0),
    "gauge force on itself": (3, 0, 1),
    "scalar^3": (3, 0, 0),
    "scalar^4": (4, 0, 0),
    "scalar x quark x quark": (1, 2, 0),
    "four quarks": (0, 4, 0),
}
alive = {}
print("   " + " " * 24 + "".join(f"D={d:<5d}" for d in range(3, 13)))
for name, term in terms.items():
    dims = {d: dimension(d, *term) for d in range(3, 13)}
    alive[name] = [d for d, x in dims.items() if x >= 0]
    print(f"   {name:24s}" + "".join(f"{str(x):7s}" for x in dims.values()))
print("   non-negative:", alive)
check("nothing that touches a quark or a gauge field survives above D = 4",
      all(max(v, default=0) <= 4 for k, v in alive.items() if k != "scalar^3"))
check("the only exception is scalar^3, and only up to D = 6", max(alive["scalar^3"]) == 6)

print("\n3. Strength of colour one fermi away, 1e18 string lengths, a0 = 1/50, no loops")
for d in range(4, 13):
    print(f"  D={d:2d}: 10^({log10(1 / 50) - 18 * (d - 4):.1f})")

print("\n4. ESTIMATE with one loop: strength at the string needed to grow, 2 pi (D-4)/b,")
print("   and decimals to which it must be tuned to become strong only at 1e18 lengths")
print("   D   b=7    b=11   decimals")
for d in range(5, 13):
    print(f"  {d:2d}  {2 * pi * (d - 4) / 7:5.2f}  {2 * pi * (d - 4) / 11:5.2f}   {18 * (d - 4)}")


def strong_distance(d, a, b=7.0):
    """ln r at which the one-loop strength diverges, None if it never does."""
    if d == 4:
        return 2 * pi / (b * a)
    x = 1 + 2 * pi * (4 - d) / (b * a)
    if d < 4:
        return log(x) / (4 - d)
    return -log(x) / (d - 4) if x > 0 else None


check("D = 4, 1/a = 48: more than 1e18 lengths", strong_distance(4, 1 / 48) / log(10) > 18)
check("D >= 5 with a0 <= 1/2: never strong, b = 7 or 11",
      all(strong_distance(d, a, b) is None
          for d in range(5, 13) for a in (0.5, 0.1, 0.02) for b in (7, 11)))
check("no quark, D = 5: threshold is 2 pi/11", abs(2 * pi / 11 - 0.571) < 1e-3)

print("\n5. n directions closed at R: a4 = a0 / R^n, measured 1/a4 = 50 (25 with partners)")
print("   n   R<= (a0=1, 1/50)   R<= (a0=1, 1/25)   R<= (a0=1/2, 1/50)")
for n in range(1, 7):
    print(f"  {n:2d}  {50 ** (1 / n):12.1f} {25 ** (1 / n):18.1f} {25 ** (1 / n):18.1f}")
print("   If R is larger the proton is lighter still: n = 1, a0 = 1/50, b = 7")
for size in (1, 2, 4, 8):
    power = -(2 * pi * 50 * size / 7 + log(size)) / log(10)
    print(f"   R = {size}: body = 10^({power:.0f}) string masses")

print("\n6. Classical lump of size R: M R = 1/a(R), so M = R^(D-5)/a0")
for d in range(4, 9):
    print(f"  D={d}: M(R=1), M(R=10), M(R=100) at a0 = 1/25:",
          [f"{25 * r ** (d - 5):g}" for r in (1, 10, 100)])
check("above D = 4 no classical lump is lighter than 1/a0 string masses",
      all(25 * r ** (d - 5) >= 25 for d in range(5, 13) for r in (1, 10, 100, 1e6)))

print("\n7. Size times mass of the proton: 0.84 fm x 938 MeV / 197.3 MeV fm =",
      round(0.84 * 938.3 / 197.327, 2))

print("\n8. Three equal pieces in D dimensions do not bind if a <= (D-3)^2/2 (R13462)")
print("  ", {d: (d - 3) ** 2 / 2 for d in range(5, 13)})

print("\n9. What each fact leaves, D = 2 to 26")
dims = range(2, 27)
hand = [d for d in dims if d % 4 == 0]
waves = [d for d in dims if d >= 4]
proton = [d for d in dims if d <= 4]
print("   hand (CPT):      ", hand)
print("   two-way waves:    4 and above")
print("   self-made proton: 4 and below (estimate); D = 2, 3 stay in with light pieces")
check("waves + proton leave only 4", [d for d in waves if d in proton] == [4])
check("hand + proton leave only 4", [d for d in hand if d in proton] == [4])
check("hand alone, with ceiling 10, leaves 4 and 8", [d for d in hand if d <= 10] == [4, 8])

print("\nChecks:", sum(ok for _, ok in checks), "of", len(checks))
for name, ok in checks:
    print("  ", "ok  " if ok else "FAIL", name)
assert all(ok for _, ok in checks)
