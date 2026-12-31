"""core-far: powers of ten of the short road to D = 4 (R15800-R15807). Pure arithmetic.

Natural units. In D flat dimensions a charge force has g_D^2 of dimension mass^(4-D), so its
strength at energy E, at lowest order, is g_D^2 E^(D-4). M = 1/sqrt(alpha').
Inputs: PDG 2024 numbers. The program does not prove any physical step.
"""

import math

PI = math.pi
MW, WIDTH, BR = 80.3692, 2.085, 0.1071  # GeV, GeV, W -> e nu (PDG 2024 summary table)
GN, GF = 6.70883e-39, 1.1663788e-5  # GeV^-2 (PDG 2024 constants)
ME, AEM = 0.000511, 1 / 137.036
DIMS = (4, 5, 6, 8, 10)


def lg(x):
    return math.log10(x)


def channel(D):
    """Width/mass of a vector into one massless pair of one hand, over g_D^2 m^(D-4)."""
    ds = 2 ** (D // 2)
    # |M|^2 averaged over D-1 polarisations = g^2 m^2 (ds/2)(D-2)/(4(D-1))
    amp = (ds / 2) * (D - 2) / (4 * (D - 1))
    area = 2 * PI ** ((D - 1) / 2) / math.gamma((D - 1) / 2)
    phase = area * 0.5 ** (D - 3) / ((2 * PI) ** (D - 2) * 4)
    return amp * phase / 2


def loop(D):
    """Size of g^2 M^(D-4) at which a loop is no longer small: the most generous 'weak'."""
    return (4 * PI) ** (D / 2) * math.gamma(D / 2)


assert abs(channel(4) - 1 / (48 * PI)) < 1e-15  # textbook D = 4 value
g2 = 8 * MW**2 * GF / math.sqrt(2)
w_all, w_e = WIDTH / MW, WIDTH * BR / MW
ratio = 8 * PI * GN * MW**2 / g2  # gravity / weak, a pure number in any D
arm = 1 / math.sqrt(ratio)  # M/m_W for k = 1
print("1. pure numbers of the W")
print(f"   width/mass {w_all:.4f}; into e nu {w_e:.2e}; lowest order gives {channel(4) * g2:.2e}")
print(f"   gravity/weak = 8 pi G m^2/g^2 = {ratio:.1e}; M/m_W = {arm:.1e} (k = 1)")

worst = loop(10)
print("2. W -> e nu over mass: largest value allowed, log10; seen", f"{lg(w_e):.1f}")
print("   D   bare fade  g^2/4pi=1 at M   miss | worst: g^2 =", f"{worst:.1e}", "at M   miss")
for D in DIMS:
    fade = -(D - 4) * lg(arm)
    a = fade + lg(channel(D) * 4 * PI)
    b = fade + lg(channel(D) * worst)
    miss_a, miss_b = lg(w_e) - a, lg(w_e) - b
    print(f"   {D:2d}  {fade:7.1f}  {a:10.1f}  {miss_a:10.1f}   | {b:10.1f} {miss_b:10.1f}")
    if D > 4:
        assert miss_b > 5

print("3. what would let D pass")
print("   D   g^2 M^(D-4) needed at M | gravity/weak needed (g^2/4pi = 1; worst)")
for D in DIMS[1:]:
    need = w_e / channel(D)
    r = [(need / c) ** (2 / (D - 4)) for c in (4 * PI, worst)]
    print(f"   {D:2d}  10^{lg(need * arm ** (D - 4)):5.1f}               | {r[0]:.0e}; {r[1]:.0e}")

print("4. same thing as an exponent: strength ~ E^p between the W and the string")
aw = g2 / 4 / PI
for name, top in (("1/25", 1 / 25), ("1", 1.0), ("worst/4pi", worst / 4 / PI)):
    print(f"   strength {name} at the string: p = D - 4 = {lg(top / aw) / lg(arm):.2f}")
lhc = 7900 / MW
print(f"   short arm, nothing new below 7.9 TeV: M/m_W > {lhc:.0f}; largest e nu, log10:",
      ", ".join(f"D={D}: {lg(channel(D) * 4 * PI) - (D - 4) * lg(lhc):.1f}" for D in DIMS))

print(f"   D = 3 needs strength 10^{lg(aw) - lg(arm):.1f} at the string (weak: allowed)")
print("5. the same with light and the electron (no W, no hand, no quark)")
re_ = 8 * PI * GN * ME**2 / (4 * PI * AEM)
print(f"   gravity/electric = {re_:.1e}; allowed strength at m_e, if 1 at the string, log10:",
      ", ".join(f"D={D}: {(D - 4) / 2 * lg(re_):.0f}" for D in DIMS), f"; seen {lg(AEM):.1f}")

print("6. small directions, D = 4: largest side in units of 1/M, n equal ones, g^2 = 0.5 at M")
print("  ", ", ".join(f"n={n}: {(loop(4 + n) / 0.5) ** (1 / n):.0f}" for n in range(1, 7)))
