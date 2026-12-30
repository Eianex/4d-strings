"""core-room: how large can an inner direction be, given the strength of our forces?

Units: r = R / sqrt(alpha'), v = product of the six r, N = order of the quotient.
Tree level, level one: 1/alpha = v / (N g_s^2) with 2 kappa_10^2 = (2 pi)^7 g_s^2 alpha'^4.
Runs in under a second and prints everything the report quotes.
"""

from fractions import Fraction as F
from math import gamma, log, pi, sqrt

import sympy as sp

MP = 2.435e18  # reduced Planck mass, GeV
MZ = 91.19
GEV_M = 1.9733e-16  # hbar c in GeV m


def factor():
    """Exact check at the self-dual circle, then the closed relation."""
    k, a = sp.symbols("kappa alpha_p", positive=True)
    radius = sp.sqrt(a)
    # one unit of momentum and one of winding; each vector has charge^2 = 2 kappa^2 m^2,
    # the value for which gravity + dilaton/size + vector cancel between equal BPS states
    momentum, winding = 1 / radius, radius / a
    e_n, e_w = sp.sqrt(2) * k * momentum, sp.sqrt(2) * k * winding
    left, right = (e_n + e_w) / sp.sqrt(2), (e_n - e_w) / sp.sqrt(2)
    p_left = momentum + winding
    assert sp.simplify(right) == 0 and sp.simplify(a * p_left**2 / 4) == 1  # massless W of SU(2)
    assert sp.simplify(left**2 - 4 * k**2 / a) == 0
    v, g, n = sp.symbols("v g_s N", positive=True)
    kappa4 = (2 * sp.pi) ** 7 * g**2 * a**4 / 2 * n / ((2 * sp.pi) ** 6 * a**3 * v)
    alpha = sp.simplify(4 * kappa4 / a / (4 * sp.pi))
    assert sp.simplify(alpha - n * g**2 / v) == 0
    # CKM (hep-th/9606036): g10^2 = lambda^2 l^6 / 2, kappa10^2 = lambda^2 l^8 / 8
    lam2 = 4 * (2 * sp.pi) ** 7 * g**2
    assert sp.simplify(lam2 * a**4 / 8 - (2 * sp.pi) ** 7 * g**2 * a**4 / 2) == 0
    assert sp.simplify(lam2 / 2 / (4 * sp.pi * (2 * sp.pi) ** 6 * v) - g**2 / v) == 0
    print("factor: g^2 = 4 kappa^2/alpha' (W boson, self-dual circle)")
    print("alpha = N g_s^2 / v; G = alpha alpha'/8")
    print("CKM loop parameter lambda^2/(2 pi)^5 =", sp.simplify(lam2 / (2 * sp.pi) ** 5))


def slope():
    """r = b/12 - 1 for E7 and E8 on K3 with instanton numbers 12 + n and 12 - n."""
    for n in (0, 2, 4, 8):
        first = F(-36 + 12 * F(8 + n, 2), 12) - 1  # (8 + n)/2 hypers in the 56
        second = F(-36 + 12 * F(8 - n, 2), 12) - 1
        assert first == F(n, 2) and first + second == 0
    assert F(-60, 12) - 1 == F(-12, 2)  # unbroken E8, no instantons
    print("slopes: r = n/2 and -n/2 for the two E8 blocks; the sum is zero")


def running():
    print("\nmeasured 1/alpha carried up with the known particles only (one loop)")
    for scale in (1e16, 6e17, 1e18):
        t = log(scale / MZ) / (2 * pi)
        print(f"  {scale:.0e} GeV: colour {8.5 + 7 * t:.1f}, weak {29.6 + 19 / 6 * t:.1f}")


def ceilings():
    print("\nweak coupling: v <= N g_s^2 / alpha")
    print(" 1/alpha  N   v(g=1)  v(g=1/2)  v(16pi^2 g^2=1)  two(g=1)  six(g=1)")
    for inv, n in ((12, 1), (12, 3), (19, 1), (19, 6), (25, 1), (25, 6), (50, 1), (50, 6)):
        v = inv * n
        print(f"  {inv:4d}  {n:3d}  {v:6d}  {v / 4:7.1f}  {v / (16 * pi**2):10.2f}"
              f"  {sqrt(v):12.1f}  {v ** (1 / 6):8.1f}")
    print("\nsecond estimate: loop factor of a (4+n)-dimensional force at energy 1/sqrt(alpha')")
    for inv, n, c in ((19, 1, 3), (19, 1, 6), (12, 2, 3), (25, 1, 3), (25, 2, 3)):
        d = 4 + n
        length_n = (4 * pi) ** (d / 2) * gamma(d / 2) * inv / (4 * pi * c)
        print(f"  1/alpha {inv}, {n} open, C = {c}: length^n = {length_n:.0f},"
              f" r (circle) = {length_n ** (1 / n) / (2 * pi):.1f}")


def scales():
    print("\nstring mass g M_P / 2 and the lightest motion at the ceiling (g_s = 1, one direction)")
    for inv, n in ((19, 6), (12, 3), (25, 6), (50, 6)):
        ms = sqrt(4 * pi / inv) * MP / 2
        print(f"  1/alpha {inv}: 1/sqrt(alpha') = {ms:.2e} GeV = 1/({GEV_M / ms:.1e} m);"
              f" 1/R = {ms / (inv * n):.1e} GeV; R = {GEV_M / ms * inv * n:.1e} m")
    ms = sqrt(4 * pi / 25) * MP / 2
    print(f"  300 GeV is r = {ms / 300:.0e}; 4e7 GeV is r = {ms / 4e7:.0e}")


def thresholds():
    print("\none open plane, 1/alpha = T (A + r/2), A = v4 / (N g_s^2)")
    print(" (T as in R6044: the plane is kept by an order 3 subgroup of an order 6 turn)")
    print(" partner force stays finite if T <= 1/(alpha r), r > 0:")
    for inv in (12, 19, 25):
        print(f"  1/alpha {inv}: " + ", ".join(f"r={r}: {inv / r:.1f}" for r in (0.5, 1.5, 6)))
    print(" r < 0: no ceiling at g_s^2 = 2 v4 / (N |r|):")
    print("  N 6: " + ", ".join(f"r=-{r}: g_s={sqrt(2 / 6 / r):.2f}" for r in (0.5, 1.5, 6)))


def stored():
    print("\nstored points: g_s^2 = alpha v / N, v between the E6 point sqrt(3)/8 and 1")
    v0 = sqrt(sp.Rational(3, 64))
    cases = (("M56", 19, 6, 1, (1, 1.2, 1.5)), ("M60", 12, 3, 2, (1, 1.5)))
    for name, inv, n, power, sizes in cases:
        for s in sizes:
            g = [sqrt(v * s**power / inv / n) for v in (v0, 1)]
            print(f"  {name} size {s}: g_s {g[0]:.3f} to {g[1]:.3f}; 16 pi^2 g_s^2 ="
                  f" {16 * pi**2 * g[0] ** 2:.2f} to {16 * pi**2 * g[1] ** 2:.2f}")
        top = [(inv * n * g2 / v) ** (1 / power) for g2 in (0.25, 1) for v in (1, v0)]
        print(f"  {name}: size at g_s = 1/2 (v0 = 1, E6): {top[0]:.0f}, {top[1]:.0f};"
              f" at g_s = 1: {top[2]:.0f}, {top[3]:.0f}")


if __name__ == "__main__":
    for step in (factor, slope, running, ceilings, scales, thresholds, stored):
        step()
