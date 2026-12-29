# ruff: noqa: E501
r"""CORE-15, point 1: which extra pairs can bring k_Y = 17/3 to the measured forces  (R10980-R10999).    python core_level2_running.py

a3, a2, aY = inverse couplings (Y with Q = 1/6, not the 3/5 normalisation).  At the string scale M: a3 = k3 a, a2 = k2 a, aY = k_Y a.
C = aY - (2/3) a3 - a2.  A pair of mass m changes C(M) by -(b_Y - (2/3) b3 - b2) / (2 pi) ln(M/m).  Exact fractions; one loop."""
from fractions import Fraction as F
from math import exp, log, pi, sqrt


def shift(colour, weak, y):
    """Contribution of a chiral PAIR (field + mirror) to b_Y - (2/3) b_3 - b_2."""
    index = {1: F(0), 3: F(1, 2), 8: F(3), 2: F(1, 2)}
    dim, w = colour * weak, {1: F(0), 2: F(1, 2), 3: F(2)}[weak]
    n = 1 if colour == 8 or weak == 3 else 2                              # adjoints need no mirror
    return n * (dim * y * y - F(2, 3) * weak * index[colour] - colour * w)


print("pair: shift of C per ln(M/m)/(2 pi), with a minus sign in front; positive = moves C DOWN")
for nm, c, w, y in (("Q", 3, 2, F(1, 6)), ("(3,2) with Y = -5/6", 3, 2, F(-5, 6)), ("u", 3, 1, F(2, 3)), ("d", 3, 1, F(1, 3)), ("L or Higgs", 1, 2, F(1, 2)), ("e", 1, 1, F(1)), ("next colour triplet, Y = 5/3", 3, 1, F(5, 3)), ("next doublet, Y = 3/2", 1, 2, F(3, 2)), ("octet (level 2)", 8, 1, F(0)), ("weak triplet (level 2)", 1, 3, F(0))):
    print(f"  {nm:32s}", shift(c, w, y))
MZ, a3, a2, aY = 91.19, 1 / .118, 127.95 * .2312, 127.95 * (1 - .2312)
bC = F(11) + F(2, 3) * 3 - 1                                               # superpartners at MZ: b3, b2, bY = -3, 1, 11
C0 = aY - 2 / 3 * a3 - a2
print("C(MZ) =", round(C0, 2), "| slope", bC, "/ (2 pi); C = 0 at M =", f"{MZ * exp(2 * pi * C0 / float(bC)):.2e} GeV")
gaugino = F(2, 3) * 2 + F(4, 3)
print("superpartners heavier: slope", bC + gaugino, "with only the gauginos heavy: C lower at every scale above")
for kY, k3, k2 in ((F(17, 3), 1, 1), (F(10, 3), 2, 2), (F(5, 3), 1, 1)):
    need = kY - F(2, 3) * k3 - k2
    print(f"levels {k3}, {k2}, {kY}: C(M) must be {need} x a")
    for M in (2e16, 4e17):
        L = log(M / MZ) / (2 * pi)
        C, x2, x3 = C0 - float(bC) * L, a2 - 1 * L, a3 + 3 * L
        print(f"   M = {M:.0e}: a3, a2, aY = {x3:.1f}, {x2:.1f}, {aY - 11 * L:.1f}; C = {C:.1f}")
        if need and M > 1e17:
            q = (float(need) * x2 / k2 - C) / (4 + 3 * float(need) / k2)     # C + 4 q = need (a2 - 3 q) / k2
            print(f"      with Q pairs only: sum over pairs of ln(M/m) = {2 * pi * q:.1f}, a = {(x2 - 3 * q) / k2:.1f}, coupling g = {sqrt(4 * pi * k2 / (x2 - 3 * q)):.2f}; then a3 = {x3 - 2 * q:.1f} needs d pairs with sum ln = {2 * pi * (x3 - 2 * q - k3 * (x2 - 3 * q) / k2):.1f}")
print("levels (2, 2, 10/3) with two weak triplets of the same mass and d pairs, M = 4e17: C = 0 and a3 = a2")
L = log(4e17 / MZ) / (2 * pi)
C, x2, x3 = C0 - 12 * L, a2 - L, a3 + 3 * L
x = -C / 4
d = x3 - (x2 - 4 * x)
print(f"   triplets at {4e17 * exp(-2 * pi * x):.1e} GeV; d pairs with sum ln(M/m) = {2 * pi * d:.1f}; a3 = a2 = {x2 - 4 * x:.1f}, aY = {aY - 11 * L - 2 / 3 * d:.1f}, ratio {(aY - 11 * L - 2 / 3 * d) / (x2 - 4 * x):.3f}")
print("   every u or e pair at m subtracts 2 ln(M/m)/(2 pi) from C and pushes the triplets down by the same logarithm shared by two")
print("only d and L pairs, weak force at level 1: (k_Y - 5/3) a = 12/(2 pi) ln(2.07e16 GeV / M). k_Y = 17/3:", {f"{m:.0e}": round(12 / (2 * pi) * log(2.07e16 / m) / 4, 1) for m in (1e16, 1e14, 1e12, 1e10)})
