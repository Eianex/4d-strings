"""core-forbid: numbers for the attack on two prohibitions.

A dimension felt by gravity alone; a light elementary charged particle of spin 3/2.

Conventions: M_s = 1/sqrt(alpha'), A = k alpha = 8 G M_s^2 (R12540), cost e = alpha' M^2/4
above the massless level, so M^2 = 4 e M_s^2. Own spin s costs s^2/2 on the side of content 12;
an outer oscillator costs 1 on either side.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/core_forbid.py
"""
from fractions import Fraction as F
from math import pi, sqrt

import core_tests as ct

MP = 1.2209e19  # GeV, G = 1/MP^2
HC = 1.97327e-16  # GeV m


def splits():
    print("== 1. cheapest cost e of helicity 3/2, by how the two sides share it (exact)")
    half = [F(n, 2) for n in range(-6, 7)]

    def right(lam):  # side of content 12: own spin s plus outer oscillators, budget 1/2
        ok = [s for s in half if (lam - s).denominator == 1]
        return min(max(F(0), s * s / 2 + abs(lam - s) - F(1, 2)) for s in ok)

    def left(lam):  # side of content 24: outer oscillators only, budget 1
        return max(F(0), abs(lam) - 1) if lam.denominator == 1 else None

    for name, one, other in (("24 + 12", left, right), ("12 + 12", right, right)):
        out = []
        for lam in half:
            a, b = one(lam), other(F(3, 2) - lam)
            if a is not None:
                out.append((max(a, b), str(lam), str(F(3, 2) - lam)))
        out.sort()
        print(f"   {name}: " + "; ".join(f"{x} + {y} costs {c}" for c, x, y in out[:4]))
    print("   the split 1 + 1/2 leaves nothing over for a charge; the next one already costs 5/8")


def floor(A, c, Q, sides=1):
    """least mass of a spin 3/2 state, colour Casimir c, charge Q; force on one side"""
    m = ct.ms(A)
    iY, i2, i3 = ct.inv(m)
    e = Q * Q / (A * (iY + i2)) + (c / (A * i3 + 3) if c else 0)
    return 2 * m * sqrt(min(e, 5 / 8) / sides), e


def spin32():
    print("== 2. least mass of an elementary charged spin 3/2 (GeV), known particles only")
    for A in (1 / 48, 1 / 25, 1 / 10, 1):
        t, e = floor(A, 4 / 3, 2 / 3)
        q, _ = floor(A, 0, 1)
        g, _ = floor(A, 3, 0)
        print(f"   A = {A:.4f}: excited top {t:.2e} (cost {e:.3f}), "
              f"charge 1 without colour {q:.2e}, octet {g:.2e}")
    for i in (137.036, 128, 106):
        print(f"   1/alpha = {i}: one side M >= Q sqrt(alpha/2G) = {MP / sqrt(2 * i):.2e}; "
              f"both sides (Kaluza-Klein) {MP / sqrt(4 * i):.2e}; "
              f"field theory, sqrt(2/3) e M_Pl = "
              f"{sqrt(2 / 3) * MP / sqrt(2 * i):.2e}")
    print(f"   over the LHC limit of 1.7 TeV: a factor {floor(1 / 48, 4 / 3, 2 / 3)[0] / 1700:.1e}")
    print(f"   field theory cutoff m/sqrt(e): {1 / sqrt(0.303):.2f} m for charge 1, "
          f"{1 / sqrt(sqrt(4 * pi * 0.085)):.2f} m with alpha_s = 0.085 (1.7 TeV)")


def ladder():
    print("== 3. what a circle of radius 30 micrometres would mean")
    R = 30e-6
    step = HC / R
    print(f"   step {step * 1e9:.2e} eV; gluon copies below 1.6 TeV: {2 * 1600 / step:.1e}")
    print("   mimic by loops of light hidden particles, correction X G/(45 pi r^2),")
    print("   X = 12 N1 + 3 N1/2 + N0 (hep-th/0003237):")
    lp = HC / MP
    for X in (1e3, 1e5):
        print(f"     X = {X:.0e}: {X / (45 * pi) * (lp / R) ** 2:.1e}")
    print(f"     to reach 1 a U(N) theory with N = 4 needs N = {sqrt(3 * pi / 2) * R / lp:.1e}")


def small_instantons():
    print("== 4. our forces on small instantons of the closed SO(32) string")
    print("   hep-th/9910090, eqs. 2.2 and 3.2, with 1/alpha = 10; K3 volume v in string lengths^4")
    print("   n of its directions are 2 pi R, the rest one string length")
    for lam, ms, n in ((1, 1e3, 2), (1, 1e4, 2), (1, 5e7, 1), (0.1, 1e7, 1), (1, 1e16, 1)):
        v = lam**2 * 0.1 * (MP / ms) ** 2 / (64 * pi * 2 * pi**2)
        r = v ** (1 / n) / (2 * pi) * HC / ms
        print(f"   coupling {lam}, M_s = {ms:.0e} GeV, n = {n}: v = {v:.1e}, R = {r:.1e} m")


if __name__ == "__main__":
    splits()
    spin32()
    ladder()
    small_instantons()
