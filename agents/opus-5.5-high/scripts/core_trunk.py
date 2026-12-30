"""core-trunk: what 'large' means in the law, and which datum excludes which size.

A copy of a gluon is colour current x space fermion x neutral inner field of weights (h, h).
Its mass is M^2 = 4 h / alpha', whatever the interior.  For a circle h = 1 / (4 r^2), so
r = 1 / (2 sqrt(h)) is a size that needs no geometry.  Runs in about a second.
"""

from fractions import Fraction as F
from itertools import product
from math import floor, pi, sqrt

MP = 2.435e18  # reduced Planck mass, GeV
GEV_M = 1.9733e-16  # hbar c in GeV m


def copies():
    """Mass of a copy from both sides of the string; the circle as a control."""
    for r in (1, 2, 5, 60):
        h = F(1, 4 * r * r)
        left, right = -1 + 1 + h, F(-1, 2) + F(1, 2) + h
        assert left == right == h
        assert 4 * h == F(1, r * r)  # alpha' M^2 = (one step of motion)^2
    print("copy of a gluon: alpha' M^2 = 4 h on both sides; circle: h = 1/(4 r^2)")


def light(sizes):
    """Copies lighter than 1/sqrt(alpha') on a product of circles (n = 0 is the gluon)."""
    ranges = [range(-floor(r), floor(r) + 1) for r in sizes]
    return sum(sum((F(n) / F(r)) ** 2 for n, r in zip(ns, sizes, strict=True)) < 1
               for ns in product(*ranges)) - 1


def ceiling():
    print("\nceiling on the number of copies: (number) x C x g^2 / (16 pi^2) <= 1, C = 3")
    print(" 1/alpha  copies  one circle r <=  |  volume rule g_s <= 1, level 1: cells")
    for inv in (12, 19, 25, 50):
        top = 4 * pi * inv / 3  # g is the measured one, so the level does not enter
        r = next(r for r in range(1, 400) if light([r + 1]) > top)
        print(f"  {inv:4d}   {top:6.0f}   {r:4d}              |  {inv}")
    print(" copies on six equal circles of size r:",
          ", ".join(f"r={r}: {light([r] * 6)}" for r in (F(3, 2), F(17, 10), F(2))))


def windows():
    print("\nsizes in metres and what excludes them")
    for inv in (12, 25, 50):
        ms = sqrt(4 * pi / inv) * MP / 2
        length = GEV_M / ms
        lab = GEV_M / 2e3
        print(f"  1/alpha {inv}: string {length:.1e} m, 100 strings {100 * length:.1e} m "
              f"(first copy {ms / 100:.0e} GeV), 2 TeV {lab:.1e} m = {lab / length:.0e} strings,"
              f" 52 um = {52e-6 / length:.0e} strings")


def content():
    """What is left for the interior when D directions are ours; 26 and 10 as ceilings."""
    print("\ncontent left for the interior (left, right)")
    for d in range(3, 12):
        left, right = F(26 - d), F(15) - F(3 * d, 2)
        print(f"  D = {d:2d}: {left}, {right}" + ("   negative: impossible" if right < 0 else ""))
    assert F(15) - F(3 * 4, 2) == 6 * F(3, 2)


if __name__ == "__main__":
    for step in (copies, ceiling, windows, content):
        step()
