# ruff: noqa: E501, E701, E702, E731, E741
r"""build-anombrake: the anomalous charge sets the brake of a string (report build-anombrake.md)

m = K0 sqrt(x / k) P exp(-2 pi x / (k C)),  K0 = 5.27e17^3 (4 pi)^1.5 / M_P^2,  x = 1/alpha of our forces, k = copies of them (string coupling: 1/alpha_s = x / k)
windows : 1/alpha for hidden group C and k copies, P = 1; and k C asked by a given 1/alpha
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python build_anombrake.py <command>
"""
import sys

import numpy as np

MP = 2.435e18
K0 = 5.27e17**3 * (4 * np.pi)**1.5 / MP**2
LAM = 4.                                       # one more value multiplies a coupling by LAM |phi| / M_P (3.2 to 4.9 in build-rule6)


def grav(y, C, P=1.):
    """y = 1/alpha of the string"""
    return K0 * np.sqrt(y) * P * np.exp(-2 * np.pi * y / C)


def ceiling(m, C, P=lambda y: 1.):
    g = np.arange(1, 80, .01)
    v = np.array([grav(y, C, P(y)) for y in g])
    return float(g[v >= m].max()) if (v >= m).any() else 0.


def windows():
    print(f"K0 = {K0:.3g} GeV")
    print("group C k | 1/alpha for 1e9, 1e8, 4e7, 1e6 GeV | same with the gravitino 5 times larger or smaller, at 1e8")
    for nm, C in (("SU(2)", 2), ("SU(3)", 3), ("SU(4)", 4), ("SU(5)", 5), ("SU(6), SO(8)", 6)):
        for k in (1, 2, 3):
            print(nm, C, k, "|", *(round(k * ceiling(m, C), 1) for m in (1e9, 1e8, 4e7, 1e6)), "|", *(round(k * ceiling(m, C), 1) for m in (5e8, 2e7)))
    print("k C asked at 1e8 GeV, by 1/alpha (string coupling with k = 1) and P")
    for x in (18, 21, 24, 27):
        print(x, *(f"P {P:g}: {2 * np.pi * x / np.log(K0 * x**.5 * P / 1e8):.1f}" for P in (1, .1, 1e-2, 1e-3)))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
