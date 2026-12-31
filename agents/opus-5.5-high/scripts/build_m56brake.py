# ruff: noqa: E501, E701, E702, E731, E741
r"""build-m56brake: M56 with one hidden force SO(8), a constant, and its three octets (report build-m56brake.md)

hand    : gravitino against 1/alpha for SO(8), rebate asked, mass asked to the octets, and what the superpartners of the brake ask to the three forces
gravitino = A |W_cond| / M_P^2,  A = 4 pi x / 6,  W_cond = 6 Lambda^3,  Lambda^3 = M^3 (x / 4 pi) P exp(-2 pi (x + d) / 6),  P = (m1 m2 m3 / M^3)^(1/6),
d = threshold of SO(8) at the symmetric point / 4 pi (core-thresh);  superpartners of build-brake: wino 0.05 m, gluino 0.1 m, higgsino 2 m, scalars m
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts CORE_TMP=<scratch> CORE_DATA=agents/opus-5.5-high/data python build_m56brake.py <command>
"""
import sys

import numpy as np

MP, D8 = 2.435e18, -6.51308 / 4 / np.pi
U = np.log(10) / 2 / np.pi
top = lambda x: 5.27e17 * (4 * np.pi / x)**.5


def grav(x, P=1.):
    return 4 * np.pi * x / 6 * 6 * (x / 4 / np.pi) * P * np.exp(-2 * np.pi * (x + D8) / 6) * top(x)**3 / MP**2


def need(ms, x, brake=True):
    """1/alpha (hypercharge not rescaled, weak, colour) that the extra pairs have to supply, in powers of ten of mass"""
    import core_check70 as K
    r = K.A0 - x * np.array([5 / 3, 1, 1]) - (K.SM * np.log(ms / K.MZ) + K.SUSY * np.log(top(x) / ms)) / 2 / np.pi
    low = np.array([0, 4 / 3, 0]) * np.log(20) + np.array([0, 0, 2]) * np.log(10) - np.array([2 / 3, 2 / 3, 0]) * np.log(2) if brake else K.LOW * np.log(ms / 3e3)
    return (r - low / 2 / np.pi) / U


def hand():
    print("1/alpha | gravitino with P = 1 | P for 4e7, 1e8, 1e9 GeV | one common octet mass that gives it, GeV (- : more than the string scale)")
    for x in (17.5, 19.5, 21, 22, 22.75, 23.5, 24.5, 25):
        p = [m / grav(x) for m in (4e7, 1e8, 1e9)]
        print(x, f"{grav(x):.1e} |", *(f"{q:.2g}" for q in p), "|", *(f"{q * q * top(x):.1e}" if q <= 1 else "-" for q in p))
    print("highest 1/alpha for 4e7, 1e8, 1e9 GeV with P = 1:", [round(float(next(x for x in np.arange(15, 30, .05) if grav(x) < m)), 1) for m in (4e7, 1e8, 1e9)])
    print("powers of ten asked: 5/3 colour - hypercharge, colour alone; gauginos at 3 TeV, then those of the brake")
    for ms, x in ((4e7, 24), (1e8, 22.75), (1e9, 21.5)):
        a, b = need(ms, x, False), need(ms, x)
        print(f"{ms:.0e} {x}:", *(round(float(v), 1) for v in (5 / 3 * a[2] - a[0], a[2], 5 / 3 * b[2] - b[0], b[2])))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
