# ruff: noqa: E501
"""Two-loop forces of T3 at contents fixed by a symmetry, no string thresholds, nothing fitted (task t3-point-a).

k = (1, 1, 5/3) for (colour, weak, Y).  Standard Model at two loops from M_t (inputs of a2cubed_two_loops.py: eqs. (57)-(60) of arXiv:1307.3536), then every
superpartner and every extra pair at m_S, MSSM and extras at two loops with the Yukawas of the third family at one loop.  At m_S the couplings go from MS to DR.
String scale M = 5.27e17 GeV g.  miss = half the spread of 1/alpha_3, 1/alpha_2, (1/alpha_Y) 3/5 there, the same measure as t3_vacuum_forces.py.
Run: python FILE
"""

from math import atan, cos, log, pi, sin, sqrt

import numpy as np
from a2cubed_two_loops import (
    C_MSSM,
    C_SM,
    CG,
    G_MSSM,
    G_SM,
    MSSM,
    OLD,
    SM,
    Y_MSSM,
    Y_SM,
    inputs,
    piece,
    plus,
)

K = np.array([1, 1, 5 / 3])
PAIR = {  # (colour, weak, 6 Y, chiral multiplets)
    "f": (1, 1, 3, 2), "n": (1, 2, 0, 2), "t": (3, 1, 1, 2), "d": (3, 1, 2, 2), "L": (1, 2, 3, 2), "u": (3, 1, 4, 2), "e": (1, 1, 6, 2),
}  # fmt: skip


def content(x):
    out = MSSM
    for k, n in x.items():
        for _ in range(n):
            out = plus(out, piece(*PAIR[k], "f"), piece(*PAIR[k], "s"))
    return out


def run(y, t0, t1, part, c, g, m, loops, steps=400):
    """y = 1/alpha_(3, 2, Y), then the Yukawas of top, bottom, tau.  B includes the gaugino Yukawa pieces once superpartners are there."""
    b, two = part[0], part[1] - part[2]

    def f(y):
        a = 1 / y[:3]
        h = y[3:] ** 2 / (4 * pi)
        d = -(b + (loops > 1) * (two @ a / (4 * pi) - c.T @ h / (4 * pi))) / (2 * pi)
        return np.r_[d, y[3:] * (m @ h - g @ a) / (4 * pi)]

    s = (t1 - t0) / steps
    for _ in range(steps):
        k1 = f(y)
        k2 = f(y + s / 2 * k1)
        k3 = f(y + s / 2 * k2)
        y = y + s / 6 * (k1 + 2 * k2 + 2 * k3 + f(y + s * k3))
    return y


def miss(x, ms, loops=2, tanb=10.0, yukawa=True, start=None, dr=True, kk=K):
    t, y = start or inputs()
    y = np.array(y, float) * np.r_[1, 1, 1, [float(yukawa)] * 3]
    y = run(y, t, log(ms), SM, C_SM, G_SM, Y_SM, loops)
    if dr and loops > 1:
        y[:3] -= CG / (12 * pi)
    b = atan(tanb)
    y[3:] /= np.array([sin(b), cos(b), cos(b)])
    part, ln = content(x), log(4e17)
    for _ in range(12):
        z = run(y, log(ms), ln, part, C_MSSM, G_MSSM, Y_MSSM, loops)
        v = z[:3] / kk
        a = (v.max() + v.min()) / 2
        ln = log(5.27e17 * sqrt(4 * pi / a))
    return (v.max() - v.min()) / 2, v, np.exp(ln), z[3] ** 2 / (4 * pi) * a


if __name__ == "__main__":
    cases = {"MSSM only": {}, "A: one (1,2)_0 pair, one (3,1)_1/6 pair": {"n": 1, "t": 1}, "one pair +-1/2": {"f": 1}, "two pairs +-1/2": {"f": 2}, "one pair +-1/2, one (1,2)_0, one triplet": {"f": 1, "n": 1, "t": 1}}
    for name, x in cases.items():
        print(name)
        for ms in (1e3, 3e3, 1e4):
            one, two, yuk = miss(x, ms, 1, start=OLD, yukawa=False), miss(x, ms), miss(x, ms, yukawa=False)
            print(f"  m_S {ms:.0e}: one loop {one[0]:.2f} | two loops {two[0]:.2f}, without Yukawas {yuk[0]:.2f} | 1/alpha_3, 1/alpha_2, (1/alpha_Y) 3/5 = {np.round(two[1], 2)} M {two[2]:.1e} | tan beta 2 and 50: {miss(x, ms, tanb=2.0)[0]:.2f} {miss(x, ms, tanb=50.0)[0]:.2f}")
