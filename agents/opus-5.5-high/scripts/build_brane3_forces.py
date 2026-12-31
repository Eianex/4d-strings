# ruff: noqa: E501, E701, E702, E731, E741, UP031, B023
r"""BUILD-brane3, step 1: do the forces of the three-branes at C^3/Z_3 fit with (m, M_s) and nothing else?  (R17910 to R17914)

At the point 1/alpha_3 = 1/alpha_2 = X and 1/alpha_Y = 11/3 X. One loop first, then two loops with the first-order quark coupling y = g(M_s).
Sum rule used: S = 1/alpha_Y - 3/alpha_2 - (2/3)/alpha_3, zero at M_s because 11/3 - 3 - 2/3 = 0.
Run: python build_brane3_forces.py   (seconds; writes nothing, prints)
"""

from fractions import Fraction as F

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

MZ, PI2 = 91.1876, 2 * np.pi
MEAS = np.array([(1 - 0.23122) * 127.951, 0.23122 * 127.951, 1 / 0.1180])  # Y, 2, 3
SM = (F(41, 6), F(-19, 6), F(-7))


def combo(b):
    """Slopes of (S, 1/a2 - 1/a3) in units of ln/2 pi."""
    y, two, three = b
    return y - 3 * two - F(2, 3) * three, two - three


def ms(n, d=0, r=0, left=0):
    """Superpartners, only our forces: n Higgs pairs, d triplet pairs, r e^c pairs, left further lepton doublet pairs."""
    return (F(10) + n + F(2, 3) * d + 2 * r + left, F(n + left), F(-3 + d))


def lr(n=3, d=0, r=0, left=0):
    """Superpartners, left-right: n bidoublets. First entry = b_R + b_(B-L)/4."""
    return (F(n + r) + 4 + F(2, 3) * d + r + left, F(n + left), F(-3 + d))


def two_steps(low, high):
    """ln(m/MZ), ln(Ms/m), X from the two conditions at one loop."""
    s0, d0 = MEAS[0] - 3 * MEAS[1] - 2 / 3 * MEAS[2], MEAS[1] - MEAS[2]
    m = np.array([[float(x) for x in combo(low)], [float(x) for x in combo(high)]]).T
    if abs(np.linalg.det(m)) < 1e-9:
        return None
    a, b = np.linalg.solve(m, PI2 * np.array([s0, d0]))
    x = MEAS[2] - (float(low[2]) * a + float(high[2]) * b) / PI2
    return a, b, x


# ---- two loops ----
def fields(kind, d=0):
    """(multiplicity, dims (3, 2L, 2R), charge) of chiral fields; charge = Y or (B-L)/2."""
    if kind == "lr":
        f = [(3, (3, 2, 1), 1 / 6), (3, (3, 1, 2), -1 / 6), (3, (1, 2, 2), 0), (3, (1, 2, 1), -1 / 2), (3, (1, 1, 2), 1 / 2)]
        return f + [(2 * d, (3, 1, 1), 1 / 3)]
    f = [(3, (3, 2, 1), 1 / 6), (3, (3, 1, 1), -2 / 3), (3, (3, 1, 1), 1 / 3), (3, (1, 2, 1), -1 / 2), (3, (1, 1, 1), 1)]
    return f + [(2, (1, 2, 1), 1 / 2)]


def slopes(kind, ai, y2, d=0):
    """d(1/alpha)/dt for (U1, 2L, 2R, 3) and d ln y / dt; exact-in-one-loop-gamma form (NSVZ numerator, two-loop denominator)."""
    al = 1 / np.array(ai)
    nn = {0: 1, 1: 2, 2: 2, 3: 3}
    tot = np.zeros(4)
    gam = []
    for i, (mult, (c, l2, r2), q) in enumerate(fields(kind, d)):
        cas = [q * q, 0.75 * (l2 == 2), 0.75 * (r2 == 2), 4 / 3 * (c == 3)]
        g = -2 * 4 * np.pi * sum(al[k] * cas[k] for k in range(4))
        if kind == "lr" and i < 3:
            g += y2 * (4 if i < 2 else 6)  # two orderings of epsilon times the free index
        g /= 16 * np.pi**2
        gam.append(g)
        dim = c * l2 * r2
        t = [dim * q * q, 0.5 * dim / 2 * (l2 == 2), 0.5 * dim / 2 * (r2 == 2), 0.5 * dim / 3 * (c == 3)]
        tot += mult * np.array(t) * (1 - 2 * g)
    out = []
    for k in range(4):
        cg = nn[k] if k else 0
        out.append(-(tot[k] - 3 * cg) / (1 - cg * al[k] / PI2) / PI2 if not (k == 2 and kind != "lr") else 0.0)
    return np.array(out), sum(gam[:3]) if kind == "lr" else 0.0


B2SM = np.array([[199 / 18, 9 / 2, 44 / 3], [3 / 2, 35 / 6, 12], [11 / 6, 9 / 2, -26]])


def run_sm(t):
    def f(_, a):
        al = 1 / a
        top = np.array([17 / 6, 3 / 2, 2.0]) * 0.8**2 / (16 * np.pi**2)
        return -(np.array([float(x) for x in SM]) + B2SM @ al / (4 * np.pi) - top) / PI2

    return solve_ivp(f, (0, t), MEAS, rtol=1e-9).y[:, -1]


def close(t, d=0, tT=None):
    """m = M_R = MZ e^t. Run to a2 = a3 with y(M_s) = g. Returns S at the meeting, ln(Ms/m), X."""
    a = run_sm(t)
    start = [a[0] - a[1], a[1], a[1], a[2]]

    def f(s, v):
        dd = d if tT is None or s > tT else 0
        r, g = slopes("lr", v[:4], np.exp(2 * v[4]), dd)
        return [*r, g]

    def meet(_, v):
        return v[1] - v[3]

    def blow(_, v):
        return v[4] - 1.5

    meet.terminal = blow.terminal = True

    def shot(lny):
        return solve_ivp(f, (0, 80), [*start, lny], events=(meet, blow), rtol=1e-8)

    def off(lny):
        sol = shot(lny)
        if len(sol.t_events[1]):
            return 5.0
        assert len(sol.t_events[0]), "2 and 3 do not meet"
        return sol.y[4, -1] - 0.5 * np.log(4 * np.pi / sol.y[1, -1])

    lny = brentq(off, np.log(0.05), np.log(2), xtol=1e-6)
    sol = shot(lny - 2e-6)
    v = sol.y[:, -1]
    return v[0] - 8 / 3 * v[1], sol.t[-1], v[1]


if __name__ == "__main__":
    s0 = MEAS[0] - 3 * MEAS[1] - 2 / 3 * MEAS[2]
    print("measured at MZ: 1/a_Y %.2f  1/a_2 %.2f  1/a_3 %.2f ; S = %.2f" % (*MEAS, s0))
    print("\nslopes of S and of (1/a2 - 1/a3); full 7-brane sets leave S unchanged only in the left-right content")
    for name, b in [("SM", SM), ("our forces, 3 Higgs pairs", ms(3)), ("  + 3 triplet pairs", ms(3, d=3)), ("our forces, 1 Higgs pair", ms(1)), ("left-right, 3 bidoublets", lr()), ("  + 3 triplet pairs", lr(d=3)), ("  + 1 pair of right doublets", lr(r=1)), ("  + 1 pair of left doublets", lr(left=1)), ("  + one of each", lr(d=1, r=1, left=1))]:
        print("  %-32s %s" % (name, " ".join("%7s" % x for x in combo(b))))
    print("\none loop, one scale m for superpartners (and right-handed force), nothing else")
    for name, hi in [("our forces, 3 Higgs pairs", ms(3)), ("our forces, 3 + 3 triplets", ms(3, d=3)), ("left-right", lr()), ("left-right + 3 triplets", lr(d=3)), ("left-right + 1 right pair", lr(r=1)), ("left-right + 1 left pair", lr(left=1)), ("left-right + 2 left pairs", lr(left=2)), ("left-right + 3 left pairs", lr(left=3))]:
        r = two_steps(SM, hi)
        a, b, x = r
        ok = "" if a > 0 and b > 0 else "   NO: a scale out of order"
        print("  %-28s ln(m/MZ) %6.2f  ln(Ms/m) %6.2f  m %.3g  Ms %.3g GeV  X %.1f%s" % (name, a, b, MZ * np.exp(a), MZ * np.exp(a + b), x, ok))
    print("\nleft-right with superpartners at m and the right force at M_R (one Higgs pair in between): S left over at M_s, one loop")
    for m in (91.19, 300, 1000, 2000):
        print("  m %6.0f: " % m, end="")
        for mr in (1000, 5000, 10000):
            if mr >= m:
                s = s0 - (21 * np.log(m / MZ) + float(combo(ms(1))[0]) * np.log(mr / m)) / PI2
                print(" M_R %5d %6.2f" % (mr, s), end="")
        print()
    print("\ntwo loops, y(M_s) = g, m = M_R")
    t = brentq(lambda t: close(t)[0], 0.1, 3.5, xtol=1e-3)
    s, b, x = close(t)
    print("  own content: m %.0f GeV, Ms %.3g GeV, X %.2f, g_s = 1/(3X) = 1/%.0f" % (MZ * np.exp(t), MZ * np.exp(t + b), x, 3 * x))
    for tT in (5, 12, 18):
        t = brentq(lambda t, tT=tT: close(t, 3, tT)[0], 0.1, 3.5, xtol=1e-3)
        s, b, x = close(t, 3, tT)
        print("  3 triplet pairs at %.1e: m %.0f GeV, Ms %.3g GeV, X %.2f" % (MZ * np.exp(t + tT), MZ * np.exp(t), MZ * np.exp(t + b), x))
    for m in (1000, 2000, 5000, 10000):
        s, b, x = close(np.log(m / MZ))
        print("  m = M_R = %5d GeV: S left %.2f, Ms %.2g, X %.1f" % (m, s, m * np.exp(b), x))
    for da in (-0.0009, 0.0009):
        MEAS[2] = 1 / (0.1180 + da)
        t = brentq(lambda t: close(t)[0], 0.1, 3.5, xtol=1e-3)
        print("  alpha_3(MZ) = %.4f: m %.0f GeV" % (0.118 + da, MZ * np.exp(t)))
