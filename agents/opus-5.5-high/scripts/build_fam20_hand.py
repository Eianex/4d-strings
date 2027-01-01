# ruff: noqa: E501, E731, E741
"""build-fam20, part by hand (report build-fam20.md, section A)

btau : m_b = m_tau at MR run down at one loop without superpartners (known particles; extra coloured fermions of D20 at their own masses); the ratio at the Z against the data, and the ratio needed at MR
life : smallest coupling, or largest energy of a four-fermion operator, that lets a heavy quark of mass m decay in 0.1 and 1 second
"""
import math
import sys

import numpy as np

W = 16 * math.pi**2
V = 174.1
Z = 91.19
G = np.sqrt(4 * math.pi / np.array([59.01, 29.59, 8.45]))                      # g1 (5/3), g2, g3 at the Z
MB, MTAU, MT = 2.85, 1.746, 171.                                             # running masses at the Z, GeV (top: about 171)
HBAR = 6.582e-25


def slope(y, g, more):
    """d/dlnE of ln yt, ln yb, ln ytau and of the g; more: added (b1, b2, b3) of the extra fermions"""
    t, b, l = y
    S = 3 * t * t + 3 * b * b + l * l
    a = g * g
    d = np.array([S + 1.5 * (t * t - b * b) - (17 / 20 * a[0] + 9 / 4 * a[1] + 8 * a[2]), S + 1.5 * (b * b - t * t) - (a[0] / 4 + 9 / 4 * a[1] + 8 * a[2]), S + 1.5 * l * l - 9 / 4 * (a[0] + a[1])]) / W
    return y * d, g**3 * (np.array([41 / 10, -19 / 6, -7.]) + more) / W


def run(y, E0, E1, g, extra):
    """extra: list of (mass, (b1, b2, b3))"""
    n = 4000
    h = math.log(E1 / E0) / n
    for k in range(n):
        E = E0 * math.exp(h * k)
        m = sum((np.array(b) for M, b in extra if E > M), np.zeros(3))
        a, c = slope(y, g, m)
        a2, c2 = slope(y + h / 2 * a, g + h / 2 * c, m)
        y, g = y + h * a2, g + h * c2
    return y, g


PAIR = {"d": (4 / 15, 0, 2 / 3), "L": (2 / 5, 2 / 3, 0), "Q": (2 / 15, 2, 4 / 3), "u": (16 / 15, 0, 2 / 3), "e": (4 / 5, 0, 0)}


def btau():
    from scipy.optimize import brentq
    low = np.array([MT, MB, MTAU]) / V
    D20 = [(7e5, PAIR["d"]), (2e6, PAIR["d"]), (6e6, PAIR["Q"]), (7e5, PAIR["u"]), (7e5, PAIR["e"])]
    for nm, X in (("known particles", []), ("with the light pairs of D20", D20)):
        for MR in (5e10, 1e12, 2e13):
            up, g = run(low, Z, MR, G, X)

            def miss(b, up=up, g=g, MR=MR, X=X):
                """b(MR) that gives the measured tau with b = tau at MR"""
                return run(np.array([up[0], b, b]), MR, Z, g, X)[0][2] * V - MTAU
            b = brentq(miss, up[2] / 3, up[2] * 3)
            dn, _ = run(np.array([up[0], b, b]), MR, Z, g, X)
            print(f"{nm:28s} MR {MR:.0e}: data run up m_b/m_tau at MR = {up[1] / up[2]:.2f} | equal at MR gives m_b(MZ) = {dn[1] * V:.2f} GeV against {MB} : {100 * (dn[1] * V / MB - 1):+.0f} %, m_b/m_tau at the Z {dn[1] / dn[2]:.2f} against {MB / MTAU:.2f} | y_t(MR) {up[0]:.2f}, y_b/y_t at MR needed {up[1] / up[0]:.4f}, y_tau/y_t {up[2] / up[0]:.4f}")


def life():
    for m in (1e4, 7e5, 6e6):
        for t in (.1, 1.):
            y = math.sqrt(16 * math.pi * HBAR / (m * t))
            L = (m**5 / (192 * math.pi**3) / (HBAR / t))**.25
            print(f"m {m:.0e} GeV, life {t} s: coupling to (light quark)(Higgs) above {y:.0e}; or a four-fermion operator 1/L^2 with L below {L:.0e} GeV")


if __name__ == "__main__":
    {"btau": btau, "life": life}[sys.argv[1]]()
