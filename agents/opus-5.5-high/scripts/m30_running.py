# ruff: noqa: E501, E741
"""Third-family couplings at the string scale from the measured masses, one loop (task m30-couplings).  A declared range, no fit.

Standard Model below m_S, two Higgs doublets with superpartners above.  `extra` = complete 5 + 5bar pairs at M_X: they stand for the
extra pairs of M30 only through the size of the gauge couplings.  y_t, y_b, y_tau are superpotential couplings (v = 174 GeV)."""

import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

MZ, V = 91.19, 174.1
A = np.array([59.02, 29.58, 8.47])                                     # 1/alpha (5/3 normalisation) at MZ
MT, MB, MTAU = 2 * V * 0.467, 2.85, 1.746                              # running masses at MZ: y_t(MZ) = 0.934 (163 GeV at m_t), GeV
B_SM, B_S = np.array([41 / 10, -19 / 6, -7]), np.array([33 / 5, 1, -3])


def rhs(t, z, susy, extra):
    g2, (yt, yb, yl) = z[:3], z[3:]
    b = (B_S + extra) if susy else B_SM
    k = 16 * np.pi**2
    dg = 2 * b * g2**2 / k
    t2, b2, l2 = yt**2, yb**2, yl**2
    if susy:
        d = (6 * t2 + b2 - g2 @ [13 / 15, 3, 16 / 3], 6 * b2 + t2 + l2 - g2 @ [7 / 15, 3, 16 / 3], 4 * l2 + 3 * b2 - g2 @ [9 / 5, 3, 0])
    else:
        s = 3 * t2 + 3 * b2 + l2
        d = (1.5 * (t2 - b2) + s - g2 @ [17 / 20, 9 / 4, 8], 1.5 * (b2 - t2) + s - g2 @ [1 / 4, 9 / 4, 8], 1.5 * l2 + s - g2 @ [9 / 4, 9 / 4, 0])
    return np.r_[dg, np.array(d) * z[3:] / k]


def run(tanb, ms, extra=0, mx=1e13, top=3e17):
    z = np.r_[4 * np.pi / A, MT / V, MB / V, MTAU / V]
    sb, cb = np.sin(np.arctan(tanb)), np.cos(np.arctan(tanb))
    for lo, hi, susy, n in ((MZ, ms, 0, 0), (ms, max(mx, ms), 1, 0), (max(mx, ms), top, 1, extra)):
        if lo == ms:
            z[3:] /= (sb, cb, cb)
        if hi <= lo:
            continue
        s = solve_ivp(rhs, np.log([lo, hi]), z, args=(susy, n), rtol=1e-8, atol=1e-10, events=lambda t, z, *a: np.abs(z).max() - 12)
        if s.t[-1] < np.log(hi) - 1e-6 or np.abs(s.y[:, -1]).max() > 12:
            return None
        z = s.y[:, -1]
    return {"1/alpha": (4 * np.pi / z[:3]).round(2).tolist(), "y_t": z[3], "y_b": z[4], "y_tau": z[5], "b/tau": z[4] / z[5], "y_t/g3": z[3] / z[2]**.5, "y_b/g3": z[4] / z[2]**.5, "y_tau/g3": z[5] / z[2]**.5}


if __name__ == "__main__":
    out = []
    for ms in (3e3, 1e10):
        for n in (0, 5):
            for tb in (2, 10, 30, 50):
                r = run(tb, ms, n)
                out.append({"m_S": ms, "pairs at 1e13": n, "tan beta": tb, **({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} if r else {"result": "a coupling diverges"})})
                print(out[-1])
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"))
