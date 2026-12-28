# ruff: noqa: E501
r"""The Higgs mass as a check of m_S (task m15-window): quartic coupling of the Standard Model run up from the measured masses, against the value (g^2 + g'^2) cos^2(2 beta) / 8 that superpartners at m_S fix.

V = lambda |H|^4.  One loop complete, two loops only the terms with the strong and top couplings and lambda; no thresholds at m_S.  Inputs at 173 GeV: lambda 0.126, y_t 0.937, g_3 1.167, g 0.648, g' 0.359.
The strip gives the error of the method: y_t moved by 0.006 (about 1 GeV in the top mass).
Run: python FILE OUT.json
"""

import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

K = 1 / 16 / np.pi**2
START = (0.359, 0.648, 1.167, 0.937, 0.126)


def beta(_, v):
    a, b, c, t, q = v
    return [K * 41 / 6 * a**3, -K * 19 / 6 * b**3, K * c**3 * (-7 + K * (-26 * c**2 - 2 * t**2)), K * t * (4.5 * t**2 - 8 * c**2 - 2.25 * b**2 - 17 / 12 * a**2 + K * (-12 * t**4 + 36 * t**2 * c**2 - 108 * c**4 + 6 * q**2 - 12 * q * t**2)),
            K * (24 * q**2 - 6 * t**4 + 3 / 8 * (2 * b**4 + (a**2 + b**2) ** 2) + q * (12 * t**2 - 9 * b**2 - 3 * a**2) + K * (30 * t**6 - 32 * c**2 * t**4 - 3 * q * t**4 + 80 * q * c**2 * t**2 - 144 * q**2 * t**2 - 312 * q**3))]


def at(ms, dy=0.0):
    """(lambda, largest value from superpartners, cos^2 2 beta needed) at m_S."""
    s = np.array(START) + [0, 0, 0, dy, 0]
    a, b, _, _, q = solve_ivp(beta, (np.log(173), np.log(ms)), s, rtol=1e-9).y[:, -1]
    top = (a**2 + b**2) / 8
    return float(q), float(top), float(q / top)


if __name__ == "__main__":
    res = {}
    for ms in (3e3, 1e4, 1e5, 1e6, 2e6, 1e7, 1e8, 4e8, 1e9, 1e10):
        r = [at(ms, d) for d in (-0.006, 0, 0.006)]
        res[f"{ms:.0e}"] = {"lambda": round(r[1][0], 4), "largest from superpartners": round(r[1][1], 4), "cos^2(2 beta) needed": [round(x[2], 2) for x in r], "tan beta": round(float(np.tan(np.arccos(-np.sqrt(r[1][2])) / 2)), 2) if 0 <= r[1][2] <= 1 else None}
        print(ms, res[f"{ms:.0e}"])
    json.dump(res, open(sys.argv[1], "w"), indent=1)
