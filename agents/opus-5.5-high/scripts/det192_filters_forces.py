# ruff: noqa: E501
"""One-loop forces of 28:666 (entry 129) with the octet at the superpartner scale m_S, as its triality asks.

Levels (2, 2, 10/3), all other pairs at M_s = 5.27e17 g GeV except n_L lepton-doublet pairs and n_d down pairs at one common
mass m. Lists the (m_S, m) with a miss of 0.5 or less in 1/alpha. No thresholds, no two loops, broken vectors at M_s.
Run: python FILE [greatest n_L] [greatest n_d]
"""

import sys
from math import log, pi, sqrt

import numpy as np

MZ, INV = 91.19, np.array([59.0, 29.57, 1 / 0.118])
SM, SUSY = np.array([4.1, -19 / 6, -7]), np.array([6.6, 1, -3])
DL, DD, D8 = np.array([.6, 1, 0]), np.array([.4, 0, 1]), np.array([0, 0, 3])


def miss(ms, m, nl, nd, x):
    big = 5.27e17 * sqrt(8 * pi / x)                              # alpha_i^-1 = k_i / alpha_st = 2 / alpha_st = x
    r = INV - SM * log(ms / MZ) / 2 / pi - (SUSY + D8) * log(big / ms) / 2 / pi - (nl * DL + nd * DD) * log(big / max(m, ms)) / 2 / pi
    return (r - x).max() - (r - x).min(), np.abs(r - x).max()


if __name__ == "__main__":
    top = [int(z) for z in sys.argv[1:]] or [3, 0]
    for nl in range(top[0] + 1):
        for nd in range(top[1] + 1):
            ok = [(round(miss(10**s, 10**m, nl, nd, x)[1], 2), float(s), float(m), float(x)) for s in np.arange(3, 13.1, .25) for m in np.arange(s, 17.6, .25)
                  for x in np.arange(3, 45, .5) if miss(10**s, 10**m, nl, nd, x)[1] < .5]
            if ok:
                print(nl, nd, "log m_S", min(z[1] for z in ok), max(z[1] for z in ok), "log m", min(z[2] for z in ok), max(z[2] for z in ok), "best (miss, log m_S, log m, 1/alpha)", min(ok), flush=True)
            else:
                print(nl, nd, "no solution", flush=True)
