# ruff: noqa: E501, E741, UP031
"""One-loop forces of T3 (k_Y = 5/3) for contents fixed by a symmetry, and the scale of the hidden SU(3) (task t3-vacuum).

Same convention as t2_vacuum_forces.py: Standard Model up to m_S, MSSM and extra pairs above, string scale 5.27e17 GeV g, no thresholds, one loop.
miss = half the spread of 1/alpha_3, 1/alpha_2, (1/alpha_Y)/k_Y at the string scale.  Hidden SU(3): no matter, b = -9 with its gaugino.
Run: python FILE
"""

import numpy as np
from t2_vacuum_forces import EXTRA, miss

EXTRA["t"] = (2 * 3 / 36, 0, 1)  # one pair of triplets (3,1)_1/6
CONTENTS = {
    "MSSM only": {},
    "one pair of singlets +-1/2": {"f": 1},
    "minimal: one (1,2)_0 pair and one (3,1)_1/6 pair": {"n": 1, "t": 1},
    "point B (59 fields): e, u, d, 3 f, 3 n, t": {"e": 1, "u": 1, "d": 1, "f": 3, "n": 3, "t": 1},
}


def hidden_scale(alpha_inv, m, b=9):
    """Lambda = M exp(-2 pi / (b alpha)) for a pure SU(3), b = 3 N."""
    return m * np.exp(-2 * np.pi * alpha_inv / b)


if __name__ == "__main__":
    for name, x in CONTENTS.items():
        print(name)
        for ms in (1e3, 3e3, 1e4):
            f, z, m, a = miss(5 / 3, x, ms)
            lam = hidden_scale(a, m)
            print("   partners %.0e GeV: miss %.2f" % (ms, f), "1/alpha_3, 1/alpha_2, (1/alpha_Y)/k", np.round(z, 2)[::-1], "M %.1e" % m, "| hidden SU(3) scale %.1e GeV, Lambda^3/M_P^2 = %.1e GeV" % (lam, lam**3 / 2.435e18**2))
        best = min((round(float(miss(5 / 3, x, 3e3, {k: 10**a for k in x})[0]), 2), round(float(a), 1)) for a in np.arange(3, 17, 0.1)) if x else None
        print("   best common mass of the extra pairs (one chosen number), log10 GeV:", best)
