"""One loop at each point of su5su2b_point.py: where the forces meet and with what error.

Every heavy pair of the 5, 10 and 24 enters with its own mass; the last octet and weak triplet share
a free mass m.  Supersymmetry from 3 TeV; no two loops, no string thresholds, X bosons at the string
scale.  String scale at level 3 as in su5su2_forces.py.   Run: python su5su2b_forces.py POINTS.json
"""

import json
import sys

import numpy as np
from su5su2_forces import MSSM, MZ, SM, START, SUSY, string_scale

B = {"doublets": (0.6, 1, 0), "triplets": (0.4, 0, 1), "Q": (0.2, 3, 2), "u": (1.6, 0, 1)}
B |= {"e": (1.2, 0, 0)}


def run(row, m, ms):
    """Inverse couplings at the string scale ms (GeV)."""
    k = 2 * np.pi
    out = START - SM / k * np.log(SUSY / MZ) - MSSM / k * np.log(ms / SUSY)
    out = out - np.array([0, 2, 3]) / k * np.log(ms / m)
    for name, b in B.items():
        for x in sorted(row[name])[1 if name == "doublets" else 0 :]:
            out = out - np.array(b) / k * max(-np.log(max(x, 1e-12)), 0)
    for name, b in (("octet", (0, 0, 3)), ("triplet", (0, 2, 0)), ("X", (5, 3, 2))):
        out = out - 2 * np.array(b) / k * max(-np.log(row["24"][name]), 0)
    return out


def scale(row, m):
    """String scale that agrees with the coupling found there."""
    ms = 6e17
    for _ in range(200):
        a = run(row, m, ms).mean()
        if a < 0.3:
            return ms, None
        ms = (ms * string_scale(a)) ** 0.5
    return ms, run(row, m, ms)


def main(path):
    for row in json.load(open(path)):
        print("seed", row["seed"], "A1-", round(row["vevs"]["A1-"], 3))
        best = None
        for m in np.geomspace(3e3, 1e17, 60):
            ms, a = scale(row, m)
            if a is not None and (best is None or np.ptp(a) < best[0]):
                best = np.ptp(a), m, ms, a
        for m in (3e3, 1e8, 1e10, 1e12):
            ms, a = scale(row, m)
            if a is not None:
                print(f"   m {m:.0e} scale {ms:.1e}", a.round(1), "spread", round(np.ptp(a), 2))
        if best:
            print(f"   best: m {best[1]:.1e} scale {best[2]:.1e}", best[3].round(2), round(best[0], 2))
        else:
            print("   too strong before the string scale")


if __name__ == "__main__":
    main(sys.argv[1])
