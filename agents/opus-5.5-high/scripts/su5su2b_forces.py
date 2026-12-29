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


def run(row, m, ms, susy=SUSY):
    """Inverse couplings at the string scale ms (GeV)."""
    k = 2 * np.pi
    out = START - SM / k * np.log(susy / MZ) - MSSM / k * np.log(ms / susy)
    out = out - np.array([0, 2, 3]) / k * np.log(ms / m)
    for name, b in B.items():
        for x in sorted(row[name])[1 if name == "doublets" else 0 :]:
            out = out - np.array(b) / k * max(-np.log(max(x, 1e-12)), 0)
    for name, b in (("octet", (0, 0, 3)), ("triplet", (0, 2, 0)), ("X", (5, 3, 2))):
        out = out - 2 * np.array(b) / k * max(-np.log(row["24"][name]), 0)
    return out


def scale(row, m, susy=SUSY):
    """String scale that agrees with the coupling found there."""
    ms = 6e17
    for _ in range(200):
        a = run(row, m, ms, susy).mean()
        if a < 0.3:
            return ms, None
        ms = (ms * string_scale(a)) ** 0.5
    return ms, run(row, m, ms, susy)


def best(row, susy):
    """(spread, susy, m, scale, inverse couplings) of the best m, with 1/alpha above 1."""
    out = None
    for s in susy:
        for m in np.geomspace(s, 1e15, 40):
            ms, a = scale(row, m, s)
            if a is not None and a.min() > 1 and (out is None or np.ptp(a) < out[0]):
                out = np.ptp(a), s, m, ms, a
    return out


def main(path):
    for row in json.load(open(path)):
        if row["doublets"][0] > 1e-9 or row["doublets"][1] < 1e-6:
            continue
        print("seed", row["seed"], "A1-", round(row["vevs"]["A1-"], 3))
        for name, grid in (("3 TeV", [SUSY]), ("free", np.geomspace(1e3, 1e8, 11))):
            z = best(row, grid)
            if z is None:
                print("   superpartners", name, ": too strong")
                continue
            print(
                f"   superpartners {name}: {z[1]:.1e}, m {z[2]:.1e}, scale {z[3]:.1e},",
                f"1/alpha {z[4].round(2)}, spread {z[0]:.2f}",
            )


if __name__ == "__main__":
    main(sys.argv[1])
