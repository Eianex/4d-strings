"""Integration 45: the bounds of relations-11 with one extra force boson below the string scale.

In these contents the Standard Model sits inside a larger group; its boson eats one pair of kind e.
relations11.py puts that boson at the string scale.  When lighter, its massive vector multiplet
counts as -2 pairs of kind e.  The miss here uses the real number of pairs, so it is a little above
the 2.25 of relations11.py, a bound for any number of them.
Run: python relations11_vector.py   (one loop, k_Y = 5/3)
"""

import json
from math import exp, log
from pathlib import Path

import numpy as np
import relations4_forces as forces
from triangle import string_mass, target

forces.B["V"] = -2 * np.array([float(z) for z in forces.B["e"]])


def best(heavy):
    """(least miss, 1/alpha, superpartner scale, scale of the boson) over a grid."""
    out = (99.0,)
    for x in np.arange(4, 45.1, 1):
        for ms in (1e3, 3e3, 1e4):
            r = forces.least(heavy, {}, x, ms, None)
            if r and r[0] < out[0]:
                out = (r[0], float(x), ms, string_mass(x) * exp(-r[1].get("V", 0)))
    return out


def main():
    data = Path(__file__).resolve().parents[1] / "data/relations11.json"
    rows = json.loads(data.read_text())["lines"]["relation without heavy masses"]
    for c in rows:
        a, b = best(c["heavy"]), best(c["heavy"] | {"V": 1})
        print(f"{c['key']} boson at M_s: miss {a[0]:.2f}; free: {b[0]:.2f} at {b[3]:.0e} GeV")
    for ms in (3e3, 1e9, 1e11, 1e13):  # one light Q, heavy d, L, e: e0 < 0 asks for the boson
        big = string_mass(16.0)
        t = target(big, ms)
        z = log(big / ms)
        print(f"m_S {ms:.0e}: sum e - 2 V = {2 * z - t.sum():.1f}, sum d - L = {z - t[1]:.1f}")


if __name__ == "__main__":
    main()
