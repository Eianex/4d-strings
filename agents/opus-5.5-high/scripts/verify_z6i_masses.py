"""Checks of the two-point functions of e6_z6i_masses for a stored model (e6_z6i_su4.py build ROW):
weight (2, 2) under tau -> -1/tau and tau -> tau + 1, and z -> -z, z -> z + 1, z + tau.
Any wrong phase between the 144 pairs (theta^a h^k, theta^b h^l) breaks them.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE ROW GROUP ...
(GROUP = 0.0 1.0 1.1 2.0 3.0 3.1)
"""

import sys
import time

import e6_z6i_masses as ms
import e6_z6i_twopoint as tp
import numpy as np


def main(row, groups):
    S = tp.Setup(row)
    S.row = row
    z, tau = np.array([.31 + .17j]), .21 + 1.07j
    for name in groups:
        fields, f = ms.group(S, name)
        if not fields:
            print(name, "no massless scalars")
            continue
        t = time.time()
        a = f(z, tau)
        t = time.time() - t
        size = np.abs(a).max()
        bad = [np.abs(b - a).max() / size for b in (
            f(z / tau, -1 / tau) / abs(tau)**4, f(z, tau + 1), f(-z, tau), f(z + 1, tau),
            f(z + tau, tau))]
        print(name, "fields", len(fields), "relative defects S, T, z -> -z, z + 1, z + tau",
              " ".join(f"{b:.0e}" for b in bad), "size", f"{size:.3g}", round(t, 1), "s",
              flush=True)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
