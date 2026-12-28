# ruff: noqa: E501, E741
r"""Cubic couplings of three massless scalars at tree level in the stored half-turn strings of origin-22  (task nosusy-quarter, review of nosusy-half).

Rule: w1 + w2 + w3 = 0 and k1 + k2 + k3 = - f, f in the supercurrent (+-e_i ; +-e_j ; +-r_b), (i, j) the two axes of plane b in the Cartan of each construction.
Run: python FILE
"""
import itertools
from collections import Counter

import nosusy_quarter as nq
import numpy as np
from nosusy_half_points import build, stored


def current(M):
    """Half turn."""
    pairs = [(0, 3), (1, 4), (2, 5)] if abs(M.sh[0][1][0] - .5) < 1e-6 else [(0, 1), (2, 3), (4, 5)]
    e = np.eye(10)
    return np.array([x * e[i] + y * e[j] + z * e[7 + b] for b, (i, j) in enumerate(pairs) for x, y, z in itertools.product((1, -1), repeat=3)])


if __name__ == "__main__":
    tot = Counter()
    for pt, r in stored():
        M = build(r)
        F = current(M)
        assert np.abs(F @ np.r_[M.sh[0][1], M.sh[0][2]] % 1).max() < 1e-6 or np.abs(F @ np.r_[M.sh[0][1], M.sh[0][2]] - np.round(F @ np.r_[M.sh[0][1], M.sh[0][2]])).max() < 1e-6
        sc = nq.scalars(M)
        c = nq.cubic([((a[0], 0), w, k) for a, w, k in sc], F)
        tot[pt, "spectra"] += 1
        tot[pt, "with a cubic coupling"] += bool(c)
        tot[pt, "couplings"] += sum(c.values())
    for k, v in sorted(tot.items()):
        print(*k, v)
