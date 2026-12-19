"""Global split-MSSM mass-width certificate for the threshold-complete R474 point."""

import json
import sys
from math import exp, log, pi
from pathlib import Path

import numpy as np
from astra18_split_fit import MZ, SM, V, target, witness
from scipy.optimize import brentq

FACES = ((np.array([-3, 3, 8]), 5, -54, 32, 3), (np.array([-3, 3, 2]), -1, -36, 8, 6))


def width_bound(u, levels, delta, floor, face):
    n, p, q, base, spread = face
    _, t, residual = target(u, levels, delta)
    span = t - log(floor / MZ)
    projections = n @ V
    a = max(0, sum(projections))
    s = sum(max(0, b) for b in projections)
    assert np.allclose([n @ levels, n @ SM + a, a, s - a], [p, q, base, spread])
    return (n @ residual - span * a) / spread


def check(table):
    (row,) = json.loads(table.read_text())["r474_full"]
    result = row["result"]
    assert row["pair"] == [4, 2] and result["ky"] == "2"
    assert row["p"] == [[0, 1, 2, 0], [0, 2, 0, 0, 0, 0], [0] * 6]
    delta = np.asarray(result["delta_total"]) / (4 * pi)
    levels = np.array([2.0, 1.0, 1.0])
    for floor, bracket in ((MZ, (23, 24)), (1e3, (25, 26))):

        def w(u, face, floor=floor):
            return width_bound(u, levels, delta, floor, face)

        # The first bound decreases for u>=1. The second increases to
        # the right of this bracket; their common value is a global lower bound.
        u = brentq(lambda z: w(z, FACES[0]) - w(z, FACES[1]), *bracket)
        best = w(u, FACES[0])
        assert abs(best - w(u, FACES[1])) < 1e-8
        masses, _ = witness(u, levels, delta, floor)
        actual = log(max(masses) / min(masses))
        assert abs(actual - best) < 1e-8
        assert abs(min(masses) / floor - 1) < 1e-9
        assert 21.72 < best < 26.68
        print("floor, u, optimal log-width, optimal mass ratio:", floor, u, best, exp(best))
        print("optimal masses in GeV:", masses)


if __name__ == "__main__":
    check(Path(sys.argv[1]))
