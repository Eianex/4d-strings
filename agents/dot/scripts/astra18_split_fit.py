"""One-loop split-MSSM fit and mass-floor certificates for R471 and R474."""

import json
import sys
from fractions import Fraction as F
from math import log, pi, sqrt
from pathlib import Path

import numpy as np
from astra17_split_masses import bound, fields
from astra17_susy_scale import A2, A3, AY, C2, C3, KAP, MZ
from scipy.optimize import linprog

NAMES = (
    "Q scalar",
    "U scalar",
    "D scalar",
    "L scalar",
    "E scalar",
    "extra Higgs",
    "higgsinos",
    "wino",
    "gluino",
)
# Columns for masses shared by the three generations (the no-go also
# covers independent generations, since their beta vectors are identical).
V = np.array(
    [
        [1 / 6, 4 / 3, 1 / 3, 1 / 2, 1.0, 1 / 6, 2 / 3, 0.0, 0.0],
        [1.5, 0.0, 0.0, 1 / 2, 0.0, 1 / 6, 2 / 3, 4 / 3, 0.0],
        [1.0, 1 / 2, 1 / 2, 0.0, 0.0, 0.0, 0.0, 0.0, 2.0],
    ]
)
SM = np.array([41 / 6, -19 / 6, -7.0])
MEAS = np.array([AY, A2, A3])
SCHEME = np.array([0.0, C2, C3])


def target(u, levels, delta):
    ms = KAP * sqrt(4 * pi / u)
    t = log(ms / MZ)
    residual = 2 * pi * (MEAS - SCHEME - levels * (u + delta)) - SM * t
    return ms, t, residual


def witness(u, levels, delta, floor):
    # For this fixed u solve linearly in x_i = log(M_string/M_i).
    # Minimize log mass spread to obtain a concrete reproducible solution;
    # no claim of global optimality over u.
    ms, t, wanted = target(u, levels, delta)
    span = t - log(floor / MZ)
    ident, ones, zeros = np.eye(9), np.ones((9, 1)), np.zeros((9, 1))
    limits = np.block([[ident, -ones, zeros], [-ident, zeros, ones]])
    fit = linprog(
        [0] * 9 + [1, -1],
        A_ub=limits,
        b_ub=np.zeros(18),
        A_eq=np.hstack([V, np.zeros((3, 2))]),
        b_eq=wanted,
        bounds=[(0, span)] * 11,
        method="highs",
    )
    assert fit.success
    masses = ms * np.exp(-fit.x[:9])
    # Compute the measured observables independently from the masses.
    reconstructed = levels * (u + delta) + SCHEME + (SM * t + V @ np.log(ms / masses)) / (2 * pi)
    assert np.max(abs(reconstructed - MEAS)) < 1e-8
    assert np.min(masses) >= floor - 1e-8 and np.max(masses) < ms
    return masses, reconstructed


def exclude_high_floor(levels, delta):
    # h_n(u) <= 0 necessary for all masses above 10 TeV. For u below
    # the pivot use n=(-3,3,8): h'=-10*pi-51/(2*u)<0. For u above
    # use n=(-3,3,2): h'=2*pi-30/(2*u)>0. Both h(pivot)>0.
    pivot = 27.17
    _, t, wanted = target(pivot, levels, delta)
    span = t - log(1e4 / MZ)
    for n, a, b in ((np.array([-3, 3, 8]), 5, -51), (np.array([-3, 3, 2]), -1, -30)):
        support = np.maximum(0, n @ V).sum()
        assert abs(n @ levels - a) < 1e-10
        assert abs(n @ SM + support - b) < 1e-10
        margin = n @ wanted - span * support
        assert margin > 0.9
        print("10 TeV exclusion, pivot and face margin:", pivot, margin)


def check(table):
    beta = list(fields())
    assert np.allclose(V[:2].sum(axis=1), [float(sum(v)) for v in zip(*beta, strict=True)])
    assert np.allclose(SM + V.sum(axis=1), [11, 1, -3])
    data = json.loads(table.read_text())
    (row,) = data["r474_full"]
    result = row["result"]
    assert result["ky"] == "2"
    assert row["pair"] == [4, 2] and row["p"] == [[0, 1, 2, 0], [0, 2, 0, 0, 0, 0], [0] * 6]
    delta = np.asarray(result["delta_total"]) / (4 * pi)
    levels = np.array([2.0, 1.0, 1.0])
    masses, measured = witness(27.0, levels, delta, 1e3)
    print("R474 split masses (GeV)", dict(zip(NAMES, masses, strict=True)))
    print("observables (sin2, alpha_s):", measured[1] / sum(measured[:2]), 1 / measured[2])
    exclude_high_floor(levels, delta)
    assert [r["result"]["ky"] for r in data["r470"]["full"]] == ["7/3", "37/15"]
    for row in data["r470"]["full"]:
        r = row["result"]
        dy, dw, _ = np.asarray(r["delta_total"]) / (4 * pi)
        top, _ = bound(dy, dw)
        assert 1.58 < top < 2.09 < F(r["ky"])
        print("Excluded R471 level; electroweak ceiling:", r["ky"], top)


if __name__ == "__main__":
    check(Path(sys.argv[1]))
