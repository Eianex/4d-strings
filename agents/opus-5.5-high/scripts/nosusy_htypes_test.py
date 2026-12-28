# ruff: noqa: E501
"""Checks of the task nosusy-htypes.  Run: python -m pytest -o addopts= -q FILE   (about one minute)"""
from pathlib import Path

import numpy as np
from nosusy_e6_engine import Left
from nosusy_htypes_classes import slopes
from nosusy_htypes_flat import Mass, scalars, study
from nosusy_htypes_mass import table
from nosusy_htypes_slope import E6E6E6A2A2, Parent
from nosusy_htypes_table import row
from nosusy_htypes_three import CLASSES, LINES, force

COEF = Path(__file__).parents[1] / "data/nosusy_htypes_coef.json"
L6 = Left("E6E6E6A2A2")


def test_theta_functions_agree_with_counting():
    """D5 on the three E6 and both A2 cut: 20.480 (table of nosusy-fall), and the integral does not depend on the cut in tau_2."""
    r = np.array([0, 0, 0, 1, -1, 0, 1, -1, 0]) / 2
    a = np.array([1, -1, 0]) / 2
    p = Parent(*E6E6E6A2A2, np.concatenate([r, r, r, a, a]), 0)
    assert abs(p.slope(n=8)[1] - 20.480) < 2e-3
    assert abs(p.slope(top=1.6, n=8)[1] - 20.480) < 2e-3


def test_published_slopes_and_all_classes():
    """Class 0 of two strings of nosusy-fall; the modular relations are asserted inside for the four parents."""
    r, _ = slopes(L6, (15, 120, 126, 5, 16))
    assert {(x[1], x[3]) for x in r if x[0] == 0 and x[2]} == {("A5", -11.251), ("D5", 41.482)}
    r, _ = slopes(L6, (15, 22, 47, 1, 2))
    assert {x[3] for x in r if x[0] == 1 and x[2]} == {24.721, 9.751}


def test_third_lattice():
    """A2^11: the two modular relations are asserted in row; ten A2 cut leave one entire A2 that rises."""
    assert abs(row(set(range(10)), 10)[2] - 30.981) < 2e-3


def test_masses_without_choice():
    """(3, 23, 23, 3, 3): 120 scalar weights, all with positive mass."""
    o = study(L6, (3, 23, 23, 3, 3), Mass(COEF))
    assert o["known"] and o["scalars"] == 120 and o["min smooth"] > 16 and o["all"] > 16


def test_mean_of_a_triple_is_the_slope():
    """Two independent formulas: masses of three charges with sum zero against the slope of their factor."""
    V, mass = (15, 120, 126, 5, 16), Mass(COEF)
    W, C, X, _ = scalars(L6, V)
    Q = W[C == 1]
    m = mass(table(X), 1, Q)[0]
    want = {x[3] for x in slopes(L6, V)[0] if x[0] == 1 and x[2]}
    got = {round(float(m[i] + m[j] + m[k]) / 3, 2) for i in range(len(Q)) for j in range(i) for k in range(j) if np.abs(Q[i] + Q[j] + Q[k]).max() < 1e-4}
    assert got and all(min(abs(g - w) for w in want) < .02 for g in got)


def test_letters():
    assert len(LINES) == 12 and all(sum(LINES[3 * c + k] for k in range(3)).tolist() == [1] * 9 for c in range(len(CLASSES)))
    a, b = LINES[0], LINES[3]
    third = [k for k in (6, 7, 8) if (a + b + LINES[k]).max() == 2]
    assert third and not any(force([0, 3, k]) for k in third)
