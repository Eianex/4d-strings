# ruff: noqa: E402, E501
"""Targeted test of task copies-masses: python -m pytest -o addopts= agents/opus-5.5-high/scripts/copies_masses_test.py"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).parent)]

import copies_masses_asym as asym
import copies_masses_classes as cl
import copies_masses_fit as fit
from planes_fraction_fit import observables

DATA = Path(__file__).parents[1] / "data"


def test_exact_copies_do_not_mix():
    """Exact cyclic symmetry: free masses, mixing equal to a permutation."""
    rng = np.random.default_rng(0)
    S = np.roll(np.eye(3), 1, 0)
    A, B = (sum(c * np.linalg.matrix_power(S, k) for k, c in enumerate(rng.normal(size=3) + 1j * rng.normal(size=3))) for _ in range(2))
    K = observables(A, B)[2]
    assert np.allclose(np.sort(K, 1), [0, 0, 1], atol=1e-7)


def test_three_points_texture_has_no_mixing_at_both_ends():
    """r = 0 and r = 1: the rotation of the left quarks does not depend on the direction of the Higgs."""
    rng = np.random.default_rng(1)
    for r in (0, 1):
        A, B = (fit.mass(rng.normal(size=3) + 1j * rng.normal(size=3), r) for _ in range(2))
        assert np.allclose(np.sort(observables(A, B)[2], 1), [0, 0, 1], atol=1e-7)


def test_families_and_classes():
    for n in range(1, 7):
        for x in cl.solutions(n, 4, 2):
            assert x[0] == 2 and (x[3] + x[4]) % 4 == 0                 # W -> -W always protects, for every n
            if n % 2:
                assert not cl.operators(x, 4)
    assert any(cl.operators(x, 4) for x in cl.solutions(2, 4, 2))
    assert not any(cl.solutions(3, N, L, m) for N in (3, 9) for L in (2, 4) for m in (True, False))
    assert cl.solutions(1, 9, 2) and cl.solutions(2, 9, 2) and cl.solutions(4, 9, 2)
    assert (1, 1, 0, 0) in {x[1:] for x in cl.solutions(3, 4, 2)}


def test_asymmetric_string():
    assert asym.code()[1]
    _, c, _ = asym.local(asym.C6, (0, 1), 3)
    assert c[1, True] == c[-1, True] == 72
    s = asym.String(*asym.EXAMPLE)
    r = asym.content(s)
    assert r["gauge bosons"]["(3,2)"] == r["colour anomaly"] == 0
    assert r["net from the planes and from the fixed points"]["(3,2)"] == (3, 0)
    assert all(x[-1] for lab in ("(3,2)", "(3b,2)") for x in s.plane_vectors(asym.LAB[lab]))


def test_stored_degrees():
    d = json.loads((DATA / "copies_masses.json").read_text())
    a = d["strings"][0]
    assert a["u"] == a["d"] == [2, 2, 2] and a["u first term that tells the points apart"] == 9
    assert min(v["chi2"] for v in d["fit"].values()) > 100
