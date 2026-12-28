# ruff: noqa: E501
"""Focused checks of the task asym-planes-2.  Run: pytest -c /dev/null --rootdir . asym_planes2_test.py (needs cypari2)."""
import json
import pathlib

import numpy as np
import pytest
from asym_planes2_check import parity
from asym_planes2_fit import fit
from asym_planes2_forces import gain
from asym_planes2_mixing import pair, rank_one, symbolic
from asym_planes2_orders import check
from asym_planes2_origins import CLASSES, least, matrices
from asym_planes2_strings import String
from asym_planes2_tensors import EPS, C, bracket, centraliser_dimension, invariants, orders

DATA = json.loads((pathlib.Path(__file__).parents[1] / "data" / "asym_planes.json").read_text())


def test_currents_and_group():
    """The three currents commute, span a Cartan subspace, and the group on the planes is G25."""
    assert max(np.abs(bracket(C[i], C[j])).max() for i in range(3) for j in range(3)) < 1e-12
    assert centraliser_dimension() == 3 and orders()[0] == 648


def test_unique_tensors():
    assert [invariants(3, ()), invariants(0, (0, 0, 0)), invariants(1, (0, 1, 2))] == [1, 1, 1]
    assert [invariants(0, (0, 0, 1)), invariants(0, (0, 1, 2)), invariants(1, (0, 0, 0))] == [0, 0, 0]


def test_integer_program_reproduces_the_zeros():
    assert all(check().values())


def test_leading_orders_and_ranks():
    assert [least(*v)[0] for v in CLASSES.values()] == [0, 1, 3, 3, 3]
    m = matrices(np.random.default_rng(1), 20)
    assert [v["generic rank"] for v in m.values()] == [2, 3, 3, 2, 2]


def test_mixing_near_a_corner():
    """Determinant identity, 36 rank-one pairs, and V_cb of second order in the masses."""
    assert symbolic() and rank_one()[0] == 36
    rng = np.random.default_rng(2)
    e = np.tile(np.eye(3)[0], (4, 1))
    for w in (1e-2, 1e-3):
        z = e + w * (rng.normal(size=(4, 3)) + 1j * rng.normal(size=(4, 3)))
        V, s, t = pair(np.r_[z.real.ravel(), z.imag.ravel()])
        assert np.hypot(V[0, 2], V[1, 2]) < 1.05 * ((s[1:]**2).sum() + (t[1:]**2).sum()) / 2


def test_allowed_and_excluded_pairs():
    assert fit("TT' C", "TU K6", 24)["chi2"] < 1e-3
    assert fit("UU eps", "TT' C", 3)["chi2"] > 1000


@pytest.mark.parametrize(("label", "ky"), [("M20", 8 / 3), ("M21", 5 / 3)])
def test_rebuild(label, ky):
    o = parity(label)
    assert abs(o["k_Y"] - ky) < 1e-6 and o["largest deviation of the cubic anomalies from one axion"] < 1e-9 and o["hypercharge anomaly"] < 1e-9
    assert o["D = 0: residual of non-negative least squares"] < 1e-6 and o["states on, all even"][1]
    assert all(v % 2 == 0 for k in o["index sums of the parity, unbroken roots (must be even)"].values() for v in k)


def test_plane_triangle():
    """Q, u, H_u of both stored models are the plane triangle, and the coupling is eps."""
    for m in ("model k_Y 5/3, vacuum of the rule", "model k_Y 8/3, vacuum of the rule"):
        s = String(DATA[m]["case"], DATA[m]["x"], DATA[m]["w"])
        q, u, h = (next(v for v in s.st[a] if v[2] < 0) for a in ("Q", "u", "H_u"))
        assert np.abs(q[1] + u[1] + h[1]).max() < 1e-9 and np.abs(EPS + EPS.T).max() == 0


def test_gains():
    assert [round(gain(a), 6) + 0. for a in ("d", "L or H_d", "H_u", "u", "e", "Q", "(1,2) 0.0")] == [0, 0, 0, -1, -1, 2, .5]
