# ruff: noqa: E501, E741
"""Focused checks of task origin-16 (data/origin16.json).  Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python -m pytest -q -o addopts= FILE"""

import json
import pathlib
from fractions import Fraction

import numpy as np
import origin16_masses as M
import origin16_rules as R
import origin16_table as T
import wminus_charges as C
import wminus_hyper_all as HA

DATA = json.load(open(pathlib.Path(__file__).parents[1] / "data" / "origin16.json"))
CLASSES = [{"v,a,b": v, "second": s} for v, s in DATA["classes with three plane Q"]]
MODELS = DATA["models"]


def nonabelian(p):
    return np.rint(np.c_[p @ M.SM.T] * 1000).astype(int)


def test_three_plane_q_and_none_at_points():
    assert len(CLASSES) == 374
    for e in CLASSES:
        p, _, tw, _ = C.raw(R.model(e))
        q = nonabelian(p)
        up, down = ((q == [1000 * z for z in h]).all(1) for h in ((1, 0, 1), (0, 1, 1)))
        assert (up & (tw == 0)).sum() - (down & (tw == 0)).sum() == 1
        assert not ((up | down) & (tw > 0)).any()


def test_sum_rule_every_30th_class():
    for e in CLASSES[::30]:
        R.states(R.model(e))                                         # asserts p.V + r = 0 mod 1


def test_stored_models():
    for s in MODELS:
        if s["k_Y"] != "17/3":
            continue
        e, y = {"v,a,b": s["v,a,b"], "second": s["second"]}, np.array([float(Fraction(v)) for v in s["Y"]])
        x = M.study(e, y)
        assert x["up3"] and "3" not in x["up4"][0] + x["down4"][0]
        assert all(tuple(x["planes/3, points"][k]) == tuple(v) for k, v in s["copies: planes/3, points"].items())
        assert HA.reach(e, y) == "fine"
        assert abs(2 * y @ y - 17 / 3) < 1e-9


def test_orders_of_213():
    s = next(s for s in MODELS if (s["class"], s["k_Y"]) == (213, "17/3"))
    x = T.line(s, s)
    assert x["up, H at points"] == [4, 8, 8] and x["down"] == [4, 5, 8] and x["up, H on plane 3"] is None
    assert x["H_u H_d for H_u on planes 1, 2, 3, at points"] == [4, 5, 8, 3]


def test_textures():
    rng = np.random.default_rng(16)
    eps = np.array([[[(i - j) * (j - k) * (k - i) / 2 for k in range(3)] for j in range(3)] for i in range(3)])
    for _ in range(20):
        h, s = rng.normal(size=(2, 3)) + 1j * rng.normal(size=(2, 3))
        s = s / np.linalg.norm(s)
        assert np.linalg.matrix_rank(np.einsum("ijk,k", eps, h)) == 2                       # three light plane u: 0, m, m
        light = s.conj() if np.abs(np.einsum("ijk,j,k", eps, s.conj(), s)).max() < 1e-12 else s
        assert np.abs(np.einsum("ijk,j,k", eps, light, s)).max() < 1e-12                   # light plane u is parallel to s
        top = np.einsum("ijk,j,k", eps, s, [0, 0, 1])                                       # Higgs on plane 3
        assert abs(top[2]) < 1e-12
        t = top / np.linalg.norm(top)
        vcb = np.sqrt(1 - abs(t[0]) ** 2)                                                    # bottom column along plane 1
        assert np.isclose(vcb, abs(s[0]) / np.hypot(abs(s[0]), abs(s[1])))


def test_forces_sum():
    """1/a_Y - 1/a_2 - 2/3 a_3: zero from d and L pairs, positive from u and e pairs, negative from Q pairs."""
    w = np.array([1, -1, -2 / 3])
    b = {"Q": (1 / 3, 3, 2), "u": (8 / 3, 0, 1), "d": (2 / 3, 0, 1), "L": (1, 1, 0), "e": (2, 0, 0)}
    assert np.allclose([w @ b[k] for k in "QudLe"], [-4, 2, 0, 0, 2])
