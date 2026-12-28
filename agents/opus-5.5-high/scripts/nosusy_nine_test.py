# ruff: noqa: E501, E741
"""Focused checks for the task nosusy-nine.  Run: python -m pytest -o addopts= -q agents/opus-5.5-high/scripts/nosusy_nine_test.py"""
import json
import pathlib
import subprocess
import sys

import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).parent))
from higgs_zero_list import COEF
from nosusy_e6_engine import Left
from nosusy_htypes_flat import Mass
from nosusy_nine_matter import fermion_matrix, vectors
from nosusy_nine_model import String
from nosusy_nine_vacuum import NINE

HERE = pathlib.Path(__file__).parent
DATA = HERE.parent / "data"


@pytest.fixture(scope="module")
def strings():
    L, mass = Left("E6E6E6A2A2"), Mass(COEF)
    return {V: String(L, V, mass) for V in (NINE[0], NINE[6], NINE[8])}


@pytest.fixture(scope="module")
def points():
    return {k: np.array(v) @ [1, 1j] for k, v in json.loads((DATA / "nosusy_nine_points.json").read_text()).items()}


def test_stored_points_reach_the_bound(strings, points):
    for V, s in strings.items():
        on, _, ok = s.cartan()
        ix = np.flatnonzero(on)
        t = np.linalg.lstsq(s.W[ix] @ s.W[ix].T, -s.m[ix], rcond=1e-9)[0] if len(ix) else np.zeros(0)
        E, G = s.potential(points["_".join(map(str, V))])
        assert ok and abs(E - (s.m[ix] @ t / 2 if len(ix) else 0)) < 1e-6 and np.abs(G).max() < 1e-6


def test_gradient(strings):
    s, r = strings[NINE[8]], np.random.default_rng(1)
    f, d = [r.normal(size=(len(s.W), 3, 2)) @ [1, 1j] for _ in range(2)]
    h = 1e-5
    num = (s.potential(f + h * d)[0] - s.potential(f - h * d)[0]) / (2 * h)
    G = s.potential(f)[1]
    assert abs(num - np.real(np.sum(G.conj() * d))) < 1e-6 * abs(num)


def test_exact_number_of_massive_fermions(strings, points):
    for V, want in ((NINE[0], (0, 0)), (NINE[6], (48, 14)), (NINE[8], (22, 8))):
        f = points["_".join(map(str, V))]
        assert tuple(int((np.linalg.svd(fermion_matrix(strings[V], f, a)[2], compute_uv=False) > 1e-6).sum()) for a in (0, 1)) == want


def test_vectors(strings, points):
    e = np.sort(vectors(strings[NINE[8]], points["_".join(map(str, NINE[8]))])[0])
    assert len(e) == 54 and abs(e[-1] - 64.3319) < 1e-3 and np.abs(e[:-1]).max() < 1e-9


def test_tables():
    u = json.loads((DATA / "nosusy_nine_u1.json").read_text())
    assert all(abs(z["Y.A"]) < 1e-3 for o in u for z in o["sols"])
    assert all(o["rest of the cubic anomaly, ratio"][0] < 1e-6 for o in u)
    g = [o for o in json.loads((DATA / "nosusy_nine_strong.json").read_text()) if o["with colour, weak, Y"] and not o["with colour and electromagnetism"]]
    assert {(tuple(o["V"]), o["factor"]) for o in g if o["b"] > 1} == {(NINE[6], "D3")}


def test_second_program():
    r = subprocess.run([sys.executable, str(HERE / "nosusy_nine_check.py"), "23,23,136,8,15"], capture_output=True, text=True, cwd=HERE)
    assert r.returncode == 0 and "mass 22 22" in r.stdout and "mass 8 8" in r.stdout and "generators 53 53" in r.stdout, r.stdout + r.stderr
