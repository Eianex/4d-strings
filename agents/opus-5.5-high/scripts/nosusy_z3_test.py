# ruff: noqa: E501
"""Focused checks of the task nosusy-z3.   Run: python -m pytest -o addopts= -q FILE   (about one minute)"""
import json
from pathlib import Path

import numpy as np
from nosusy_z3_class import algebra, nets, triples
from nosusy_z3_masses import D16, FAC, MODELS, fields, func
from nosusy_z3_model import Model, fix, lift

DATA = json.loads((Path(__file__).parents[1] / "data/nosusy_z3_models.json").read_text())


def pick(i):
    m = next(x for x in DATA if x["i"] == i)
    return Model("E", m["v"], m["delta"]), m


def test_known_strings_at_the_point_su3_cubed():
    """Rows (roots, scalars, fermions, N_b - N_f) of nosusy-cubic.md, found there with another program."""
    for name, row in {"1": (176, 1308, 2560, -852), "2": (164, 1068, 2440, -996), "3": (98, 716, 2112, -1152)}.items():
        s = Model("A", MODELS[name], fix(MODELS[name], D16)).massless()
        assert (len(s["roots"]), len(s["sc"][0]), len(s["fe"][0]), s["n"], s["tachyons"]) == (*row, 0)


def test_supersymmetric_parents_have_equal_numbers():
    for tor in "AE":
        assert Model(tor, MODELS["2"], np.zeros(25), True).massless()["n"] == 0


def test_two_point_function_is_modular_and_doubly_periodic():
    M, _ = pick(1159)
    fl, _ = fields(M)
    f = func(M, np.array([x[1] for x in fl]), np.array([lift(x[2]) for x in fl]))
    z, t = np.array([.21 + .17j]), .13 + 1.07j
    a = f(z, t)
    for b in (f(z + 1, t), f(z + t, t), f(-z, t), f(z, t + 1), f(-z / t, -1 / t) / abs(t)**4):
        assert np.abs(b / a - 1).max() < 1e-7


def test_pointwise_against_the_second_derivative_of_the_energy():
    import e6_z6i_masses as ms
    import nosusy_torus as nt
    M = Model("A", np.zeros(25), D16)
    M.sec = [(0, 0), (0, 1)]
    q, R = np.zeros((2, 25)), np.zeros((2, 13))
    q[:, 16:18] = 1, -1
    R[0, 1] = R[1, 2] = 1
    f, t = func(M, q, np.array([lift(x) for x in R])), .2 + 1j
    a = ms.zint(lambda z: f(z, t), t) * FAC
    b = [nt.second(np.array([t]), s)[0] / t.imag * -3 / (2 * np.pi**2) for s in (True, False)]
    assert np.abs(a / b - 1).max() < 1e-3


def test_three_families_and_copies():
    """Net 10 = net 5bar = 3 in the five SU(5) strings without a negative flat direction; every net number at the point E6 is a multiple of 3, not so at SU(3)^3."""
    for i in (1159, 2826, 2970, 3020, 3032):
        M, m = pick(i)
        s = M.massless()
        al = algebra(s["roots"])
        k = s["fe"][2][:, 0] > 0
        one, two = nets(s["fe"][1][k], al)
        assert s["tachyons"] == 0 and s["n"] == m["n"]
        assert {k: abs(v) for k, v in one[str(m["factor"])].items()} == {"72": 3, "48": 3}
        assert all(v % 3 == 0 for x in one.values() for v in x.values()) and all(t % 3 == 0 for x in two.values() for r in x for t in r)


def test_number_of_strings():
    t, a, b = triples()
    assert (len(t), a, b) == (3117, 27, 49)
