# ruff: noqa: E501
"""Checks of the task higgs-zero.  Run: python -m pytest -o addopts= -q FILE   (about one minute)"""
import json

import higgs_zero_constants as hc
import higgs_zero_list as hl
import higgs_zero_series as hs
import higgs_zero_slope as sl
import mpmath as mp
import numpy as np
from nosusy_e6_engine import Left
from nosusy_e6_masses import M6
from nosusy_htypes_flat import Mass, scalars, study
from nosusy_htypes_mass import table

L = Left("E6E6E6A2A2")


def test_slope_does_not_need_many_nodes():
    d = [*sl.K["D5"], *sl.K["D5"], *sl.K["D5"], *sl.r1, *sl.r1]
    a, b = (sl.slope("E6E6E6A2A2", d, 0, 0, sl.setup(n))[0] for n in (10, 14))
    assert abs(a - b) < 1e-9 and abs(float(b) - 20.4799839483229) < 1e-9


def test_constants_and_relations():
    S, r, n = hc.slopes()
    B, q, _ = hc.linear()
    assert n == 92 and r < 1e-45 and q < 1e-44
    assert abs(S["w01"] - 3 * mp.log(3)) < 1e-45 and abs(S["s"] + S["k"] + 12 * mp.log(3)) < 1e-45 and abs(S["s_z"] + S["k_z"] - 18 * mp.log(3)) < 1e-45
    assert hc.relation([S[k] for k in ("one", "s", "t", "m", "s_z", "t_z", "m_z")] + [mp.log(3)], 1000, 44) is None
    assert len(hc.reduce(B)[0]) == 6


def test_mass_is_slope_plus_linear():
    """A string outside every fit: second moments + first moments against the counting coefficients."""
    V, Q, mass = (3, 23, 23, 3, 3), hs.Quad(8), Mass(hl.COEF)
    W, C, X, _ = scalars(L, V)
    M = M6(L, V)
    v, d = (np.round(M.V[i] * 18).astype(int) for i in (0, 1))
    for q in W[C == 0][:2]:
        hs.memo.clear()
        a, _ = hs.lin(Q, v, d, np.round(18 * q).astype(int))
        s = hl.second(L, V, q) @ hl.slope_constants()
        assert abs(s - 20.4799839483) < 1e-8 and abs(a.imag) < 1e-40
        assert abs(s + float(a.real) - mass(table(X), 0, q[None])[0][0]) < 1e-9


def test_linear_part_is_a_charge():
    """Fields of one class and one parent factor: m^2 - slope is linear in q (more equations than directions)."""
    V, mass, S = (15, 22, 47, 1, 2), Mass(hl.COEF), hl.slope_constants()
    W, C, X, _ = scalars(L, V)
    Q = W[C == 0]
    y = mass(table(X), 0, Q)[0] - np.array([hl.second(L, V, q, X) @ S for q in Q])
    x, _, r, _ = np.linalg.lstsq(Q, y, rcond=1e-9)
    assert r < len(Q) and np.abs(Q @ x - y).max() < 1e-9 and np.abs(y).max() > 1


def test_supported_vacuum():
    o = study(L, (3, 23, 23, 3, 3), Mass(hl.COEF))
    assert o["known"] and o["min smooth"] == 16.68


def test_stored_summary():
    d = json.loads((hl.DATA / "higgs_zero_summary.json").read_text())
    assert d["origin"]["exact zeros"] == 0 and d["origin"]["scalar weights"] == 1376090
