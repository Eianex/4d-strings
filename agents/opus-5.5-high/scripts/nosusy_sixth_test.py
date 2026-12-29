# ruff: noqa: E501
"""Focused checks of nosusy-sixth (a minute).  Run: pytest nosusy_sixth_test.py"""
import json
import pathlib
from functools import cache

import numpy as np
from nosusy_sixth_census import study
from nosusy_sixth_right import Current, cubics
from nosusy_sixth_right import scalars as right_scalars
from nosusy_sixth_torus import Torus, eta, scalars
from turn_theorem_sixh import Six
from turn_theorem_spectrum import LX

DATA = json.loads((pathlib.Path(__file__).parent.parent / "data/nosusy_sixth.json").read_text())
ROW = next(r for r in DATA["shifts"] if r["i"] == [14, 76, 94, 1])
X6 = LX["E6"].rho / 6


@cache
def model():
    return Six([np.array(x) for x in ROW["v"]], [np.array(x) for x in ROW["u"]])


def test_no_cubic_with_one_generator_or_separate_h():
    cur = Current(X6, (1 / 6, 1 / 6, -1 / 3), 6)
    f = cur.f[0]                                                          # control of the search only: an invented triple of unit orthogonal vectors that adds up to -f
    a, r = np.r_[f[:8], np.zeros(4)], np.r_[np.zeros(8), f[8:]]
    b = np.linalg.svd(np.array([a[:8]]))[2][1] / 2**.5
    b = np.r_[b, np.zeros(4)]
    assert cubics(cur, [(0, 0, -r, 0.), (1, 0, -a / 2 + b, 0.), (5, 0, -a / 2 - b, 0.)])
    for s, bad in (((1, 1 / 6, 1 / 6, -1 / 3), ()), ((0, 1 / 6, 1 / 6, -1 / 3), (0, 1))):
        sc = right_scalars(X6, s, 6, bad)
        assert sc and all(sum(b for _, b in k) == 0 for k in cubics(cur, sc))
        if not bad:
            assert all(sum(a % 2 for a, _ in k) == 0 for k in cubics(cur, sc))


def test_candidate_is_modular_invariant():
    T = Torus(model())

    def f(t):
        return T.zero(t) / (eta(t)**24 * np.conj(eta(t))**12) / t.imag
    t = .13 + 1.07j
    assert abs(f(t + 1) / f(t) - 1) < 1e-10 and abs(f(-1 / t) / f(t) - 1) < 1e-10


def test_candidate_content():
    s = study("six", ROW)
    y = s["sols"][0]["Y"][0]
    assert s["odd scalars"] == 0 and y["content"] and y["higgs"] == 14 and all(y["halves"]) and all(y["classes"]) and abs(y["kY"] - 5 / 3) < 1e-3


def test_higgs_mass():
    M = model()
    s = {k: v for k, v in scalars(M).items() if k[0] == 3}
    z = min((z for z in DATA["candidate"]["rows"] if z["sector"] == [3, 0]), key=lambda z: z["m2"][0])
    w, K = next(v for v in s.values() if np.abs(v[0] - z["w"]).max() < 1e-4)
    X = Torus(M).mass(w, 3, K, Current(M.x, M.S0[1:], M.order, seed=1))[0]
    assert np.abs(np.linalg.eigvalsh(X) - z["m2"]).max() < 1e-3 and z["m2"][0] < -105
