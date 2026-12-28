# ruff: noqa: E402, E501
"""Targeted test of task order6-hyper: python -m pytest -o addopts= agents/opus-5.5-high/scripts/order6hyper_test.py"""

import json
import sys
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np

sys.path[:0] = [str(Path(__file__).parent)]

import order6_close as K
import order6_residual as R
import order6hyper_forces as force
import order6hyper_judge as judge
import order6hyper_relation as rel
import order6hyper_split as split
import order6hyper_statement as st
from order6_z33_top import spec

DATA = Path(__file__).parents[1] / "data"
LIVE = json.loads((DATA / "order6hyper_live.json").read_text())
HALF, THIRD = K.T[2] / 2, (2 * K.T[0] + K.T[1]) / 3


def parts(e):
    i, x, a, b, s = e["id"]
    P = spec(*e["id"])[0]
    return P, ((-a, -b) if s else (a, b)), np.array([float(Fr(q)) for q in e["Y"]])


def test_statement():
    """Whole charges: k_Y = 2 L - 7/3 with L even; even L forbids mu for W -> -W, for the smallest three normalisations."""
    assert [st.k_y(L) for L in (2, 4, 6, 8)] == [Fr(5, 3), Fr(17, 3), Fr(29, 3), Fr(41, 3)]
    assert all(st.index(L, 4, 2) == {0} for L in (2, 4, 6, 8))
    assert all(x % 2 for L in (1, 3, 5, 7) for x in st.index(L, 4, 2))
    assert [n for n in (1, 2, 3, 4, 8) if (3 * 4 - 2) % n == 0] == [1, 2]


def test_live_models_have_whole_charges():
    """lambda in E8 x E8, lambda.P = 0 mod 3, norm 4, and every massless charge whole; lambda is not a root, so no SU(5) boson."""
    for e in LIVE:
        P, tor, Y = parts(e)
        lam = Y + HALF - THIRD
        v = np.rint(2 * lam).astype(int)
        assert np.abs(2 * lam - v).max() < 1e-9 and round(float(lam @ lam), 6) == 4 == (Fr(e["k_Y"]) + Fr(7, 3)) / 2
        for h in (v[:8], v[8:]):
            assert len(set((h % 2).tolist())) == 1 and h.sum() % 4 == 0
        assert all(round(float(lam @ p), 6) % 3 == 0 for p in P)
        q = R.model(P, *tor, ["0"] * 16)[0] / 6 @ lam
        assert np.abs(q - np.rint(q)).max() < 1e-6


def test_one_live_model_from_the_start():
    e = next(x for x in LIVE if x["id"][:2] == [434, 747])
    P, tor, Y = parts(e)
    assert judge.judge(P, *tor, Y)[0] == "LIVE"


def test_forces():
    """k_Y = 17/3: without a pair of Q the three forces never meet at one loop, with one they can."""
    assert force.miss(Fr(17, 3), dict.fromkeys("udLe"), 3e3)[0] > 5
    assert force.miss(Fr(17, 3), {}, 3e3)[0] > 18
    for e in LIVE:
        assert (force.miss(Fr(17, 3), e["pairs"], 3e3, xs=(1, 2, 3))[0] < 1e-6) == (e["pairs"]["Q"] > 0)


def test_split_points():
    """Colour and weak in different E8: a quark doublet at a Z3 point needs SU(9) on one side and E6 x SU(3) on the other."""
    assert {tuple(x[:2]) for x in split.points() if x[2]} == {("E6 SU3", "SU9"), ("SU9", "E6 SU3")}


def test_relation_between_higgs_angle_and_forces():
    """(1 - 2 s) mu = t, and the hand-made bound on the light Q pairs agrees with the linear programme."""
    for L in (2, 4, 6, 8):
        s = rel.angle(L)
        assert (1 - 2 * s) * Fr(3) / (2 * s) == 3 * L - 5 and 1 / s - 1 == st.k_y(L)
    top = rel.largest_x(4, 1, 3e3)[0]
    free = {"Q": 1, **dict.fromkeys("udLe")}
    assert 3 < top < 3.1
    assert force.miss(Fr(17, 3), free, 3e3, xs=(top - 0.02,))[0] < 1e-6 < force.miss(Fr(17, 3), free, 3e3, xs=(top + 0.05,))[0]
    need = rel.rhs(4, 2.0, 3e3)[0] / 4
    assert force.fewest(Fr(17, 3), {"Q": None, **dict.fromkeys("udLe")}, 3e3, xs=(2.0,))[2]["Q"] > need - 1e-6
