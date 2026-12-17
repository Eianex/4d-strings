"""core-35 (R670-): Yukawas at the k_Y = 5/3 point and the enlarged Z6-I census. Fast subset."""

from __future__ import annotations

import json
import math
from fractions import Fraction as F

import pytest

from strings4d import core_thirty as c30
from strings4d import core_thirtyfive as m

YUK = m.ROOT / "tests" / "data" / "core35_yukawa.json"


@pytest.fixture(scope="module")
def raw():
    return m.load_tri()


@pytest.fixture(scope="module")
def flat(raw):
    return m.five_flat(raw)


@pytest.fixture(scope="module")
def states(raw, flat):
    return m.typed_states(raw, flat["x"])


def test_r670_planes_and_untwisted_couplings(raw):
    """The rebuilt spectrum is the frozen core-30 one; untwisted planes 68 + 71 + 63; the invariant
    form passes B([x,y],z) = B(x,[y,z]); every E1 E2 E3 triple with weights summing to zero has a
    non-zero coupling, |y| / g in {1/sqrt3, sqrt(2/3), 1, 2/sqrt3} (frame independent)."""
    frozen = json.loads(c30.TRI_DATA.read_text())
    assert raw["same_as_core30"] and raw["q12"] == frozen["q12"]
    assert [raw["planes"].count(j) for j in (1, 2, 3)] == [68, 71, 63]
    assert raw["invariance_check"] < 1e-10
    cub = raw["untwisted_cubics"]
    assert len(cub) == 528 and min(c[4] for c in cub) > 0.5
    allowed = [1 / math.sqrt(3), math.sqrt(2 / 3), 1.0, 2 / math.sqrt(3)]
    assert all(min(abs(c[4] - a) for a in allowed) < 1e-5 for c in cub)


def test_r670_r_b_cubic_rule():
    """Z6-II cubics allowed by Z6 + exact H-momentum: U1 U2 U3, theta theta^2 theta^3,
    U3 theta^2 theta^4, U2 theta^3 theta^3; U2 U2 U2 and theta^2 theta^2 theta^2 are not."""
    assert m.cubic_rules([(0, 1), (0, 2), (0, 3)])
    assert m.cubic_rules([(1, 0), (2, 0), (3, 0)])
    assert m.cubic_rules([(0, 3), (2, 0), (4, 0)])
    assert m.cubic_rules([(0, 2), (3, 0), (3, 0)])
    assert not m.cubic_rules([(0, 2), (0, 2), (0, 2)])
    assert not m.cubic_rules([(2, 0), (2, 0), (2, 0)])
    assert not m.cubic_rules([(0, 1), (2, 0), (4, 0)])


def test_r671_where_the_families_live(flat, states):
    """At the 5/3 flat (all five indices 3): Q, u^c, e^c = three copies in untwisted plane 2 plus
    one vector-like pair in plane 1; H_u from planes 2, 3 and theta^2."""
    assert flat["full"] == F(5, 3) and flat["Qu"] == F(5, 3)
    assert all(v == 3 for v in flat["index_at_min"].values())
    t = m.sector_table(states)
    for k in ("Q", "u", "e"):
        assert t[k] == {"0,1": "1", "0,2": "3"}
    for k in ("Qb", "ub", "eb"):
        assert t[k] == {"0,1": "1"}
    assert t["Hu"] == {"0,2": "3", "0,3": "3", "2,0": "4"}


def test_r672_top_yukawa_is_untwisted_and_equal_to_g(raw, states):
    """Top Q u^c H_u: 72 weight triples pass gauge + Z6, 36 pass the H-momentum rule, all of them
    E1 E2 E3 (Q, u^c from planes 1 and 2, H_u from plane 3) with |y| = g exactly; per H_u copy
    the Q x u^c structure is Q1 u2 + Q2 u1 (rank 2)."""
    r = m.yukawa_cubics(raw, states, "top")
    assert (r["z6"], r["z6_H"], r["untwisted_nonzero"]) == (72, 36, 36)
    assert r["sectors"] == {"(0, 0, 0)": 36}
    coef = {tuple(sorted(c[:3])): c[4] for c in raw["untwisted_cubics"]}
    ys = {round(coef[tuple(sorted(x["idx"]))], 6) for x in r["rows"] if x["H"]}
    assert ys == {1.0}
    ym = m.yukawa_matrix(states, r)
    assert len(ym) == 3
    for h, v in ym.items():
        assert h[:2] == (0, 3) and v["rank"] == 2
        assert [a[:2] for a in v["rows"]] == [(0, 1), (0, 2)]


def test_r672_down_and_lepton_cubics(raw, states):
    """Down Q d^c H_d and lepton L e^c H_d also at cubic order, untwisted, |y| = g."""
    d = m.yukawa_cubics(raw, states, "down")
    e = m.yukawa_cubics(raw, states, "lepton")
    assert (d["z6_H"], d["untwisted_nonzero"]) == (72, 72)
    assert (e["z6_H"], e["untwisted_nonzero"]) == (24, 24)


def test_r673_vector_like_masses_keep_plane_one_light():
    """Frozen mass-degree tables (scripts/core35_yukawa.py): Qbar (plane 1) pairs at cubic order
    with the plane-2 copies and only at degree 5 with Q (plane 1), so Q1 stays light (same for
    u^c and e^c) and the cubic top Yukawa reaches the light families."""
    d = json.loads(YUK.read_text())
    for pair in ("Qb-Q", "ub-u", "eb-e"):
        t = d["masses"][pair]
        assert t["rows"] == ["0,1"]
        degs = dict(zip(t["cols"], t["degree"][0], strict=True))
        assert degs["0,1"] == 5
        assert sorted(v for k, v in zip(t["cols"], t["degree"][0], strict=True)
                      if k == "0,2") == [3, 3, 3]
        assert "0,1" in t["light"]


def test_r673_higher_order_yukawas():
    """Frozen higher-order table (<= 3 SM-singlet insertions): the plane-2 families have no cubic
    top coupling (E2 E2 E2 fails the H-momentum rule); first Q2 u2 H_u at degree 6 with H_u from
    theta^2, under both the H and the R rules; twisted d^c / L Yukawas at degree 5 (H)."""
    h = json.loads(YUK.read_text())["higher"]
    assert h["H: Q2 u2 Hu"]["degree"] == 6 and h["R: Q2 u2 Hu"]["degree"] == 6
    assert h["H: Q2 u2 Hu"]["keys"] == ["((0, 2), (0, 2), (2, 0))"]
    assert h["H: Q2 d(theta) L"]["degree"] == 5 and h["H: L(theta) e2 L"]["degree"] == 5
