"""Tests for R730-R736 (notes/core-38.md): the hypercharge ladder with fractional charges
confined by a hidden group, checked against the recorded data and an exact confined floor at
D4 + E7 + E8.

Fast (about 15 s): the ladder is arithmetic; the confined floors run with cap 1.7 on the frozen
D4 + E7 + E8 spectrum."""

from fractions import Fraction as F

from strings4d import core_thirtyeight as m
from strings4d import core_thirtyseven as c37


def test_r730_ladder_table():
    """k_min = smallest positive k with 7/12 + h + k/4 in Z; c = 0 gives R720 (5/3 + 4m);
    su(3) 1/3, su(2) 2/3, su(4) 1/6 (all three need a root: GUT-like); E6 3, E7 8/3;
    so(16) spinor 5/3 without a root."""
    assert all(m.on_ladder(k, F(0)) == c37.ladder(k)
               for k in (F(5, 3), F(17, 3), F(7, 6), F(4, 3), F(13, 6), F(29, 3)))
    t = {(r["group"], r["class"]): (r["kmin"], r["root"]) for r in m.ladder_table()}
    assert t[("-", 0)] == (F(5, 3), True)
    assert t[("su(2)", 1)] == (F(2, 3), True)
    assert t[("su(3)", 1)] == (F(1, 3), True)
    assert t[("su(4)", 1)] == (F(1, 6), True) and t[("su(4)", 2)] == (F(11, 3), False)
    assert [t[("su(6)", a)][0] for a in (1, 2, 3)] == [F(4), F(3), F(8, 3)]
    assert t[("E6", 1)] == (F(3), False) and t[("E7", 1)] == (F(8, 3), False)
    assert t[("so(10)", "s")][0] == F(19, 6) and t[("so(14)", "s")][0] == F(13, 6)
    assert t[("so(16)", "s")] == (F(5, 3), False)
    # higher level (CFT version): su(2)_3 doublet current h = 3/4
    assert m.classes("su(2)", 3)[1][1] == F(3, 4) and m.kmin(F(3, 4)) == F(8, 3)


def test_r731_window():
    """With centres from 2 and 3 (24 h in Z), the window 1.26-1.7 holds exactly 4/3, 3/2, 5/3,
    from h = 1/12, 1/24, 0 (mod 1); only c = 0 reaches it through a root (SU(5))."""
    w = m.window_theorem()
    assert w["grid_ok"]
    assert w["window"] == {"0": F(5, 3), "1/24": F(3, 2), "1/12": F(4, 3)}
    assert m.is_root(F(0)) and not any(m.is_root(h) for h in (F(1), F(13, 12), F(25, 24)))
    wg = m.window_glue([("su(3)", 1), ("E7", 1)])
    assert wg["4/3"]["root_free"] and wg["4/3"]["h"] == F(1, 3) + F(3, 4)


def test_r732_recorded_values():
    """core-32 sweep: 5/3 needs trivial glue; 53/24 and 73/18 need currents of weight
    83/96 and 29/72 (no hidden centre has them: free fractional charges are forced);
    95/12 needs 7/16 (absent); 13/6 needs 7/8 (present at c90 and c79). Z3 (R721) 7/6 needs
    h = 1/8 (absent). Z6-I: 17/3 and 29/3 sit on the c = 0 ladder."""
    rows = {(r["point"], r["k"]): r for r in m.sweep_ladder()}
    assert all(r["trivial_glue"] for (_, k), r in rows.items() if k == F(5, 3))
    assert rows[("c59", F(53, 24))]["need_h"] == F(83, 96)
    assert not rows[("c59", F(53, 24))]["glue_available"]
    assert not rows[("c57", F(73, 18))]["glue_available"]
    assert not rows[("c77", F(95, 12))]["glue_available"]
    assert rows[("c90", F(13, 6))]["glue_available"] and rows[("c79", F(13, 6))]["glue_available"]
    z3 = m.z3_check()
    assert z3["need_h"] == F(1, 8) and not z3["available"]
    assert z3["window"] == {"5/3": ((0, 0, 0), False)}
    z6 = m.z6i_check()
    assert z6["17/3"]["c0_ladder"] and z6["29/3"]["c0_ladder"]


def test_r733_astra_values():
    """37/15 needs h = 4/5 and the audit's matching centre element (colour 3bar, su(5) class
    +-1 twice) has it: h_J = 2. 19/9 needs a Z9 current. k = 2 (R474) needs 11/12, available,
    yet the audit fails (necessary, not sufficient)."""
    a = m.astra_check()
    assert a["37/15"]["need_h"] == F(4, 5) and a["37/15"]["h_J"] == 2
    assert a["37/15"]["available"] and a["37/15"]["audit_h_ok"]
    assert a["19/9"]["needs_Z9"]
    assert a["2 (R474)"]["available"] and not a["2 (R474)"]["audit_pass"]


def test_r734_d4e7e8_confined():
    """D4 + E7 + E8: factor 5 is su(2)_3; the window glue is h = 0 or one su(3) + su(2)_3
    (h = 13/12, k = 4/3). Exact confined floor: the 4/3 class has no three-family hypercharge
    below 1.7 (c = 0 gives the SU(5) 5/3: R722, tested in test_core_thirtyseven)."""
    from strings4d import core_thirtytwo as m32

    fd = m.factor_data(m32.tri_raw())
    assert [f["level"] for f in fd] == [1, 1, 1, 1, 1, 3]
    g = {1: 0, 5: 0}
    r1 = m.d4e7e8_confined(g, True, 1.7)
    assert r1["h"] == F(13, 12) and r1["kmin"] == F(4, 3) and r1["exact"] is None


def test_r733_r734_recorded_searches():
    """tests/data/core38_confined.json: at the 8 points with 37/15 exactly one centre element
    matches and h_J = 2; the 19/9 and k = 2 solutions have none. At D4 + E7 + E8 only c = 0
    gives three families below 1.7 (56 classes x 2 readings), and every recorded floor lies on
    the ladder of its glue (with h = 3/4 for the su(2)_3 factor)."""
    import json

    d = json.loads((m.DATA / "core38_confined.json").read_text())
    a = d["astra_centre"]
    k3715 = [r for r in a if r["ky"] == "37/15"]
    assert len(k3715) == 8 and all(len(r["hits"]) == 1 and r["hJ"] == ["2"] for r in k3715)
    assert all(not r["hits"] for r in a if r["ky"] in ("19/9", "2"))
    rows = d["d4e7e8_all_cap_1.7"]
    assert len(rows) == 112
    assert [(r["glue"], r["conj"]) for r in rows if r["exact"]] == [([0, 0, 0, 0, 0], True)]
    hw = {1: F(1, 3), 2: F(1, 3), 3: F(1, 3), 4: F(1, 4), 5: F(3, 4)}
    for r in d["d4e7e8_extra_cap_8"] + d["d4e7e8_window_cap_6"]:
        if r["exact"]:
            h = sum((hw[f + 1] for f, c in enumerate(r["glue"]) if c), F(0))
            assert m.on_ladder(F(r["exact"]), h)


def test_r735_balanced_points():
    """A2 + D4 + E6 + E8 (cap 6), D4 + E8^2 and A2^2 + D4 + E6 + E8 (cap 1.7), both readings,
    every window glue class: the only three-family hypercharge at or below 1.7 is the SU(5)
    one (no glue)."""
    import json

    d = json.loads((m.DATA / "core38_confined.json").read_text())["balanced_window"]
    assert {k: len(v["rows"]) for k, v in d.items()} == {
        "scan_A2+D4+E6+E8_True": 14, "scan_A2+D4+E6+E8_Trueflip": 14,
        "scan_D4+E8^2_True": 22, "scan_D4+E8^2_Trueflip": 22,
        "scan_A2^2+D4+E6+E8_True": 13, "scan_A2^2+D4+E6+E8_Trueflip": 13}
    for v in d.values():
        for r in v["rows"]:
            if r["exact"] and F(r["exact"]) <= F(17, 10):
                assert not any(j is not None for j in r["glue"].values())
                assert F(r["exact"]) == F(5, 3)
            if r["exact"]:
                assert r["on_ladder"]
