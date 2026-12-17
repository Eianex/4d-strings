"""Fast checks of core-39 (R740-) from the stored census (tests/data/core39_census.json)."""

from fractions import Fraction as F

from strings4d import core_thirtynine as m39
from strings4d import core_thirtyseven as c37

D = m39.load()


def test_r740_census_complete():
    """Every class core-32 did not compute was attempted; the frame fix builds c49 at (0, 6)."""
    assert len(D["builds"]) == 47
    assert D["builds"]["c49"]["frame"] == [0, 6]
    built = [k for k, v in D["builds"].items() if not v["error"]]
    assert set(built) == {r["point"] for r in D["rows"]} | set(D.get("no_embedding", []))


def test_r741_nothing_below_five_thirds():
    """No finished three-family floor (new classes and core-32's capped searches) is below 5/3,
    and every reading is resolved against the budget 1.7 (no 'cap' left)."""
    s = m39.summary(D)
    assert s["below_5_3"] == []
    assert s["min_floor"] is None or s["min_floor"] >= F(5, 3)
    assert s["capped"] == 0
    for r in D["recap"]:
        assert r["status"] != "cap"
        if r["floor3"] not in (None, "cap"):
            assert F(r["floor3"]) >= F(5, 3)


def test_r742_r720_checks():
    """(b)-(d): quantised readings sit on the 5/3 + 4m ladder; the 5/3 ones have SU(5)
    leptoquark roots; off-ladder values are never quantised."""
    rows = [r for r in D["rows"] if r.get("audit")] + [r for r in D["recap"] if r.get("audit")]
    for r in rows:
        a = r["audit"]
        k = F(a["k"])
        assert k == F(r["floor3"])
        if a["quantised"]:
            assert c37.ladder(k)
        if not c37.ladder(k):
            assert not a["quantised"]
        if k == F(5, 3):
            assert a["leptoquark_roots"] > 0
