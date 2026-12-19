"""Fast tests for core-68 (R1030-R1037): 6A frames at mixing points, and the honest family
count. Note: notes/core-68.md. Every test here runs in a few seconds; the scan itself is
scripts/core68_scan.py and its summary is tests/data/core68.json."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pytest

from strings4d import core_fiftysix as c56
from strings4d import core_sixtyeight as c68
from strings4d import core_sixtyone as c61
from strings4d import core_sixtysix as c66

DATA = json.loads((Path(__file__).parent / "data" / "core68.json").read_text())
VERDICTS = {"12/12:6A": 80, "open:not 6A": 147, "open:undecided": 69}


@pytest.fixture(scope="module")
def wit():
    return c66.witnesses()


def test_r1030_menu_and_weyl_class_tables():
    """The menu reproduces the order-6 classes: W(E6) has 15 classes of order dividing 6 with
    cyclotomic characteristic polynomial (Carter 1972), E6(a2) = Phi3 Phi6^2 among them; -1 is
    in W(E7) and W(E8); twisted cosets: -W(A2), W(B4) minus W(D4), and the triality coset of
    D4 (which contains the triality itself, Phi1^2 Phi3 on the G2 plane)."""
    e6 = c68._e_class_exps(6)
    assert len(e6) == 15 and (0, 0, 1, 2) in e6 and (6, 0, 0, 0) in e6
    assert (0, 7, 0, 0) in c68._e_class_exps(7)
    assert {(0, 8, 0, 0), (0, 0, 0, 4)} <= c68._e_class_exps(8)
    assert c68._coset_exps("A", 2, 2) == {(0, 0, 0, 1), (0, 2, 0, 0), (1, 1, 0, 0)}
    assert (1, 3, 0, 0) in c68._coset_exps("D", 4, 2)
    assert (2, 0, 1, 0) in c68._d4_triality_exps()
    # ell-th roots: a 3-cycle of components with u = -1 gives Phi2 Phi6
    assert c68._roots_expand((0, 1, 0, 0), 3) == (0, 1, 0, 1)
    assert c68._roots_expand((0, 0, 1, 0), 2) == (0, 0, 1, 1)
    assert c68._roots_expand((0, 0, 1, 0), 3) is None


def test_r1030_targets():
    """Target shapes on E: generic point 1^2 2 3^2 6 (the R1016 condition in G_A), plane-2
    point 1 2 3^3 6, and their powers."""
    assert c68.INTERNAL_6A == c56.Shape({2: 2, 3: 2, 6: 2})
    gen = c68.INTERNAL_6A / (c56.PHI6 * c56.PHI3 * c56.MINUS1)
    assert gen == c56.Shape({1: 2, 2: 1, 3: 2, 6: 1})
    p2 = c68.INTERNAL_6A / (c56.PHI6 * c56.MINUS1)
    assert p2 == c56.Shape({1: 1, 2: 1, 3: 3, 6: 1})
    assert c68.shape_power(c56.Shape({6: 1}), 2) == c56.Shape({3: 2})
    assert c68.shape_power(c56.Shape({6: 1}), 3) == c56.Shape({2: 3})


def test_r1031_generic_point_is_exact_conjugacy(wit):
    """The exact search in G_A (what core-66 left unprogrammed): V* and the 12/12 witness have
    a frame D4 + 3 A2; the 6/12 witnesses and the near miss have none."""
    for name in ("vstar", "twelve"):
        g = c68.Gauge(wit[name])
        r = c68.point_test(c68.Point(g, None, None))
        assert r["status"] == "frame" and sorted(r["frame"][0]) == ["A2", "A2", "A2", "D4"]
    for name in ("six", "near_miss"):
        g = c68.Gauge(wit[name])
        assert c68.point_test(c68.Point(g, None, None))["status"] == "none"


def test_r1036_family_audit_matches_core61(wit):
    """The family audit: the largest net index |n(3,2) - n(3b,2)| over level-1 SU(3) x SU(2)
    equals core-61's q_index_bound; gross multiplicities can exceed it (mirror pairs)."""
    for name in ("vstar", "six"):
        m = wit[name]
        fa = c68.family_audit(m)
        assert fa["max_net"] == c61.q_index_bound(m)["max_q"]
        assert fa["max_gross"] >= fa["max_net"]


def test_r1036_family_summary():
    """All 296 models that pass R960 and R960*: net index at most 2 (87 / 129 / 80 with net
    0 / 1 / 2, as in core-66); gross copies of (3,2) reach 5 or 6, always with mirrors."""
    fam = DATA["family"]
    nets = Counter()
    for row in fam:
        nets[row["max_net"]] += 1
        assert row["max_net"] <= 2
    assert nets == Counter({0: 87, 1: 129, 2: 80})
    assert max(r["max_gross"] for r in fam) == 6
    assert sum(1 for r in fam if r["max_gross"] >= 3) == DATA["summary"]["gross_ge3"]


def _key(p: dict) -> str:
    return (f"{p['plane1']}:{'mixed' if p['mixed'] else 'product'}:{p['kind']}:"
            f"{p['status']}:{p['why']}")


def test_r1031_r1033_scan_summary():
    """The stored scan (scripts/core68_scan.py): the 80 12/12 models have an explicit frame at
    the generic point (exact conjugacy in G_A); no open model has a frame at the generic point
    or at any inner enhanced point, for either plane-1 shape; the open models split into 'not
    6A' (every point excluded) and 'undecided' (an outer point passes the necessary tests)."""
    s = DATA["summary"]
    assert s["models"] == len(DATA["frames"]) == 296
    assert s["verdicts"] == VERDICTS
    for r in DATA["frames"]:
        if r["local_6a"] == 12:
            assert r["verdict"] == "6A" and r["generic"][0][:2] == ["generic", "frame"]
            continue
        assert all(x[1] == "none" for x in r["generic"]) and len(r["generic"]) == 2
        assert not any(k.split(":")[3] == "frame" for k in r["points"])
        opened = [k for k in r["points"] if k.split(":")[3] == "open"]
        assert (r["verdict"] == "undecided") == bool(opened)
        assert all(k.split(":")[2] == "outer" for k in opened)


def test_r1032_one_enhanced_model():
    """Recompute one model of the scan point by point (plane 1 generic, about 2 s): the point
    results match the stored ones."""
    row = DATA["frames"][211]
    assert row["local_6a"] != 12 and row["verdict"] == "not 6A"
    out = c68.model_frames(c66.model_of_key(row["key"]), plane1=("generic",))
    assert out["verdict"] == "not 6A"
    got = Counter(_key(p) for p in out["points"] if p["point"] != "generic")
    assert dict(got) == {k: v for k, v in row["points"].items() if k.startswith("generic:")}


def test_r1035_no_wilson_lines():
    """Without Wilson lines (no mixing, every point is a product): V* has frames at inner
    points; the five other R960 classes have no frame at any inner point (R1012)."""
    vstar = [str(x) for x in c66.VSTAR]
    for r in DATA["nowl"]:
        inner_frame = r["points"].get("product:inner:frame:None", 0)
        assert (inner_frame > 0) == (r["V"] == vstar)
        assert not any(k.startswith("mixed") for k in r["points"])
