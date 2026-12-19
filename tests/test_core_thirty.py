"""Tests for core_thirty (notes/core-30.md, R600-): exact floors of k_Y with true indices.

Fast subset: the recorded optimal flats are re-verified in exact arithmetic (value, closure
index, genericity) and the impossibility results that need no search are checked. The complete
searches (minutes each) run with STRINGS4D_SLOW=1 or scripts/core30_floors.py."""

from __future__ import annotations

import json
import os
from fractions import Fraction as F
from functools import cache
from pathlib import Path

import pytest

from strings4d import core_thirty as c

DATA = Path(__file__).parent / "data" / "core30_floors.json"
SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow (minutes)")


@cache
def point(name: str):
    base = name.rstrip("*")
    if base == "E7":
        pt = c.e7_point()
    elif base.startswith("D4E7E8"):    # e.g. D4E7E8[2,3]-vac
        col, wk = base.split("[")[1].split("]")[0].split(",")
        pt = c.tri_point(vacuum=base.endswith("-vac"), colour=int(col), weak=(int(wk), 0))
    elif "[" in base:      # other embedding, e.g. c48[2,6]
        nm, rest = base.split("[")
        f4, f2 = rest.rstrip("]").split(",")
        pt = c.ct_point(nm, su4=int(f4), su2l=int(f2))
    else:
        pt = c.ct_point(base)
    return c.conjugate(pt) if name.endswith("*") else pt


def records(**kw) -> list:
    rs = json.loads(DATA.read_text())
    return [r for r in rs if all(r.get(k) == v for k, v in kw.items())]


def test_r600_e7_three_family_floor_witness():
    """E7 point: the optimal flat fixes only 3 Q, 3 u^c and 3 e^c; d^c and L come for free.
    Exact k_Y = 97/48 with index (4, 3, 3, 5, 3), attained (generic minimiser)."""
    pt = point("E7")
    assert pt.info["dim"] == 18 and len(pt.fixed) == 1       # 21 - 2 - 1, Tr Y = 0
    (r,) = records(point="E7", families=3, quant=None, exact_search=False)
    S = tuple((i, F(y)) for i, y in r["S"])
    assert len(S) == 9
    v = c.verify(pt, S, None, 3)
    assert v["exact"] == F(97, 48)
    assert v["index"] == {"Q": 4, "u": 3, "d": 3, "L": 5, "e": 3}
    assert v["attained"]
    assert F(97, 48) > F(17, 10) > F(5, 3)
    sub = c.sub_prices(pt, S)
    assert max(sub.values()) < F(97, 48)       # no single type reaches the joint price


def test_r600_e7_conjugate_reading_has_no_quark_doublet():
    """Read CP-conjugated, the E7 point has no (3bar, 2): no family for any Y."""
    pt = point("E7*")
    assert c.candidates(pt)["pos"]["Q"] == []
    assert c.floor(pt, 1)["S"] is None


def test_r602_c52_c33_at_most_one_family_for_any_y():
    """c52 and c33: a single (3, 2) multiplet in all (colour = A2 in su(4), su(2)_L of
    core-27), so n_Q <= 1 for every hypercharge, in both readings."""
    for name in ("c52", "c33"):
        pt = point(name)
        total = sum(m for hw, nl, _, m in pt.mults if nl == 1 and hw in ((1, 0), (0, 1)))
        assert total == 1
        for p in (pt, point(name + "*")):
            assert c.floor(p, 2)["S"] is None


@pytest.mark.parametrize("rec", records(exact_search=False), ids=lambda r: f"{r['point']}"
                         f"-{r['families']}-{r['quant']}")
def test_r600_r602_recorded_flats_are_exact(rec):
    """Every recorded optimum: exact price equals the recorded floor and the closure index
    (and charge quantisation, if asked) holds."""
    if rec["S"] is None:
        assert rec["floor"] is None
        return
    pt = point(rec["point"])
    S = tuple((i, F(y)) for i, y in rec["S"])
    v = c.verify(pt, S, rec["quant"], rec["families"])
    assert v["exact"] == F(rec["floor"])
    assert min(v["index"].values()) >= rec["families"]
    if rec["quant"]:
        assert v["quant_ok"]


def test_r605_trinification_point_at_most_two_quark_doublets():
    """D4 + E7 + E8 point, colour and su(2)_L in the su(3) pair with room for three (3, 2): the
    three (3, 2) at +1/6 force one (3bar, 2) to -1/6 (a linear relation), so n_Q <= 2 for every
    Y; the complete search finds no 3-family Y, and none with 2 families in the R562 vacuum."""
    pt = point("D4E7E8[2,3]")
    cd = c.candidates(pt)
    qp = tuple(cd["pos"]["Q"])
    assert len(qp) == 3 and len(cd["neg"]["Q"]) == 2
    assert c.verify(pt, qp, None, 1)["index"]["Q"] == 2
    assert c.floor(pt, 3)["S"] is None
    vac = point("D4E7E8[2,3]-vac")
    assert len(vac.fixed) == 4                 # Tr Y and the three vevs of R562
    assert c.floor(vac, 2)["S"] is None


def test_r605_trinification_quantised_floors():
    """With integer electric charge on free singlets: 1 family 11/3 (no vacuum); nothing below
    6 with 2 families (no vacuum) or 1 family (R562 vacuum)."""
    r = c.quant_floor(point("D4E7E8[2,3]"), 1, "leptons", cap=6)
    assert r["exact"] == F(11, 3) and r["quant_ok"]
    assert c.quant_floor(point("D4E7E8[2,3]"), 2, "leptons", cap=6)["S"] is None
    assert c.quant_floor(point("D4E7E8[2,3]-vac"), 1, "leptons", cap=6)["S"] is None


@SLOW
def test_r600_e7_three_family_search_exact():
    """The complete branch and bound in exact rational arithmetic (about 8 min)."""
    r = c.floor(point("E7"), 3, exact=True)
    assert r["exact"] == F(97, 48)


@SLOW
def test_r602_c48_two_and_three_families():
    """c48 read CP-conjugated: 2 families cost exactly 5/3 (the Pati-Salam Y), 3 families at
    least 239/30."""
    pt = point("c48*")
    assert c.floor(pt, 2)["exact"] == F(5, 3)
    assert c.floor(pt, 3)["exact"] == F(239, 30)
