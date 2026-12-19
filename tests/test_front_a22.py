"""Tests for notes/front-a-22.md (R1960-R1966): families in a large factor together with a
charged 1/3 sector, and the "three thirds" rule for cubic superpotential terms. The fast ones
take about two minutes with one CPU (E8^3(a) and D10E7^2(a) exact engines); STRINGS4D_SLOW=1 adds
census models rebuilt from their rows (about ten minutes each).
scripts/front_a22_census.py and scripts/front_a22_hits.py print the full tables."""
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import front_a20 as H
from strings4d import front_a22 as h

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


@pytest.fixture(scope="module")
def e8a():
    return H.model("E8^3/a")


@pytest.fixture(scope="module")
def d10():
    return H.model("D10E7^2/a")


# ------------------------------------------------------------------ R1960: census pieces


def test_r1960_factor_rows_e8a(e8a):
    """E8^3(a): its SU(6) carries 3 net SU(5) families and no 1/3-sector state at all."""
    rows = h.factor_rows(e8a.e, e8a.a)
    assert [(r["type"], tuple(abs(t) for t in r["families"]), r["third_charged"])
            for r in rows] == [("A5", (3, 3), 0)]


def test_r1960_gross_counts_contain_the_net(d10):
    """The gross 1/3-sector list contains every state of the net index (sector 2 of
    front_a9.SECTORS; the net keeps x or -x); in D10E7^2(a) the two lists have 24 states."""
    s = d10.s
    gross = Counter(tuple(int(round(t)) for t in x * h.SCALE)
                    for x in h.gross_states(d10.e, d10.a, 2, 2))
    net = s.net[2]
    assert all(gross[lab] + gross[tuple(-t for t in lab)] >= 1 for lab in net)
    assert sum(gross.values()) >= sum(net.values()) == 24


# ------------------------------------------------------------------ R1963: three thirds


def test_r1963_untwisted_paper_proof():
    """x.V = -v_i mod 1 for an untwisted field of plane i; v = (1/6, 1/3, 1/2): only the plane
    triples {1, 2, 3} (1/6 + 1/3 + 1/2 = 1) and {2, 2, 2} (3 x 1/3 = 1) are gauge invariant."""
    ok = {t for t, good in h.untwisted_plane_triples().items() if good}
    assert ok == {(1, 2, 3), (2, 2, 2)}


def test_r1963_twisted_h_sums():
    """Fully twisted triples: (3, 4, 5) and (2, 5, 5) give q-sum (1, 1, 1); the 1/3-sector cubes
    (2, 2, 2) and (4, 4, 4) give (2, 1, 0) and (1, 2, 0)."""
    t = h.twisted_h_sums()
    one = (Fr(1), Fr(1), Fr(1))
    assert t[(3, 4, 5)] == one and t[(2, 5, 5)] == one
    assert t[(2, 2, 2)] == (2, 1, 0) and t[(4, 4, 4)] == (1, 2, 0)


def test_r1963_residues_untwisted(e8a):
    """The projection residue x.V - q.v depends only on the plane for untwisted fields."""
    tab = h.residue_table(e8a)
    for q, r in (((0, 0, 1), Fr(0)), ((0, 1, 0), Fr(1, 3)), ((1, 0, 0), Fr(2, 3))):
        assert tab[(0, tuple(Fr(t) for t in q))] == {r}


def test_r1963_every_invariant_e8a(e8a):
    inv = h.all_cubic_invariants(e8a)
    assert h.w_rule_holds(inv)
    assert inv == Counter({((0, 0, 0), False, True): 134, ((0, 0, 0), True, False): 432,
                           ((0, 3, 3), True, False): 438})


def test_r1963_every_invariant_d10(d10):
    inv = h.all_cubic_invariants(d10)
    assert h.w_rule_holds(inv)
    assert inv[((3, 4, 5), True, False)] == 36 and inv[((0, 2, 4), True, False)] == 18


# ------------------------------------------------------------------ R1964, R1965: thirds


def test_r1964_thirds_are_f_flat():
    """Vevs on the untwisted 1/3-plane fields and one 1/3 sector never meet in a cubic W term;
    theta^2 and theta^4 together do (a plane-3 untwisted partner)."""
    assert h.thirds_are_f_flat() == {2: True, 4: True, (2, 4): False}


def test_r1964_q_table_is_complete(e8a, d10):
    """Every chiral superfield's (sector, q) is in Q_TABLE (the premise of the enumeration)."""
    for md in (e8a, d10):
        assert all(q in h.Q_TABLE[k] for (k, q) in h.residue_table(md))


def test_r1965_thirds_alone_do_not_break_e8a(e8a):
    rd = H.readings(e8a)["A5#3"]
    for sec in (2, 4):
        keep = h.is_third(sec)
        assert sum(1 for i in H.h_singlets(e8a, rd) if keep(e8a.fields[i])) == 44
        assert not H.breaking_filter(e8a, rd, f_flat=False, keep=keep).feasible


def test_r1965_thirds_alone_do_not_break_d10(d10):
    fac = d10.grp.factors
    rd = H.reading(d10, fac[3][1][0], fac[3][1][1], fac[4][1][0])
    for sec in (2, 4):
        assert not H.breaking_filter(d10, rd, f_flat=False, keep=h.is_third(sec)).feasible


# ------------------------------------------------------------------ slow: census models

ROW_SU7 = {"lattice": "E8^3", "labels": [["A2", "A2", "A2"], ["A2", "D4"], ["D4"]],
           "det": 1728, "group": [["A2", 5], ["A6", 1]], "lift": [0, 0, 0, 0, 0, 0]}
ROW_TWO_SU6 = {"lattice": "E8^3", "labels": [["A2", "A2", "A2"], ["A2", "D4"], ["D4"]],
               "det": 432, "group": [["A2", 3], ["A5", 2]], "lift": [0, 0, 0, 2, 0, 1]}


@SLOW
def test_r1961_su7_d1_three_only_georgi_glashow():
    """Census row 103: SU(7) with 3 net families and a charged 1/3 sector (D_1 = 3): the only
    three-family hypercharge is Georgi-Glashow (k_Y 5/3, no leak, 6 stuck root pairs)."""
    md = h.census_model(ROW_SU7)
    rds = H.readings(md)
    assert list(rds) == ["A6#3"]
    q = h.three_questions(md, rds["A6#3"])
    assert [(round(k * 3), lk, st) for k, lk, st, _f in q["q1"]] == [(5, 0.0, 6)]
    assert q["q2"] and q["q3"]


@SLOW
def test_r1962_two_su6_flipped_only_where_the_third_sector_is_neutral():
    """Census row 100: two SU(6). The one with a neutral 1/3 sector (A5#0) has two flipped
    hypercharges (k_Y 8/3, leak 2) but no D-flat breaking at all; the one with a charged 1/3
    sector (A5#2) has only Georgi-Glashow."""
    md = h.census_model(ROW_TWO_SU6)
    rds = H.readings(md)
    q0, q2 = (h.three_questions(md, rds[k]) for k in ("A5#0", "A5#2"))
    assert sorted((round(k * 3), round(lk)) for k, lk, _s, _f in q0["q1"]) == [
        (5, 0), (8, 2), (8, 2)]
    assert not q0["q2"]
    assert [(round(k * 3), lk) for k, lk, _s, _f in q2["q1"]] == [(5, 0.0)]


@SLOW
def test_r1963_third_sector_cubes_so10b():
    """The R1545 SO(10) model with D_1 = 6: twelve gauge-invariant (theta^4)^3 monomials, all
    outside W (the twisted 'three thirds'); everything else obeys the rule."""
    md = H.model("SO10b")
    inv = h.all_cubic_invariants(md)
    assert h.w_rule_holds(inv)
    assert inv[((4, 4, 4), False, True)] == 12


ROW_80 = {"lattice": "E8^3", "labels": [["A1", "A2", "A5"], ["A2", "A2"], ["D4"]], "det": 108,
          "group": [["A1", 4], ["A2", 2], ["A5", 2]], "lift": [0, 2, 0, 0, 0, 2]}
ROW_70 = {"lattice": "E8^3", "labels": [["A1", "A2", "A5"], ["A2", "A2"], ["D4"]], "det": 27,
          "group": [["A1", 1], ["A2", 2], ["A5", 2]], "lift": [0, 1, 0, 0, 1, 2]}


@SLOW
def test_r1961_row80_leak_three_without_d_flat():
    """Census row 80 (D_1 = 12): the SU(6) with 36 charged 1/3-sector fields has, besides GG, two
    charge-clean hypercharges with leak 3 (k_Y = 11/3) and no D-flat breaking at all; the other
    SU(6) (neutral 1/3 sector) has only GG."""
    md = h.census_model(ROW_80)
    rds = H.readings(md)
    q0, q4 = (h.three_questions(md, rds[k]) for k in ("A5#0", "A5#4"))
    assert q0["third"] == 0 and [(round(k * 3), lk) for k, lk, _s, _f in q0["q1"]] == [(5, 0.0)]
    assert q4["third"] == 36
    assert sorted((round(k * 3), round(lk), st, fr) for k, lk, st, fr in q4["q1"]) == [
        (5, 0, 6, 0), (11, 3, 0, 0), (11, 3, 0, 0)]
    assert not q4["q2"]


@SLOW
def test_r1962_row70_flipped_without_d_flat_breaking():
    """Census row 70 (D_1 = 24): the flipped hypercharges (k_Y 8/3, leak 2) of the SU(6) with a
    neutral 1/3 sector; stage A passes, but with each flipped Y there is no D-flat breaking."""
    md = h.census_model(ROW_70)
    rd = H.readings(md)["A5#0"]
    q = h.three_questions(md, rd)
    assert q["third"] == 0 and q["q2"] and q["q3"]
    flipped = [y for y in q["ys"] if abs(y["kY"] - 8 / 3) < 1e-9]
    assert len(flipped) == 12
    for y in flipped:
        assert not H.breaking_filter(md, rd, f_flat=False, yfam=(y["y0"], y["N"])).feasible
