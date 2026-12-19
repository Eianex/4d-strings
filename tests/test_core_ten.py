"""Tests for notes/core-10.md (R303-R308): one plane per C-weight and the Z6-II right twist."""

from fractions import Fraction as F

from strings4d import core_ten as c
from strings4d.core_nine import frame_of_key, shape_str


def test_r303_census_of_right_twists_with_c():
    """Order-6 det-1 twists of n hexagonal planes: D = 8 has none, D = 6 only the T^4 twist,
    D = 4 the T^4 twist (+ fixed plane), Z6-I, Z6-II and their conjugates; all carry C."""
    cen = c.full_census()
    assert cen[8] == {}
    assert list(cen[6]) == [(F(1, 6), F(5, 6))]
    assert set(cen[4]) == {(F(0), F(1, 6), F(5, 6)), c.Z6I, c.Z6II,
                           (F(1, 3), F(5, 6), F(5, 6)), (F(1, 2), F(2, 3), F(5, 6))}
    # R206 reproduced: 243 of 729 pairs carry C on T^4
    r6 = cen[6][(F(1, 6), F(5, 6))]
    assert (r6["tuples"], r6["faithful"], r6["C"]) == (729, 729, 243)
    assert all(r["C"] > 0 for rows in cen.values() for r in rows.values())
    assert c.selected_dimensions("C") == [4, 6]


def test_r304_strict_localization_forces_z6ii():
    """L (a and b each transform like their own plane) holds only for Z6-II, hence only D = 4;
    the weak forms L0 / L1 also hold for the T^4 twist in D = 6 and D = 4 and for Z6-I."""
    cen = c.full_census()
    with_l = [(d, t) for d, rows in cen.items() for t, r in rows.items() if r["L"]]
    assert with_l == [(4, c.Z6II)]
    assert cen[4][c.Z6II]["L"] == 1458
    assert c.selected_dimensions("L") == [4]
    assert c.selected_dimensions("L0") == c.selected_dimensions("L1") == [4, 6]
    assert cen[4][c.Z6I]["L1"] > 0 and cen[6][(F(1, 6), F(5, 6))]["L1"] == 243
    ks, a, b = c.first_l_witness()
    assert [c.det_exponent(*k) for k in ks] == list(c.Z6II)
    assert {len(m) for m in a} == {1} and {len(m) for m in b} == {2}


def test_r305_trio_tangent_and_susy_arithmetic():
    """T (plane spectrum = trio labels) holds only for Z6-II; SUSY is automatic because
    h(a) + h(b) + h(ab) = 2 h(ab) = 1.  N = 1 (4 supercharges) holds for Z6-I and Z6-II."""
    assert sum(c.TRIO_ANGLES) == 1
    cen = c.full_census()
    assert [t for t, r in cen[4].items() if r["T"]] == [c.Z6II]
    q = {t: r["Q"] for t, r in cen[4].items()}
    assert q[c.Z6II] == q[c.Z6I] == 4 and q[(F(0), F(1, 6), F(5, 6))] == 8
    assert cen[6][(F(1, 6), F(5, 6))]["Q"] == 8
    assert c.selected_dimensions("N1") == c.selected_dimensions("T") == [4]


def test_r305_gso_fate_of_localized_trio():
    """Torus GSO <J1, J2, J3> kills a, b and ab; the diagonal J keeps only ab (R205);
    the plane fermions psi_j survive and carry the trio spectrum (T)."""
    ch = c.gso_charges_of_localized_trio()
    assert ch["a"] == (1, 0, 0) and ch["b"] == (0, 2, 0) and ch["ab"] == (1, 2, 0)
    assert not any(c.survives(ch[x], "torus") for x in ("a", "b", "ab"))
    assert [c.survives(ch[x], "diagonal") for x in ("a", "b", "ab")] == [False, False, True]
    assert all(c.survives(ch[f"psi{j}"], "torus") for j in (1, 2, 3))


def test_r307_gepner_point_on_r302_models():
    """11 of the 18 Z6-II models reach the Gepner point E^3 in all three right planes; the other
    7 have one right plane that is an L(2) lattice (no norm -2 vector, certified)."""
    tab = c.r302_gepner_table()
    assert len(tab) == 18
    full = sorted(shape_str(frame_of_key(k)) for k, v in tab.items()
                  if set(v.values()) == {"yes"})
    assert len(full) == 11
    assert all("unknown" not in v.values() for v in tab.values())
    p1 = {(2, 2, 2, 2), (1, 7, -3, 3), (4, 1, -4, 5), (7, -5, -5, 7), (-1, 8, 3, 0),
          (5, -4, 1, 4)}
    ok_p1 = {k for k in p1 if set(tab[k].values()) == {"yes"}}
    assert ok_p1 == {(2, 2, 2, 2), (1, 7, -3, 3), (4, 1, -4, 5), (7, -5, -5, 7)}
    assert tab[(-1, 8, 3, 0)]["B6"] == "no" and tab[(5, -4, 1, 4)]["B2"] == "no"


def test_r306_z6i_level_matches_same_shapes():
    """The left vacuum level matching cannot tell Z6-I, Z6-II and T^4 apart (23 shapes each)."""
    z1 = set(c.level_matching_census(c.Z6I))
    assert z1 == set(c.level_matching_census(c.Z6II)) == set(c.level_matching_census(c.T4))
    assert len(z1) == 23


def test_r308_selector_is_independent_of_a2():
    """T/L and A2 (H4+) are independent: Z6-II models (T holds) exist with internal left trace
    m1 - 2 < 0, and the T^4 model of 6A in D = 4 satisfies A2 but not T."""
    from strings4d.core_nine import REALIZED

    z6 = REALIZED[("Z6II", 4)]
    traces = sorted(frame_of_key(k)[1] - 2 for k in z6)
    assert traces[0] < 0 and 0 in traces and traces[-1] > 0
    assert (-1, 8, 3, 0) in z6  # m1 = -1: violates H4+, realised with Z6-II
    assert (2, 2, 2, 2) in REALIZED[("T4", 4)] and not c.trio_tangent(c.T4)
