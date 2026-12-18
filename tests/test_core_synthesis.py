"""Tests for R205-R209 (notes/core-synthesis.md): channel C, the GSO, and the D-census of the
rootless 6A models.  Exact; about 15 s."""

from fractions import Fraction as F

from strings4d.core_synthesis import (
    a2prime_readings,
    c_selected_dimensions,
    d_census,
    first_t4_carrier,
    four_d_right,
    gso_census,
    h3,
    h4_dimensions,
    internal_left_frame,
    internal_left_trace,
    label_symmetry_on_trio,
    physical_chiral_weights,
    t4_summary,
)
from strings4d.intrinsic_core_d6 import carrier_census


def test_trio_never_survives_gso():
    """R205: on every graded carrier (6 at c = 6, 95 at c = 9) the trio has q = 1/3, 2/3: J moves
    it.  Only a.b (q = 1, h = 1/2, label 3) is in the projected theory."""
    for central, count in ((6, 6), (9, 95)):
        cen = gso_census(central)
        assert len(cen) == count
        for fate in cen.values():
            assert fate["q"] == (F(1, 3), F(2, 3), F(1))
            assert fate["labels"] == (1, 2, 3)
            assert fate["survives"] == (False, False, True)
    assert gso_census(3) == {}


def test_physical_chiral_weights_are_half_integers():
    for lv in gso_census(6):
        assert physical_chiral_weights(lv, F(1)) <= {F(1, 2), F(1)}


def test_label_symmetry_is_half_r_rotation_on_trio():
    """R205: every labelled symmetry acts on its trio as exp(i pi J_0), and its square as J."""
    for lv in carrier_census(6)["S"]:
        assert label_symmetry_on_trio(lv, 2)


def test_t4_rotation_pairs_carry_channel():
    """R206: 729 pairs (k1, k2) with det zeta_6, zeta_6^{-1}; all of order 6 and faithful modulo
    <J1, J2>; 243 carry C with labels from k.  The 4D extension (k1, k2, 1) keeps det 1 and C."""
    assert t4_summary() == {"pairs": 729, "faithful_order6": 729, "with_channel": 243}
    k1, k2 = first_t4_carrier()
    assert four_d_right(k1, k2) == (F(0), True)


def test_d_census():
    """R207: H3 + C (cover, det 1, faithful) + a rootless 6A model with N_R = 6 leaves D = 4, 6."""
    rows = {r["D"]: r for r in d_census()}
    assert [d for d in range(3, 11) if h3(d)] == [4, 6, 8]
    assert rows[4]["gepner_C_det_faithful"] == 48
    assert rows[6]["gepner_C_det_faithful"] == 2
    assert rows[8]["gepner_C"] == 0
    assert c_selected_dimensions() == [4, 6]


def test_h4_is_positivity_of_internal_trace():
    """R208: the internal left frame of 6A is a permutation iff D - 2 <= 2, iff
    Tr(g | internal left currents) >= 0; with H3 only D = 4."""
    assert h4_dimensions() == [3, 4]
    assert internal_left_frame(6) == {1: -2, 2: 2, 3: 2, 6: 2}
    assert [internal_left_trace(d) for d in (4, 5, 6)] == [0, -1, -2]
    assert sorted(set(h4_dimensions()) & set(c_selected_dimensions())) == [4]


def test_a2prime_depends_on_representative():
    """R209: twisted index of the right label symmetry: 2 on K3 (6A), 1 on T^4, 0 on T^4 x T^2."""
    r = a2prime_readings(*first_t4_carrier())
    assert r == {"K3_6A": 2, "T4": 1, "T4xT2": 0, "lefschetz_T4": 1}
