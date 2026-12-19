"""Tests for notes/front-b-9.md (R1280-R1286). The fast ones take about 5 s; recomputing the
A5^4 D4 rotation-frame lattice needs STRINGS4D_SLOW=1."""
import os

import pytest
import sympy as sp

from strings4d import front_b8 as b8
from strings4d.front_b9 import (
    A5D4_ROTATION_FRAME_I,
    b_positive,
    e6_complements_in_e8,
    e6_dual_scaled_is_even,
    has_norm_2_mod_4,
    index3_sublattices_of_e6,
    parity_lemma_holds,
    parity_table,
    visible_su2,
    visible_su3,
)

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


def test_r1280_parity_lemma_on_the_eight_classes():
    # all eight models satisfy (H1) (front-b-7); the lemma holds in all of them
    assert all(row[2] for row in parity_table().values())


def test_r1281_b_is_the_parity_of_I():
    for _d1, b, _, odd, nroots in parity_table().values():
        assert (b > 0) == odd                        # theorem: b > 0 iff a norm 2 mod 4 vector
        if nroots:
            assert b > 0                             # corollary: level-1 roots force b > 0
    assert sorted(parity_table()[k][4] for k in parity_table() if parity_table()[k][1]) == [2, 4, 6]


def test_r1281_hypothesis_is_needed():
    # A5^4 D4 rotation frame: the standard lift has order 12 (H1 fails); the lemma fails too
    g = sp.Matrix(A5D4_ROTATION_FRAME_I)
    assert b8.d1_from_lattice(g) == 6 and b8.roots(g) == 8
    assert not parity_lemma_holds(g)
    assert b_positive(g) and has_norm_2_mod_4(g)


def test_r1282_index_three_sublattices_of_e6():
    c = index3_sublattices_of_e6()
    assert sum(c.values()) == 364                    # (3^6 - 1) / 2 lines
    three = {k: v for k, v in c.items() if k[0] == (3, 3, 3)}
    assert three == {((3, 3, 3), 18, True): 40}      # every 3-elementary one is A2^3


def test_r1282_e6_is_the_complement_of_a2_in_e8():
    assert e6_complements_in_e8() == {(3, 72): 56}
    assert e6_dual_scaled_is_even()


def test_r1282_b_zero_lattices_are_a2_cube_or_e6_dual():
    for key in b8.I_GRAMS:
        g = b8.gram(key)
        if b8.vp(b8.d1_from_lattice(g), 2) == 0:
            assert b8.is_scaled_a2_cube(g) or b8.is_scaled_e6_dual(g)
            assert b8.is_scaled_a2_cube(g) == (b8.d1_from_lattice(g) == 3)


def test_r1284_visible_gauge_factors_on_a2_cube():
    # only the SU(2) inside one plane's SU(3) at level 6 acts consistently: 9 doublets + 9 singlets
    assert visible_su2() == {(6, 1, ((0, 9), (1, 9))): 18}
    # only one-plane SU(3)_6: 9 triplets or 9 antitriplets, never both (12 ordered pairs x 3 planes)
    assert visible_su3() == {(6, 1, 9, 0): 18, (6, 1, 0, 9): 18}


@SLOW
def test_r1281_a5d4_rotation_frame_lattice():
    from strings4d.front_a4 import FRONT_B2_CYCLES
    from strings4d.niemeier_a5d4 import GluedA5D4, block_action, d4_plane
    m = GluedA5D4(d4_plane(), block_action(FRONT_B2_CYCLES))
    assert not m.g_cubed_even()
    g = m.invariant_lattice(1)
    assert abs(g.det()) == 432 and b8.roots(g) == 8 and not parity_lemma_holds(g)
