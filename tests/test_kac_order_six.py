"""Order-6 shifts with semisimple fixed algebra: none in E6, SU(2) x SU(3) x SU(6) in E8."""

from strings4d.kac_order_six import (
    E6_CARTAN,
    E8_CARTAN,
    e8_a2_2_plane_commutants,
    e8_trivalent_order_six,
    order_six_semisimple,
    positive_roots,
)


def test_root_counts():
    assert len(positive_roots(E6_CARTAN)) == 36
    assert len(positive_roots(E8_CARTAN)) == 120


def test_no_semisimple_order_six_in_e6():
    assert order_six_semisimple(E6_CARTAN) == []


def test_e8_trivalent_node_gives_su2_su3_su6():
    n, comps = e8_trivalent_order_six()
    assert n == 1 + 3 + 15 and comps == [1, 2, 5]


def test_e8_plane_commutant_is_d4_a2():
    # 30 roots of rank 6 = D4 + A2 (24 + 6): Kac marks <= 2, so no semisimple order-6 shift
    assert e8_a2_2_plane_commutants() == {(30, 6): 280}
